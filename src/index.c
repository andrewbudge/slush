#include "index.h"

#include "util.h"

#include <errno.h>
#include <fcntl.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zstd.h>

#define PLSH_HEADER_LEN 56u
#define MAX_BUCKET_BITS 28u

/* rd32/rd64 accessors live in util.h (slush_rd32/slush_rd64). */

static int load_fail(SlushIndex *idx, char *err, size_t errsz, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(err, errsz, fmt, ap);
    va_end(ap);
    slush_index_close(idx);
    memset(idx, 0, sizeof(*idx));
    idx->fd = -1;
    return -1;
}

/* Advance a region cursor with checked arithmetic, rejecting anything that
 * runs past the mapped file. Mirrors the Rust loader's `adv`. */
static int advance(size_t *cur, size_t len, size_t limit, size_t *start,
                   SlushIndex *idx, char *err, size_t errsz, const char *what) {
    if (len > limit - *cur)
        return load_fail(idx, err, errsz, "truncated %s", what);
    *start = *cur;
    *cur += len;
    return 0;
}

/* Validate a monotonic u32 array (bucket tables, cold offsets);
 * reports the last value via *last_out. */
static int validate_monotonic_u32(const uint8_t *region, size_t count,
                                  const char *what, const char *noun,
                                  SlushIndex *idx, char *err, size_t errsz,
                                  uint32_t *last_out) {
    uint32_t prev = 0, last = 0;
    for (size_t i = 0; i < count; i++) {
        uint32_t v = slush_rd32(region + i * 4);
        if (v < prev)
            return load_fail(idx, err, errsz, "%s not monotonic at %s %zu", what, noun, i);
        prev = v;
        last = v;
    }
    *last_out = last;
    return 0;
}

static int validate_buckets(const uint8_t *region, size_t slots, uint32_t expected,
                            const char *what, SlushIndex *idx, char *err, size_t errsz) {
    uint32_t last = 0;
    if (validate_monotonic_u32(region, slots, what, "slot", idx, err, errsz, &last) != 0)
        return -1;
    if (last != expected)
        return load_fail(idx, err, errsz, "%s last slot %u != posting count %u",
                         what, last, expected);
    return 0;
}

static void init_postings(SlushPostings *t, const uint8_t *data, size_t count,
                          const uint8_t *buckets, unsigned bucket_bits,
                          unsigned key_bits, unsigned entry_size,
                          unsigned rid_bits) {
    t->data = data;
    t->count = count;
    t->buckets = buckets;
    t->bucket_bits = bucket_bits;
    t->key_bits = key_bits;
    t->entry_size = entry_size;
    t->suffix_bits = key_bits - bucket_bits;
    t->rid_bits = rid_bits;
}

int slush_index_load(SlushIndex *idx, const char *path, char *err, size_t errsz) {
    memset(idx, 0, sizeof(*idx));
    idx->fd = -1;
    idx->map = MAP_FAILED;

    idx->fd = open(path, O_RDONLY);
    if (idx->fd < 0) return load_fail(idx, err, errsz, "cannot open %s: %s", path, strerror(errno));
    struct stat st;
    if (fstat(idx->fd, &st) != 0 || st.st_size < 0)
        return load_fail(idx, err, errsz, "cannot stat %s: %s", path, strerror(errno));
    idx->map_len = (size_t)st.st_size;
    idx->map = mmap(NULL, idx->map_len, PROT_READ, MAP_PRIVATE, idx->fd, 0);
    if (idx->map == MAP_FAILED)
        return load_fail(idx, err, errsz, "mmap failed: %s", strerror(errno));
    (void)madvise((void *)idx->map, idx->map_len, MADV_RANDOM);
    /* Large random-access indexes are TLB-bound; THP on the whole mapping
     * and WILLNEED on the bucket arrays keeps their page tables hot.
     * Set SLUSH_NO_HUGEPAGE=1 to disable for A/B or measurement. */
    const char *no_hp = getenv("SLUSH_NO_HUGEPAGE");
    int huge_ok = no_hp == NULL || no_hp[0] == '0';
    if (huge_ok) {
        (void)madvise((void *)idx->map, idx->map_len, MADV_HUGEPAGE);
    }

    const uint8_t *b = idx->map;
    if (idx->map_len < PLSH_HEADER_LEN) return load_fail(idx, err, errsz, "truncated header");
    if (memcmp(b, PLSH_MAGIC, 4) != 0) return load_fail(idx, err, errsz, "bad magic");
    uint32_t version = slush_rd32(b + 4);
    if (version != PLSH_VERSION)
        return load_fail(idx, err, errsz,
                         "unsupported version %u (expected %u; re-index your references)",
                         version, PLSH_VERSION);
    idx->version = version;

    uint64_t n_hits64 = slush_rd64(b + 8);
    if (n_hits64 >= (1ULL << 32))
        return load_fail(idx, err, errsz, "n_hits %llu does not fit u32 ref ids",
                         (unsigned long long)n_hits64);
    idx->n_hits = n_hits64;
    size_t stride = slush_rd32(b + 16);
    unsigned bucket_bits = slush_rd32(b + 20);
    if (bucket_bits == 0 || bucket_bits > MAX_BUCKET_BITS)
        return load_fail(idx, err, errsz, "unexpected bucket_bits %u (expected 1..=%u)",
                         bucket_bits, MAX_BUCKET_BITS);

    int k = (int)slush_rd32(b + 40);
    int bins = (int)slush_rd32(b + 44);
    uint32_t alpha_raw = slush_rd32(b + 48);
    uint32_t canon_raw = slush_rd32(b + 52);
    if (alpha_raw > 1) return load_fail(idx, err, errsz, "invalid alphabet in header: %u", alpha_raw);
    if (canon_raw > 1) return load_fail(idx, err, errsz, "invalid canonical flag in header: %u", canon_raw);
    SlushAlphabet alpha = alpha_raw == 0 ? SLUSH_ALPHA_PROTEIN : SLUSH_ALPHA_NUCLEOTIDE;
    if (slush_sp_new(&idx->params.sketch, k, bins, alpha, (int)canon_raw) != 0)
        return load_fail(idx, err, errsz, "invalid sketch params in header");
    idx->params.bucket_bits = bucket_bits;

    size_t expected_stride = slush_sketch_bytes(&idx->params.sketch) + 4;
    if (stride != expected_stride)
        return load_fail(idx, err, errsz, "unexpected hot stride %zu (expected %zu for %d bins)",
                         stride, expected_stride, bins);
    idx->stride = stride;

    size_t bucket_slots = ((size_t)1 << bucket_bits) + 1;
    if (bucket_slots > SIZE_MAX / 4)
        return load_fail(idx, err, errsz, "bucket array size overflow");
    size_t bucket_bytes = bucket_slots * 4;

    uint64_t exact_len64 = slush_rd64(b + 24);
    (void)slush_rd64(b + 32); /* frag_len: reserved, no fragment tier in v18 */
    /* Packed entry sizes derive from bucket_bits + ref count (see
     * index.h); both section lengths must be multiples of them. */
    unsigned rid_bits = slush_rid_bits_for(idx->n_hits);
    unsigned band_entry_size = slush_post_entry_size(32, bucket_bits, rid_bits);
    unsigned exact_entry_size = slush_post_entry_size(64, bucket_bits, rid_bits);
    if (exact_len64 > SIZE_MAX || exact_len64 % exact_entry_size != 0)
        return load_fail(idx, err, errsz, "exact_len %llu is not a multiple of %u",
                         (unsigned long long)exact_len64, exact_entry_size);
    size_t exact_len = (size_t)exact_len64;

    if (idx->n_hits > SIZE_MAX / stride)
        return load_fail(idx, err, errsz, "hot region size overflow");
    size_t cur = PLSH_HEADER_LEN;
    size_t start;
    if (advance(&cur, idx->n_hits * stride, idx->map_len, &idx->hot_off, idx, err, errsz,
                "hot region") != 0) return -1;
    if (idx->n_hits == SIZE_MAX)
        return load_fail(idx, err, errsz, "offset region size overflow");
    if (advance(&cur, (idx->n_hits + 1) * 4, idx->map_len, &idx->off_off, idx, err, errsz,
                "cold offset region") != 0) return -1;
    if (advance(&cur, 8, idx->map_len, &idx->bands_off, idx, err, errsz,
                "band postings length") != 0) return -1;
    uint64_t bands_len64 = slush_rd64(b + idx->bands_off);
    if (bands_len64 > SIZE_MAX || bands_len64 % band_entry_size != 0)
        return load_fail(idx, err, errsz, "bands_len is invalid");
    size_t bands_len = (size_t)bands_len64;
    size_t band_count = bands_len / band_entry_size,
           exact_count = exact_len / exact_entry_size;
    if (band_count > UINT32_MAX || exact_count > UINT32_MAX)
        return load_fail(idx, err, errsz, "posting count exceeds u32");
    if (advance(&cur, bands_len, idx->map_len, &start, idx, err, errsz, "band postings") != 0) return -1;
    if (advance(&cur, bucket_bytes, idx->map_len, &idx->band_buckets_off, idx, err, errsz,
                "band bucket array") != 0) return -1;
    if (advance(&cur, exact_len, idx->map_len, &idx->exact_off, idx, err, errsz,
                "exact postings") != 0) return -1;
    if (advance(&cur, bucket_bytes, idx->map_len, &idx->exact_buckets_off, idx, err, errsz,
                "exact bucket array") != 0) return -1;
    idx->cold_off = cur;

    if (validate_buckets(b + idx->band_buckets_off, bucket_slots, (uint32_t)band_count,
                         "band buckets", idx, err, errsz) != 0) return -1;
    if (validate_buckets(b + idx->exact_buckets_off, bucket_slots, (uint32_t)exact_count,
                         "exact buckets", idx, err, errsz) != 0) return -1;

    if (slush_rd32(b + idx->off_off) != 0)
        return load_fail(idx, err, errsz, "cold offsets do not start at 0");
    uint32_t last = 0;
    if (validate_monotonic_u32(b + idx->off_off, idx->n_hits + 1, "cold offsets", "entry",
                               idx, err, errsz, &last) != 0) return -1;
    if ((size_t)last > idx->map_len - idx->cold_off)
        return load_fail(idx, err, errsz, "cold offsets exceed cold region");

    if (huge_ok) {
        (void)madvise((void *)(b + idx->band_buckets_off), bucket_bytes, MADV_WILLNEED);
        (void)madvise((void *)(b + idx->exact_buckets_off), bucket_bytes, MADV_WILLNEED);
    }

    init_postings(&idx->bands, b + idx->bands_off + 8, band_count,
                  b + idx->band_buckets_off, bucket_bits, 32, band_entry_size,
                  rid_bits);
    init_postings(&idx->exact, b + idx->exact_off, exact_count,
                  b + idx->exact_buckets_off, bucket_bits, 64, exact_entry_size,
                  rid_bits);
    return 0;
}

void slush_index_close(SlushIndex *idx) {
    if (idx->map != NULL && idx->map != MAP_FAILED) {
        munmap((void *)idx->map, idx->map_len);
        idx->map = NULL;
    }
    if (idx->fd >= 0) {
        close(idx->fd);
        idx->fd = -1;
    }
}

/* slush_index_sketch / slush_prange / slush_post_suffix /
 * slush_post_rid are defined inline in index.h. */

int slush_index_ref_len(const SlushIndex *idx, uint32_t rid, uint32_t *out) {
    const uint8_t *s = slush_index_sketch(idx, rid);
    if (s == NULL) return -1;
    *out = slush_rd32(s + slush_sketch_bytes(&idx->params.sketch));
    return 0;
}


