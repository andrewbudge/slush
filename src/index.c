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

#define PLSH_MAGIC "PLSH"
#define PLSH_VERSION 15u
#define PLSH_HEADER_LEN 56u
#define MAX_BUCKET_BITS 28u

static uint32_t rd32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}

static uint64_t rd64(const uint8_t *p) {
    return (uint64_t)rd32(p) | ((uint64_t)rd32(p + 4) << 32);
}

static int load_fail(SlushIndex *idx, char *err, size_t errsz, const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(err, errsz, fmt, ap);
    va_end(ap);
    if (idx->map != NULL && idx->map != MAP_FAILED) munmap((void *)idx->map, idx->map_len);
    if (idx->fd >= 0) close(idx->fd);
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

static int validate_buckets(const uint8_t *region, size_t slots, uint32_t expected,
                            const char *what, SlushIndex *idx, char *err, size_t errsz) {
    uint32_t prev = 0, last = 0;
    for (size_t i = 0; i < slots; i++) {
        uint32_t v = rd32(region + i * 4);
        if (v < prev)
            return load_fail(idx, err, errsz, "%s not monotonic at slot %zu", what, i);
        prev = v;
        last = v;
    }
    if (last != expected)
        return load_fail(idx, err, errsz, "%s last slot %u != posting count %u",
                         what, last, expected);
    return 0;
}

static void init_postings(SlushPostings *t, const uint8_t *data, size_t count,
                          const uint8_t *buckets, unsigned bucket_bits,
                          unsigned key_bits, unsigned entry_size) {
    t->data = data;
    t->count = count;
    t->buckets = buckets;
    t->bucket_bits = bucket_bits;
    t->key_bits = key_bits;
    t->entry_size = entry_size;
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
     * and WILLNEED on the three bucket arrays keeps their page tables hot.
     * Set SLUSH_NO_HUGEPAGE=1 to disable for A/B or measurement. */
    const char *no_hp = getenv("SLUSH_NO_HUGEPAGE");
    if (no_hp == NULL || no_hp[0] == '0') {
        (void)madvise((void *)idx->map, idx->map_len, MADV_HUGEPAGE);
    }

    const uint8_t *b = idx->map;
    if (idx->map_len < PLSH_HEADER_LEN) return load_fail(idx, err, errsz, "truncated header");
    if (memcmp(b, PLSH_MAGIC, 4) != 0) return load_fail(idx, err, errsz, "bad magic");
    uint32_t version = rd32(b + 4);
    if (version != PLSH_VERSION)
        return load_fail(idx, err, errsz,
                         "unsupported version %u (expected %u: re-index your references)",
                         version, PLSH_VERSION);

    uint64_t n_hits64 = rd64(b + 8);
    if (n_hits64 >= (1ULL << 32))
        return load_fail(idx, err, errsz, "n_hits %llu does not fit u32 ref ids",
                         (unsigned long long)n_hits64);
    idx->n_hits = n_hits64;
    size_t stride = rd32(b + 16);
    unsigned bucket_bits = rd32(b + 20);
    if (bucket_bits == 0 || bucket_bits > MAX_BUCKET_BITS)
        return load_fail(idx, err, errsz, "unexpected bucket_bits %u (expected 1..=%u)",
                         bucket_bits, MAX_BUCKET_BITS);

    int k = (int)rd32(b + 40);
    int bins = (int)rd32(b + 44);
    uint32_t alpha_raw = rd32(b + 48);
    uint32_t canon_raw = rd32(b + 52);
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

    uint64_t exact_len64 = rd64(b + 24);
    uint64_t frag_len64 = rd64(b + 32);
    if (exact_len64 > SIZE_MAX || exact_len64 % 12 != 0)
        return load_fail(idx, err, errsz, "exact_len %llu is not a multiple of 12",
                         (unsigned long long)exact_len64);
    if (frag_len64 > SIZE_MAX || frag_len64 % 8 != 0)
        return load_fail(idx, err, errsz, "frag_len %llu is not a multiple of 8",
                         (unsigned long long)frag_len64);
    size_t exact_len = (size_t)exact_len64, frag_len = (size_t)frag_len64;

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
    uint64_t bands_len64 = rd64(b + idx->bands_off);
    if (bands_len64 > SIZE_MAX || bands_len64 % 8 != 0)
        return load_fail(idx, err, errsz, "bands_len is invalid");
    size_t bands_len = (size_t)bands_len64;
    size_t band_count = bands_len / 8, exact_count = exact_len / 12, frag_count = frag_len / 8;
    if (band_count > UINT32_MAX || exact_count > UINT32_MAX || frag_count > UINT32_MAX)
        return load_fail(idx, err, errsz, "posting count exceeds u32");
    if (advance(&cur, bands_len, idx->map_len, &start, idx, err, errsz, "band postings") != 0) return -1;
    if (advance(&cur, bucket_bytes, idx->map_len, &idx->band_buckets_off, idx, err, errsz,
                "band bucket array") != 0) return -1;
    if (advance(&cur, frag_len, idx->map_len, &idx->frag_off, idx, err, errsz,
                "fragment postings") != 0) return -1;
    if (advance(&cur, bucket_bytes, idx->map_len, &idx->frag_buckets_off, idx, err, errsz,
                "fragment bucket array") != 0) return -1;
    if (advance(&cur, exact_len, idx->map_len, &idx->exact_off, idx, err, errsz,
                "exact postings") != 0) return -1;
    if (advance(&cur, bucket_bytes, idx->map_len, &idx->exact_buckets_off, idx, err, errsz,
                "exact bucket array") != 0) return -1;
    idx->cold_off = cur;

    if (validate_buckets(b + idx->band_buckets_off, bucket_slots, (uint32_t)band_count,
                         "band buckets", idx, err, errsz) != 0) return -1;
    if (validate_buckets(b + idx->frag_buckets_off, bucket_slots, (uint32_t)frag_count,
                         "fragment buckets", idx, err, errsz) != 0) return -1;
    if (validate_buckets(b + idx->exact_buckets_off, bucket_slots, (uint32_t)exact_count,
                         "exact buckets", idx, err, errsz) != 0) return -1;

    uint32_t prev = 0, last = 0;
    for (size_t i = 0; i <= idx->n_hits; i++) {
        uint32_t v = rd32(b + idx->off_off + i * 4);
        if (i == 0 && v != 0) return load_fail(idx, err, errsz, "cold offsets do not start at 0");
        if (v < prev) return load_fail(idx, err, errsz, "cold offsets not monotonic at entry %zu", i);
        prev = v;
        last = v;
    }
    if ((size_t)last > idx->map_len - idx->cold_off)
        return load_fail(idx, err, errsz, "cold offsets exceed cold region");

    const char *no_hp2 = getenv("SLUSH_NO_HUGEPAGE");
    if (no_hp2 == NULL || no_hp2[0] == '0') {
        (void)madvise((void *)(b + idx->band_buckets_off), bucket_bytes, MADV_WILLNEED);
        (void)madvise((void *)(b + idx->frag_buckets_off), bucket_bytes, MADV_WILLNEED);
        (void)madvise((void *)(b + idx->exact_buckets_off), bucket_bytes, MADV_WILLNEED);
    }

    init_postings(&idx->bands, b + idx->bands_off + 8, band_count,
                  b + idx->band_buckets_off, bucket_bits, 32, 8);
    init_postings(&idx->frag, b + idx->frag_off, frag_count,
                  b + idx->frag_buckets_off, bucket_bits, 32, 8);
    init_postings(&idx->exact, b + idx->exact_off, exact_count,
                  b + idx->exact_buckets_off, bucket_bits, 64, 12);
    return 0;
}

static char *index_suffix(const char *path, const char *suffix) {
    size_t n = strlen(path), m = strlen(suffix);
    char *out = xmalloc(n + m + 1);
    memcpy(out, path, n);
    memcpy(out + n, suffix, m + 1);
    return out;
}

int slush_sidecar_load(SlushSidecar *s, const char *index_path, uint64_t expected_n,
                       char *err, size_t errsz) {
    memset(s, 0, sizeof(*s));
    s->fd = -1;
    s->map = MAP_FAILED;
    char *path = index_suffix(index_path, ".seqpt");
    s->fd = open(path, O_RDONLY);
    if (s->fd < 0) {
        snprintf(err, errsz, "cannot open sidecar %s: %s", path, strerror(errno));
        XFREE(path);
        return -1;
    }
    struct stat st;
    if (fstat(s->fd, &st) != 0 || st.st_size < 16) {
        snprintf(err, errsz, "truncated sidecar %s", path);
        XFREE(path);
        slush_sidecar_close(s);
        return -1;
    }
    s->len = (size_t)st.st_size;
    s->map = mmap(NULL, s->len, PROT_READ, MAP_PRIVATE, s->fd, 0);
    XFREE(path);
    if (s->map == MAP_FAILED) {
        snprintf(err, errsz, "sidecar mmap failed: %s", strerror(errno));
        slush_sidecar_close(s);
        return -1;
    }
    if (memcmp(s->map, "SLPT", 4) != 0 || rd32(s->map + 4) != 1) {
        snprintf(err, errsz, "bad sidecar magic or version");
        slush_sidecar_close(s);
        return -1;
    }
    s->n = rd64(s->map + 8);
    if (s->n != expected_n) {
        snprintf(err, errsz, "sidecar n_refs %llu != index n_hits %llu",
                 (unsigned long long)s->n, (unsigned long long)expected_n);
        slush_sidecar_close(s);
        return -1;
    }
    if (s->len < 16 + (size_t)s->n * 16) {
        snprintf(err, errsz, "truncated sidecar");
        slush_sidecar_close(s);
        return -1;
    }
    return 0;
}

void slush_sidecar_close(SlushSidecar *s) {
    if (s->map != NULL && s->map != MAP_FAILED) {
        munmap((void *)s->map, s->len);
        s->map = NULL;
    }
    if (s->fd >= 0) {
        close(s->fd);
        s->fd = -1;
    }
}

int slush_sidecar_fetch(const SlushSidecar *s, const uint8_t *fasta, size_t fasta_len,
                        uint32_t rid, const uint8_t **out, size_t *out_len) {
    if ((uint64_t)rid >= s->n) return -1;
    const uint8_t *base = s->map + 16 + (size_t)rid * 16;
    uint64_t off = rd64(base), len = rd64(base + 8);
    if (len == 0 || off > fasta_len || len > fasta_len - off) return -1;
    *out = fasta + (size_t)off;
    *out_len = (size_t)len;
    return 0;
}

int slush_bundle_load(SlushBundle *b, const char *index_path, uint64_t expected_n,
                      char *err, size_t errsz) {
    memset(b, 0, sizeof(*b));
    b->fd = -1;
    b->map = MAP_FAILED;
    char *path = index_suffix(index_path, ".seqs");
    b->fd = open(path, O_RDONLY);
    if (b->fd < 0) {
        snprintf(err, errsz, "cannot open bundle %s", path);
        XFREE(path);
        return -1;
    }
    struct stat st;
    if (fstat(b->fd, &st) != 0 || st.st_size < 24) {
        snprintf(err, errsz, "truncated bundle");
        XFREE(path);
        slush_bundle_close(b);
        return -1;
    }
    b->len = (size_t)st.st_size;
    b->map = mmap(NULL, b->len, PROT_READ, MAP_PRIVATE, b->fd, 0);
    XFREE(path);
    if (b->map == MAP_FAILED) {
        snprintf(err, errsz, "bundle mmap failed");
        slush_bundle_close(b);
        return -1;
    }
    if (memcmp(b->map, "SSEQ", 4) != 0 || rd32(b->map + 4) != 1) {
        snprintf(err, errsz, "bad bundle magic or version");
        slush_bundle_close(b);
        return -1;
    }
    b->n = rd64(b->map + 8);
    if (b->n != expected_n) {
        snprintf(err, errsz, "bundle n_refs %llu != index n_hits %llu",
                 (unsigned long long)b->n, (unsigned long long)expected_n);
        slush_bundle_close(b);
        return -1;
    }
    size_t footer = b->len - 8;
    b->offsets_start = (size_t)rd64(b->map + footer);
    if (b->offsets_start > footer || footer - b->offsets_start != (size_t)(b->n + 1) * 8) {
        snprintf(err, errsz, "bundle offsets table size mismatch");
        slush_bundle_close(b);
        return -1;
    }
    return 0;
}

void slush_bundle_close(SlushBundle *b) {
    if (b->map != NULL && b->map != MAP_FAILED) {
        munmap((void *)b->map, b->len);
        b->map = NULL;
    }
    if (b->fd >= 0) {
        close(b->fd);
        b->fd = -1;
    }
}

int slush_bundle_fetch(const SlushBundle *b, uint32_t rid, uint8_t **out, size_t *out_len) {
    if ((uint64_t)rid >= b->n) return -1;
    const uint8_t *base = b->map + b->offsets_start + (size_t)rid * 8;
    size_t start = (size_t)rd64(base), end = (size_t)rd64(base + 8);
    if (start > end || end > b->offsets_start) return -1;
    size_t frame_len = end - start;
    unsigned long long raw = ZSTD_getFrameContentSize(b->map + start, frame_len);
    if (raw == ZSTD_CONTENTSIZE_ERROR || raw == ZSTD_CONTENTSIZE_UNKNOWN || raw > SIZE_MAX)
        return -1;
    uint8_t *buf = xmalloc(raw ? (size_t)raw : 1);
    size_t got = ZSTD_decompress(buf, (size_t)raw, b->map + start, frame_len);
    if (ZSTD_isError(got) || got != raw) { XFREE(buf); return -1; }
    *out = buf;
    *out_len = got;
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

const uint8_t *slush_index_sketch(const SlushIndex *idx, uint32_t rid) {
    if ((uint64_t)rid >= idx->n_hits) return NULL;
    return idx->map + idx->hot_off + (size_t)rid * idx->stride;
}

int slush_index_ref_len(const SlushIndex *idx, uint32_t rid, uint32_t *out) {
    const uint8_t *s = slush_index_sketch(idx, rid);
    if (s == NULL) return -1;
    *out = rd32(s + slush_sketch_bytes(&idx->params.sketch));
    return 0;
}

static uint32_t bucket_at(const SlushPostings *t, size_t slot) {
    return rd32(t->buckets + slot * 4);
}

void slush_prange(const SlushPostings *t, uint64_t key, size_t *lo, size_t *hi) {
    uint64_t prefix = t->key_bits == 64 ? key >> (64 - t->bucket_bits)
                                        : (key & 0xFFFFFFFFu) >> (32 - t->bucket_bits);
    *lo = bucket_at(t, (size_t)prefix);
    *hi = bucket_at(t, (size_t)prefix + 1);
}

uint32_t slush_pkey_at(const SlushPostings *t, size_t i) { return rd32(t->data + i * 8); }
uint64_t slush_ekey_at(const SlushPostings *t, size_t i) { return rd64(t->data + i * 12); }
uint32_t slush_ref_at(const SlushPostings *t, size_t i) {
    return rd32(t->data + i * t->entry_size + (t->entry_size == 12 ? 8 : 4));
}
