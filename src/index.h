#ifndef SLUSH_INDEX_H
#define SLUSH_INDEX_H

#include <stddef.h>
#include <stdint.h>

#include "sketch.h"
#include "util.h"

/* .slsh format v18: band + exact postings only (no fragment tier).
 * Postings entries are bit-packed (LSB-first, byte-aligned per entry):
 * the key suffix below the bucket prefix (key_bits - bucket_bits bits)
 * followed by the ref id (rid_bits bits, sized to the ref count), so
 * band entries drop from 8 to typically 4 bytes and exact entries from
 * 12 to typically 8. Entry widths derive deterministically from the
 * header's bucket_bits and ref count; no extra header fields. */
#define PLSH_MAGIC "PLSH"
#define PLSH_VERSION 18u

typedef struct {
    SlushSketchParams sketch;
    unsigned bucket_bits;
} SlushIndexParams;

/* Borrowed view of one posting table inside the mmap. */
typedef struct {
    const uint8_t *data;
    size_t count;
    const uint8_t *buckets;
    unsigned bucket_bits;
    unsigned key_bits; /* 32 for band/fragment, 64 for exact */
    unsigned entry_size;
    unsigned suffix_bits; /* key_bits - bucket_bits */
    unsigned rid_bits;    /* bits to hold the largest ref id */
} SlushPostings;

typedef struct {
    int fd;
    const uint8_t *map;
    size_t map_len;
    uint64_t n_hits;
    size_t stride;
    SlushIndexParams params;
    size_t hot_off, off_off, bands_off, band_buckets_off;
    size_t exact_off, exact_buckets_off, cold_off;
    SlushPostings bands, exact;
    uint32_t version;
} SlushIndex;

/* 0 on success; -1 with a human-readable reason in err. */
int slush_index_load(SlushIndex *idx, const char *path, char *err, size_t errsz);
void slush_index_close(SlushIndex *idx);

/* Width derivation shared by the writer (build.c) and loader
 * (index.c) so both sides agree on entry sizes from the header's
 * bucket_bits and ref count alone. */
static inline unsigned slush_rid_bits_for(uint64_t n_hits) {
    return n_hits > 1
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)(n_hits - 1)))
        : 0;
}
static inline unsigned slush_post_entry_bits(unsigned key_bits,
                                             unsigned bucket_bits,
                                             unsigned rid_bits) {
    unsigned bits = (key_bits - bucket_bits) + rid_bits;
    return bits ? bits : 1;
}
static inline unsigned slush_post_entry_size(unsigned key_bits,
                                             unsigned bucket_bits,
                                             unsigned rid_bits) {
    return (slush_post_entry_bits(key_bits, bucket_bits, rid_bits) + 7) / 8;
}

/* Hot accessors are inlined: postings reads sit in the candidate
 * collection inner loop (gprofng: the old key accessor was ~23% of nt
 * compare). Entries pack [key suffix | rid] LSB-first; within one
 * bucket every entry shares the key prefix, so lookups compare
 * suffixes (slush_post_suffix_mask(query_key)) instead of full keys.
 * Loads read a full u64 (plus a second word past 8-byte entries): the
 * following section (next entry or the bucket table) keeps those
 * reads in-bounds, and entry_field masks off any surplus bits. */
static inline const uint8_t *slush_index_sketch(const SlushIndex *idx, uint32_t rid) {
    if ((uint64_t)rid >= idx->n_hits) return NULL;
    return idx->map + idx->hot_off + (size_t)rid * idx->stride;
}
int slush_index_ref_len(const SlushIndex *idx, uint32_t rid, uint32_t *out);

static inline uint64_t slush_post_field(uint64_t lo, uint64_t hi, unsigned off,
                                        unsigned nbits) {
    if (nbits == 0) return 0;
    uint64_t mask = nbits >= 64 ? UINT64_MAX : ((1ULL << nbits) - 1);
    if (off >= 64) return (hi >> (off - 64)) & mask;
    if (off + nbits <= 64) return (lo >> off) & mask;
    return ((lo >> off) | (hi << (64 - off))) & mask;
}
static inline void slush_post_words(const SlushPostings *t, size_t i,
                                    uint64_t *lo, uint64_t *hi) {
    const uint8_t *p = t->data + i * t->entry_size;
    *lo = slush_rd64(p);
    *hi = t->entry_size > 8 ? slush_rd64(p + 8) : 0;
}
static inline uint64_t slush_post_suffix_mask(const SlushPostings *t) {
    return t->suffix_bits >= 64 ? UINT64_MAX : ((1ULL << t->suffix_bits) - 1);
}
static inline uint64_t slush_post_suffix(const SlushPostings *t, size_t i) {
    uint64_t lo, hi;
    slush_post_words(t, i, &lo, &hi);
    (void)hi; /* suffix starts at bit 0 and is at most 63 bits wide */
    return lo & slush_post_suffix_mask(t);
}
static inline uint32_t slush_post_rid(const SlushPostings *t, size_t i) {
    uint64_t lo, hi;
    slush_post_words(t, i, &lo, &hi);
    return (uint32_t)slush_post_field(lo, hi, t->suffix_bits, t->rid_bits);
}
static inline uint32_t slush_bucket_at(const SlushPostings *t, size_t slot) {
    return slush_rd32(t->buckets + slot * 4);
}
/* Posting indices sharing the key's bucket prefix. Filter by full key. */
static inline void slush_prange(const SlushPostings *t, uint64_t key, size_t *lo, size_t *hi) {
    uint64_t prefix = t->key_bits == 64 ? key >> (64 - t->bucket_bits)
                                        : (key & 0xFFFFFFFFu) >> (32 - t->bucket_bits);
    *lo = slush_bucket_at(t, (size_t)prefix);
    *hi = slush_bucket_at(t, (size_t)prefix + 1);
}

#endif /* SLUSH_INDEX_H */
