#ifndef SLUSH_INDEX_H
#define SLUSH_INDEX_H

#include <stddef.h>
#include <stdint.h>

#include "sketch.h"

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
} SlushPostings;

typedef struct {
    int fd;
    const uint8_t *map;
    size_t map_len;
    uint64_t n_hits;
    size_t stride;
    SlushIndexParams params;
    size_t hot_off, off_off, bands_off, band_buckets_off;
    size_t frag_off, frag_buckets_off, exact_off, exact_buckets_off, cold_off;
    SlushPostings bands, frag, exact;
    uint32_t version;
} SlushIndex;

/* 0 on success; -1 with a human-readable reason in err. */
int slush_index_load(SlushIndex *idx, const char *path, char *err, size_t errsz);
void slush_index_close(SlushIndex *idx);

/* Hot accessors are inlined: postings reads sit in the candidate
 * collection inner loop (gprofng: slush_pkey_at ~23% of nt compare). */
static inline uint32_t slush_rd32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}
static inline uint64_t slush_rd64(const uint8_t *p) {
    return (uint64_t)slush_rd32(p) | ((uint64_t)slush_rd32(p + 4) << 32);
}

static inline const uint8_t *slush_index_sketch(const SlushIndex *idx, uint32_t rid) {
    if ((uint64_t)rid >= idx->n_hits) return NULL;
    return idx->map + idx->hot_off + (size_t)rid * idx->stride;
}
int slush_index_ref_len(const SlushIndex *idx, uint32_t rid, uint32_t *out);

static inline uint32_t slush_pkey_at(const SlushPostings *t, size_t i) {
    return slush_rd32(t->data + i * 8);
}
static inline uint64_t slush_ekey_at(const SlushPostings *t, size_t i) {
    return slush_rd64(t->data + i * 12);
}
static inline uint32_t slush_ref_at(const SlushPostings *t, size_t i) {
    return slush_rd32(t->data + i * t->entry_size + (t->entry_size == 12 ? 8 : 4));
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
