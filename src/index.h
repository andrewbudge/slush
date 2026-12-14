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
} SlushIndex;

/* 0 on success; -1 with a human-readable reason in err. */
int slush_index_load(SlushIndex *idx, const char *path, char *err, size_t errsz);
void slush_index_close(SlushIndex *idx);

/* Random access to normalized reference sequences via <index>.seqpt and a
 * plain FASTA. The FASTA mapping is owned by the caller. */
typedef struct {
    int fd;
    const uint8_t *map;
    size_t len;
    uint64_t n;
} SlushSidecar;

int slush_sidecar_load(SlushSidecar *s, const char *index_path, uint64_t expected_n,
                       char *err, size_t errsz);
void slush_sidecar_close(SlushSidecar *s);
int slush_sidecar_fetch(const SlushSidecar *s, const uint8_t *fasta, size_t fasta_len,
                        uint32_t rid, const uint8_t **out, size_t *out_len);

/* Random access to bundled normalized sequences (<index>.seqs). */
typedef struct {
    int fd;
    const uint8_t *map;
    size_t len;
    uint64_t n;
    size_t offsets_start;
} SlushBundle;

int slush_bundle_load(SlushBundle *b, const char *index_path, uint64_t expected_n,
                      char *err, size_t errsz);
void slush_bundle_close(SlushBundle *b);
/* Returns a malloc'd normalized sequence. */
int slush_bundle_fetch(const SlushBundle *b, uint32_t rid, uint8_t **out, size_t *out_len);

const uint8_t *slush_index_sketch(const SlushIndex *idx, uint32_t rid);
int slush_index_ref_len(const SlushIndex *idx, uint32_t rid, uint32_t *out);

uint32_t slush_pkey_at(const SlushPostings *t, size_t i);
uint64_t slush_ekey_at(const SlushPostings *t, size_t i);
uint32_t slush_ref_at(const SlushPostings *t, size_t i);
/* Posting indices sharing the key's bucket prefix. Filter by full key. */
void slush_prange(const SlushPostings *t, uint64_t key, size_t *lo, size_t *hi);

#endif /* SLUSH_INDEX_H */
