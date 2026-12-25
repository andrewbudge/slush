#ifndef SLUSH_SKETCH_H
#define SLUSH_SKETCH_H

#include <stddef.h>
#include <stdint.h>

#include "config.h"

/* Frozen sketch definition. */
typedef struct {
    int k;
    int bins;
    SlushAlphabet alphabet;
    int canonical;
} SlushSketchParams;

/* Valid bin counts are powers of two in [32, SLUSH_MAX_BINS]; sketches
 * and band-key arrays sized by these bounds live on the stack. */
#define SLUSH_MAX_BINS 4096
#define SLUSH_MAX_BANDS (SLUSH_MAX_BINS / 4)

void slush_sp_protein_default(SlushSketchParams *p);
int slush_sp_new(SlushSketchParams *p, int k, int bins, SlushAlphabet alpha, int canonical);
size_t slush_sketch_bytes(const SlushSketchParams *p);
size_t slush_tier_bands(const SlushSketchParams *p);

/* Allocates the normalized sequence; returns NULL and sets *err_pos on an
 * invalid residue. The caller owns the returned buffer. */
uint8_t *slush_normalize(const uint8_t *seq, size_t len, const SlushSketchParams *p,
                         size_t *out_len, size_t *err_pos);

/* Uracil reads as thymine everywhere nucleotide bytes are compared. */
static inline uint8_t slush_nt_norm(uint8_t b) {
    return b == 'U' ? 'T' : b;
}

/* Effective minimum query/ref length: at least max(k, 6). */
static inline size_t slush_effective_min_len(size_t min_len, int k) {
    size_t floor_len = k > 6 ? (size_t)k : 6;
    return min_len > floor_len ? min_len : floor_len;
}

void slush_revcomp(const uint8_t *seq, size_t len, uint8_t *out);
uint64_t slush_exact_key(const uint8_t *norm, size_t len, const SlushSketchParams *p);

/* Writes bins bytes (8 bits per bin, low byte of the bin minimum). */
void slush_sketch(const uint8_t *norm, size_t len, const SlushSketchParams *p,
                  uint8_t *out);

/* Free the calling thread's retained sketch scratch buffers. */
void slush_sketch_thread_cleanup(void);

uint32_t slush_matching_bins(const uint8_t *a, const uint8_t *b, size_t bytes);
uint32_t slush_sketch_score(uint32_t bin_distance, int bins);

/* Writes tier band keys (4 bins, 32 bits each); returns the number written. */
size_t slush_band_keys(const uint8_t *sk, const SlushSketchParams *p, uint32_t *out);

#endif /* SLUSH_SKETCH_H */
