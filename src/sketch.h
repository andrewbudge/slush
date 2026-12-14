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

void slush_sp_protein_default(SlushSketchParams *p);
int slush_sp_new(SlushSketchParams *p, int k, int bins, SlushAlphabet alpha, int canonical);
size_t slush_sketch_bytes(const SlushSketchParams *p);
size_t slush_occ_words(const SlushSketchParams *p);
size_t slush_tier_bands(const SlushSketchParams *p);
size_t slush_frag_bands(const SlushSketchParams *p);

/* Allocates the normalized sequence; returns NULL and sets *err_pos on an
 * invalid residue. The caller owns the returned buffer. */
uint8_t *slush_normalize(const uint8_t *seq, size_t len, const SlushSketchParams *p,
                         size_t *out_len, size_t *err_pos);

void slush_revcomp(const uint8_t *seq, size_t len, uint8_t *out);
uint64_t slush_exact_key(const uint8_t *norm, size_t len, const SlushSketchParams *p);

/* Writes bins/2 packed bytes; if occ is non-NULL writes bins/64 occupancy
 * words (one bit per occupied bin before probe-copy fill). */
void slush_sketch(const uint8_t *norm, size_t len, const SlushSketchParams *p,
                  uint8_t *out, uint64_t *occ);

/* Free the calling thread's retained sketch scratch buffers. */
void slush_sketch_thread_cleanup(void);

uint32_t slush_matching_bins(const uint8_t *a, const uint8_t *b, size_t bytes);
uint32_t slush_sketch_score(uint32_t bin_distance, int bins);

/* Writes tier-1 / fragment band keys; returns the number written. */
size_t slush_band_keys(const uint8_t *sk, const SlushSketchParams *p, uint32_t *out);
size_t slush_frag_keys(const uint8_t *sk, const SlushSketchParams *p, uint32_t *out);

#endif /* SLUSH_SKETCH_H */
