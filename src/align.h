#ifndef SLUSH_ALIGN_H
#define SLUSH_ALIGN_H

#include <stddef.h>
#include <stdint.h>

#include "config.h"

typedef enum { SLUSH_ALIGN_GLOBAL = 0, SLUSH_ALIGN_LOCAL } SlushAlignMode;

typedef struct {
    int32_t score;
    size_t matches, aln_len, q_aligned, t_aligned;
    size_t qstart, qend, sstart, send; /* 1-based inclusive */
} SlushAlignment;

/* 1 on success, 0 for empty inputs or an over-budget/skipped alignment. */
int slush_align(const uint8_t *query, size_t qlen, const uint8_t *target, size_t tlen,
                SlushAlphabet alphabet, SlushAlignMode mode, SlushAlignment *out);

/* ksw2 global alignment (BLOSUM62 protein / match-mismatch nt).
 * Returns 0 when unavailable for these inputs (e.g. ambiguous nt
 * bytes); scores are identical to the scalar global DP. */
int slush_align_gg2(const uint8_t *query, size_t qlen, const uint8_t *target, size_t tlen,
                    SlushAlphabet alphabet, SlushAlignment *out);

/* Banded variant: the alignment path is constrained to |i-j| <= band
 * (band < 0 = unbanded). Caller centres the expected diagonal at 0 by
 * construction of the slices. The result is the optimum within the
 * band, which equals the global optimum when the true path stays
 * inside it (near-exact slices); returns 0 if the end point itself
 * lies outside the band. */
int slush_align_gg2_band(const uint8_t *query, size_t qlen, const uint8_t *target, size_t tlen,
                         SlushAlphabet alphabet, int band, SlushAlignment *out);

/* Anchor extension via ksw2 extz2 (SIMD): extend an exact anchor seed
 * at (aq, at) spanning alen bases in both directions within the q/t
 * slices, banded to drift allowance `band`. Combined stats are
 * reported in slice coordinates. Ambiguous nt bytes are wildcards.
 * Returns 0 when unavailable (e.g. non-SSE2 build). */
int slush_align_anchor_extend(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                              SlushAlphabet alpha, size_t aq, size_t at, size_t alen,
                              int band, SlushAlignment *out);

/* Sum of diagonal scores for an identical sequence (trivial C-hit evidence). */
int32_t slush_aln_self_score(const uint8_t *seq, size_t len, SlushAlphabet alphabet);

/* Free the calling thread's reusable DP scratch buffers. */
void slush_align_thread_cleanup(void);

double slush_aln_pident(const SlushAlignment *a);
double slush_aln_qcov(const SlushAlignment *a, size_t qlen);
double slush_aln_tcov(const SlushAlignment *a, size_t tlen);

#endif /* SLUSH_ALIGN_H */
