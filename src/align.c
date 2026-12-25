#include "align.h"

#include "sketch.h"
#include "util.h"

#include <limits.h>
#include <pthread.h>
#include <stdlib.h>
#include <string.h>

#include "ksw2.h"

/* BLOSUM62 over "ARNDCQEGHILKMFPSTWYV" (scripts/blosum62.csv). */
static const int BLOSUM62[20][20] = {
    {4,-1,-2,-2,0,-1,-1,0,-2,-1,-1,-1,-1,-2,-1,1,0,-3,-2,0},
    {-1,5,0,-2,-3,1,0,-2,0,-3,-2,2,-1,-3,-2,-1,-1,-3,-2,-3},
    {-2,0,6,1,-3,0,0,0,1,-3,-3,0,-2,-3,-2,1,0,-4,-2,-3},
    {-2,-2,1,6,-3,0,2,-1,-1,-3,-4,-1,-3,-3,-1,0,-1,-4,-3,-3},
    {0,-3,-3,-3,9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
    {-1,1,0,0,-3,5,2,-2,0,-3,-2,1,0,-3,-1,0,-1,-2,-1,-2},
    {-1,0,0,2,-4,2,5,-2,0,-3,-3,1,-2,-3,-1,0,-1,-3,-2,-2},
    {0,-2,0,-1,-3,-2,-2,6,-2,-4,-4,-2,-3,-3,-2,0,-2,-2,-3,-3},
    {-2,0,1,-1,-3,0,0,-2,8,-3,-3,-1,-2,-1,-2,-1,-2,-2,2,-3},
    {-1,-3,-3,-3,-1,-3,-3,-4,-3,4,2,-3,1,0,-3,-2,-1,-3,-1,3},
    {-1,-2,-3,-4,-1,-2,-3,-4,-3,2,4,-2,2,0,-3,-2,-1,-2,-1,1},
    {-1,2,0,-1,-3,1,1,-2,-1,-3,-2,5,-1,-3,-1,0,-1,-3,-2,-2},
    {-1,-1,-2,-3,-1,0,-2,-3,-2,1,2,-1,5,0,-2,-1,-1,-1,-1,1},
    {-2,-3,-3,-3,-2,-3,-3,-3,-1,0,0,-3,0,6,-4,-2,-2,1,3,-1},
    {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4,7,-1,-1,-4,-3,-2},
    {1,-1,1,0,-1,0,0,0,-1,-2,-2,0,-1,-2,-1,4,1,-3,-2,-2},
    {0,-1,0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1,1,5,-2,-2,0},
    {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1,1,-4,-3,-2,11,2,-3},
    {-2,-2,-2,-3,-2,-1,-2,-3,2,-1,-1,-2,-1,3,-3,-2,-2,2,7,-1},
    {0,-3,-3,-3,-1,-2,-2,-3,-3,3,1,-2,1,-1,-2,-2,0,-3,-1,4},
};

static int aa_index(uint8_t b) {
    switch (b) {
        case 'A': return 0;  case 'R': return 1;  case 'N': return 2;  case 'D': return 3;
        case 'C': return 4;  case 'Q': return 5;  case 'E': return 6;  case 'G': return 7;
        case 'H': return 8;  case 'I': return 9;  case 'L': return 10; case 'K': return 11;
        case 'M': return 12; case 'F': return 13; case 'P': return 14; case 'S': return 15;
        case 'T': return 16; case 'W': return 17; case 'Y': return 18; case 'V': return 19;
        default: return -1;
    }
}

/* 27x27 int8 ksw2 matrix: symbols 0-25 are 'A'-'Z', 26 is '*'.
 * Standard residues use BLOSUM62, non-standard follow pair_score
 * (X/X=-1, Z/Z=4, other equal=1). The '*' symbol exists because
 * normalized protein sequences may contain it, and encoding it as 20
 * conflated it with 'U' (scored as a match where pair_score gives -1;
 * caught by the equivalence fuzz test). */
#define KSW_SYMBOLS 27
static int8_t ksw_matrix[KSW_SYMBOLS * KSW_SYMBOLS];
static pthread_once_t ksw_once = PTHREAD_ONCE_INIT;
/* BLOSUM62 rows/cols above follow the "ARNDCQEGHILKMFPSTWYV" order
 * that aa_index() encodes. */

static void init_ksw_matrix(void) {
    static const char SYMS[KSW_SYMBOLS + 1] = "ABCDEFGHIJKLMNOPQRSTUVWXYZ*";
    int sym_aa[KSW_SYMBOLS];
    for (int i = 0; i < KSW_SYMBOLS; i++) sym_aa[i] = aa_index((uint8_t)SYMS[i]);
    for (int i = 0; i < KSW_SYMBOLS; i++) {
        for (int j = 0; j < KSW_SYMBOLS; j++) {
            int vi = sym_aa[i], vj = sym_aa[j];
            if (vi >= 0 && vj >= 0)
                ksw_matrix[i * KSW_SYMBOLS + j] = (int8_t)BLOSUM62[vi][vj];
            else if (i == j) ksw_matrix[i * KSW_SYMBOLS + j] =
                SYMS[i] == 'X' ? -1 : SYMS[i] == 'Z' ? 4 : 1;
            else ksw_matrix[i * KSW_SYMBOLS + j] = -1;
        }
    }
}

/* Fill SlushAlignment from CIGAR-accumulated counters. */
static void finish_aln(SlushAlignment *out, int score, size_t matches,
                       size_t aln_len, size_t qpos, size_t tpos,
                       size_t qstart, size_t sstart) {
    out->score = score;
    out->matches = matches;
    out->aln_len = aln_len;
    out->q_aligned = qpos;
    out->t_aligned = tpos;
    out->qstart = qstart;
    out->qend = qstart + qpos - 1;
    out->sstart = sstart;
    out->send = sstart + tpos - 1;
}

static int pair_score(uint8_t a, uint8_t b, SlushAlphabet alpha) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) {
        return slush_nt_norm(a) == slush_nt_norm(b) ? 2 : -3;
    }
    int i = aa_index(a), j = aa_index(b);
    if (i >= 0 && j >= 0) return BLOSUM62[i][j];
    if (a == b) {
        if (a == 'X') return -1;
        if (a == 'Z') return 4;
        return 1;
    }
    return -1;
}

/* SIMD global alignment via ksw2 (minimap2's SSE2 kernel).
 * Linear -5 gap cost via affine gapo=0, gape=5.
 * Falls through for local mode and nucleotide (scalar DP handles those). */
static const int8_t NT_MAT5[25] = {
    2,-3,-3,-3,0,  -3,2,-3,-3,0,  -3,-3,2,-3,0,  -3,-3,-3,2,0,  0,0,0,0,0
};

typedef int (*gg2_fn_t)(void *, int, const uint8_t *, int, const uint8_t *,
                        int8_t, const int8_t *, int8_t, int8_t, int,
                        int *, int *, uint32_t **);
typedef void (*extz2_fn_t)(void *, int, const uint8_t *, int, const uint8_t *,
                           int8_t, const int8_t *, int8_t, int8_t, int, int,
                           int, int, ksw_extz_t *);

/* Resolved kernel dispatch (gg2 + extz2): defaults to the SSE2 kernels
 * (stubs on non-SSE2 builds), upgraded to AVX2 once by init_avx2_caps
 * (runtime CPUID via __builtin_cpu_supports), never via compile-time
 * -march, so release binaries stay portable. SLUSH_NO_AVX2=1 forces
 * the SSE2 kernels (golden A/B checks and non-AVX2 hosts). Callers run
 * pthread_once(&avx2_once, ...) once at entry before using these. */
static gg2_fn_t gg2_kernel = ksw_gg2_sse;
static extz2_fn_t extz2_kernel = ksw_extz2_sse;
static pthread_once_t avx2_once = PTHREAD_ONCE_INIT;
static void init_avx2_caps(void) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2") && getenv("SLUSH_NO_AVX2") == NULL) {
        gg2_kernel = ksw_gg2_avx2;
        extz2_kernel = ksw_extz2_avx2;
    }
#endif
    (void)extz2_kernel; /* read only under __SSE2__ (extz_run) */
}

/* Scoring matrix for an alphabet: protein uses the lazily built
 * 27-symbol BLOSUM62 matrix, nucleotide the fixed 5-symbol one. */
static const int8_t *ksw_matrix_for(SlushAlphabet alpha, int *nsym) {
    if (alpha == SLUSH_ALPHA_PROTEIN) {
        pthread_once(&ksw_once, init_ksw_matrix);
        *nsym = KSW_SYMBOLS;
        return ksw_matrix;
    }
    *nsym = 5;
    return NT_MAT5;
}

/* Encode one sequence for ksw2. Protein: 'A'-'Z' -> 0-25, '*' -> 26,
 * anything else -> 20. Nucleotide: A/C/G/T/U -> 0-3; other bytes fail
 * (return 0) unless nt_wildcard, where they become symbol 4 (the
 * all-zero row of NT_MAT5, used by anchor extension). */
static int encode_ksw(const uint8_t *seq, size_t len, SlushAlphabet alpha,
                      int nt_wildcard, uint8_t *out) {
    if (alpha == SLUSH_ALPHA_PROTEIN) {
        for (size_t i = 0; i < len; i++)
            out[i] = (seq[i] >= 'A' && seq[i] <= 'Z') ? (uint8_t)(seq[i] - 'A')
                   : seq[i] == '*' ? 26 : 20;
        return 1;
    }
    for (size_t i = 0; i < len; i++) {
        switch (seq[i]) {
            case 'A': out[i] = 0; break;
            case 'C': out[i] = 1; break;
            case 'G': out[i] = 2; break;
            case 'T': case 'U': out[i] = 3; break;
            default:
                if (!nt_wildcard) return 0;
                out[i] = 4; break;
        }
    }
    return 1;
}

/* Per-thread reusable encoded buffers for ksw2 calls. Alignment runs
 * on many short candidate slices per query; malloc/free pairs per
 * candidate were a visible share of search CPU in profiles. Freed by
 * slush_align_thread_cleanup() at worker exit. */
static __thread uint8_t *tls_qe, *tls_te, *tls_rq, *tls_rt;
static __thread size_t tls_qe_cap, tls_te_cap, tls_rq_cap, tls_rt_cap;

/* Retained-buffer growth is slush_ensure_cap (util.h), elem size 1. */

static int align_gg2_ksw2(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                          SlushAlphabet alpha, int band, SlushAlignment *out) {
    if (n == 0 || m == 0 || n > INT32_MAX || m > INT32_MAX) return 0;
    uint8_t *qe = slush_ensure_cap((void **)&tls_qe, &tls_qe_cap, n, 1);
    uint8_t *te = slush_ensure_cap((void **)&tls_te, &tls_te_cap, m, 1);
    int nsym;
    const int8_t *mat = ksw_matrix_for(alpha, &nsym);
    /* ACGT fast path (U counts as T, matching pair_score); any
     * ambiguous nt byte falls back to scalar DP (return 0). */
    if (!encode_ksw(q, n, alpha, 0, qe) || !encode_ksw(t, m, alpha, 0, te))
        return 0;
    int m_cig = 0, n_cig = 0;
    uint32_t *cig = NULL;
    pthread_once(&avx2_once, init_avx2_caps);
    int score = gg2_kernel(NULL, (int)n, qe, (int)m, te, nsym, mat,
                           0, 5, band, &m_cig, &n_cig, &cig);
    if (cig == NULL) return 0;
    size_t qpos = 0, tpos = 0, matches = 0, aln_len = 0;
    for (int i = 0; i < n_cig; i++) {
        int op = cig[i] & 0xF;
        size_t len = cig[i] >> 4;
        if (op == 0) { /* M: ksw2 does not separate =/X */
            for (size_t j = 0; j < len && qpos + j < n && tpos + j < m; j++)
                if (qe[qpos + j] == te[tpos + j]) matches++;
            qpos += len; tpos += len; aln_len += len;
        } else if (op == 1) {
            qpos += len; aln_len += len;
        } else if (op == 2) {
            tpos += len; aln_len += len;
        }
    }
    free(cig);
    finish_aln(out, score, matches, aln_len, qpos, tpos, 1, 1);
    return aln_len != 0;
}

/* Public ksw2 global alignment for interpreter-style callers (db.c):
 * protein via the 27-symbol BLOSUM62 matrix, nucleotide via a 5-symbol
 * match/mismatch matrix (ACGT-only; ambiguous bytes return 0 so the
 * caller falls back to scalar DP with exact pair_score semantics).
 * band < 0 = unbanded. */
int slush_align_gg2_band(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                         SlushAlphabet alpha, int band, SlushAlignment *out) {
    return align_gg2_ksw2(q, n, t, m, alpha, band, out);
}

/* Decode one extz2 cigar over encoded slices starting at (q0, t0);
 * accumulates stats, consumed lengths, and the alignment score
 * rescored from the cigar (matrix scores + linear -5 gap bases,
 * matching the scalar DP model). The kernel's ez.max/ez.score are
 * in internal offset units and cannot be used directly. */
static void extz_decode(const uint8_t *qe, size_t q0, const uint8_t *te, size_t t0,
                        const ksw_extz_t *ez, const int8_t *mat, int nsym,
                        size_t *matches, size_t *aln_len, int32_t *score,
                        size_t *qcons, size_t *tcons) {
    size_t qp = q0, tp = t0;
    for (int i = 0; i < ez->n_cigar; i++) {
        int op = ez->cigar[i] & 0xF;
        size_t len = ez->cigar[i] >> 4;
        if (op == 0) {
            for (size_t j = 0; j < len; j++) {
                if (qe[qp + j] == te[tp + j]) (*matches)++;
                *score += mat[qe[qp + j] * nsym + te[tp + j]];
            }
            qp += len; tp += len; *aln_len += len;
        } else if (op == 1) {
            qp += len; *aln_len += len; *score -= (int32_t)len * 5;
        } else if (op == 2) {
            tp += len; *aln_len += len; *score -= (int32_t)len * 5;
        }
    }
    *qcons = qp - q0;
    *tcons = tp - t0;
}

#ifdef __SSE2__
/* One extz2 extension over already-encoded slices (right extension
 * slices start just after the anchor; left extension passes reversed
 * prefixes): widen the band by the length difference so the end point
 * stays reachable, decode on success, and report consumed lengths.
 * Z-drop disabled: confirm extensions must cross diverged segments
 * inside the chain span (the case scalar LOCAL rescued);
 * EXTZ_ONLY ends at the max-score endpoint. Returns 1 on a cigar. */
static int extz_run(const uint8_t *q, size_t qn, const uint8_t *t, size_t tn,
                    const int8_t *mat, int nsym, int band, int flag,
                    size_t *matches, size_t *aln_len, int32_t *score,
                    size_t *qcons, size_t *tcons) {
    ksw_extz_t ez;
    memset(&ez, 0, sizeof(ez));
    int w = band < 0 ? -1 : band + (int)(qn > tn ? qn - tn : tn - qn);
    *qcons = 0;
    *tcons = 0;
    extz2_kernel(NULL, (int)qn, q, (int)tn, t, (int8_t)nsym, mat,
                 0, 5, w, -1, 0, flag, &ez);
    if (ez.cigar == NULL) return 0;
    extz_decode(q, 0, t, 0, &ez, mat, nsym, matches, aln_len, score, qcons, tcons);
    free(ez.cigar);
    return 1;
}

int slush_align_anchor_extend(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                              SlushAlphabet alpha, size_t aq, size_t at, size_t alen,
                              int band, SlushAlignment *out) {
    if (n == 0 || m == 0 || alen == 0 || aq + alen > n || at + alen > m) return 0;
    if (n > INT32_MAX || m > INT32_MAX) return 0;
    uint8_t *qe = slush_ensure_cap((void **)&tls_qe, &tls_qe_cap, n, 1);
    uint8_t *te = slush_ensure_cap((void **)&tls_te, &tls_te_cap, m, 1);
    int nsym;
    const int8_t *mat = ksw_matrix_for(alpha, &nsym);
    int flag = KSW_EZ_GENERIC_SC | KSW_EZ_EXTZ_ONLY;
    pthread_once(&avx2_once, init_avx2_caps);
    /* Ambiguous nt bytes become the neutral wildcard symbol (row 4 of
     * NT_MAT5 is all-zero): score 0 against anything, unlike the gg2
     * path which refuses ambiguous slices entirely. Encoding with
     * nt_wildcard always succeeds. */
    (void)encode_ksw(q, n, alpha, 1, qe);
    (void)encode_ksw(t, m, alpha, 1, te);
    size_t matches = 0, aln_len = 0;
    int32_t iscore = 0;
    for (size_t j = 0; j < alen; j++) {
        if (qe[aq + j] == te[at + j]) matches++;
        iscore += mat[qe[aq + j] * nsym + te[at + j]];
    }
    aln_len += alen;
    size_t q_start0 = aq, t_start0 = at;
    size_t q_end0 = aq + alen, t_end0 = at + alen; /* exclusive */
    /* Right extension from just after the anchor. */
    {
        size_t rq = n - (aq + alen), rt = m - (at + alen);
        if (rq > 0 && rt > 0) {
            size_t qc = 0, tc = 0;
            if (extz_run(qe + aq + alen, rq, te + at + alen, rt, mat, nsym,
                         band, flag, &matches, &aln_len, &iscore, &qc, &tc)) {
                q_end0 = aq + alen + qc;
                t_end0 = at + alen + tc;
            }
        }
    }
    /* Left extension on reversed prefixes (anchor excluded). */
    {
        size_t lq = aq, lt = at;
        if (lq > 0 && lt > 0) {
            uint8_t *qrev = slush_ensure_cap((void **)&tls_rq, &tls_rq_cap, lq, 1);
            uint8_t *trev = slush_ensure_cap((void **)&tls_rt, &tls_rt_cap, lt, 1);
            for (size_t i = 0; i < lq; i++) qrev[i] = qe[aq - 1 - i];
            for (size_t i = 0; i < lt; i++) trev[i] = te[at - 1 - i];
            size_t qc = 0, tc = 0;
            if (extz_run(qrev, lq, trev, lt, mat, nsym, band, flag,
                         &matches, &aln_len, &iscore, &qc, &tc)) {
                q_start0 = aq - qc;
                t_start0 = at - tc;
            }
        }
    }
    finish_aln(out, iscore, matches, aln_len, q_end0 - q_start0,
               t_end0 - t_start0, q_start0 + 1, t_start0 + 1);
    return aln_len > 0;
}
#else
int slush_align_anchor_extend(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                              SlushAlphabet alpha, size_t aq, size_t at, size_t alen,
                              int band, SlushAlignment *out) {
    (void)q; (void)n; (void)t; (void)m; (void)alpha;
    (void)aq; (void)at; (void)alen; (void)band; (void)out;
    return 0;
}
#endif

#define MAX_ALIGN_CELLS 16000000u
#define MAX_BANDED_CELLS 64000000u
#define NEG_INF (-1000000000)

static int bases_match(uint8_t a, uint8_t b, SlushAlphabet alpha) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) return slush_nt_norm(a) == slush_nt_norm(b);
    return a == b;
}

/* Per-alignment residue encoding for the scalar DP inner loops:
 * encode both sequences once (O(n+m)) instead of aa_index/BLOSUM
 * lookups per cell (O(n*m)). Protein codes: 0-19 standard residues,
 * 20+b for any other byte b, scored via pair_mat (built from
 * pair_score itself, so semantics are identical). Nucleotide codes
 * are the U-normalized byte; score is match/mismatch by equality. */
#define PAIR_CODES 276
static int8_t pair_mat[PAIR_CODES * PAIR_CODES];
static pthread_once_t pair_once = PTHREAD_ONCE_INIT;

static int pair_code(uint8_t b) {
    int ix = aa_index(b);
    return ix >= 0 ? ix : 20 + b;
}

static void init_pair_mat(void) {
    for (int a = 0; a < 256; a++)
        for (int b = 0; b < 256; b++)
            pair_mat[pair_code((uint8_t)a) * PAIR_CODES + pair_code((uint8_t)b)] =
                (int8_t)pair_score((uint8_t)a, (uint8_t)b, SLUSH_ALPHA_PROTEIN);
}

static __thread uint16_t *enc_q_buf, *enc_t_buf;
static __thread size_t enc_q_cap, enc_t_cap;

static void encode_pair(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                        SlushAlphabet alpha, const uint16_t **qe_out, const uint16_t **te_out) {
    size_t need = n > m ? n : m;
    enc_q_buf = slush_ensure_cap((void **)&enc_q_buf, &enc_q_cap, need, sizeof(uint16_t));
    enc_t_buf = slush_ensure_cap((void **)&enc_t_buf, &enc_t_cap, need, sizeof(uint16_t));
    if (alpha == SLUSH_ALPHA_PROTEIN) {
        pthread_once(&pair_once, init_pair_mat);
        for (size_t i = 0; i < n; i++) enc_q_buf[i] = (uint16_t)pair_code(q[i]);
        for (size_t i = 0; i < m; i++) enc_t_buf[i] = (uint16_t)pair_code(t[i]);
    } else {
        for (size_t i = 0; i < n; i++) enc_q_buf[i] = slush_nt_norm(q[i]);
        for (size_t i = 0; i < m; i++) enc_t_buf[i] = slush_nt_norm(t[i]);
    }
    *qe_out = enc_q_buf;
    *te_out = enc_t_buf;
}

/* Reusable per-thread DP scratch. */
static __thread int32_t *score_buf;
static __thread uint8_t *dir_buf;
static __thread size_t score_cap, dir_cap;

static void ensure_dp_buffers(size_t cells) {
    score_buf = slush_ensure_cap((void **)&score_buf, &score_cap, cells, sizeof(int32_t));
    dir_buf = slush_ensure_cap((void **)&dir_buf, &dir_cap, cells, sizeof(uint8_t));
}

void slush_align_thread_cleanup(void) {
    free(score_buf);
    free(dir_buf);
    free(enc_q_buf);
    free(enc_t_buf);
    free(tls_qe);
    free(tls_te);
    free(tls_rq);
    free(tls_rt);
    score_buf = NULL;
    dir_buf = NULL;
    enc_q_buf = NULL;
    enc_t_buf = NULL;
    tls_qe = NULL;
    tls_te = NULL;
    tls_rq = NULL;
    tls_rt = NULL;
    score_cap = 0;
    dir_cap = 0;
    enc_q_cap = 0;
    enc_t_cap = 0;
    tls_qe_cap = 0;
    tls_te_cap = 0;
    tls_rq_cap = 0;
    tls_rt_cap = 0;
    ksw_gg2_sse_cleanup();
    ksw_gg2_avx2_cleanup();
    ksw_extz2_avx2_cleanup();
}

static void finish_traceback(size_t i, size_t j, size_t q_end, size_t s_end,
                             const uint8_t *query, const uint8_t *target,
                             SlushAlphabet alpha, const uint8_t *dir, size_t width,
                             long dmin, int banded, int32_t score_at_end,
                             SlushAlignment *out, int *edge_touch) {
    size_t matches = 0, aln_len = 0, q_aln = 0, t_aln = 0;
    if (edge_touch) *edge_touch = 0;
    long dmax_edge = dmin + (long)width - 1;
    while (i > 0 || j > 0) {
        long d = (long)i - (long)j;
        /* A banded path that touches the band edge (other than at the
         * endpoint cell where traceback starts) may be suboptimal: the
         * true optimum may leave the band there. Caller falls back to
         * exact DP when this is set. */
        if (edge_touch && banded && (i != q_end || j != s_end)
            && (d == dmin || d == dmax_edge))
            *edge_touch = 1;
        uint8_t dv;
        if (banded) {
            if (d < dmin || d >= dmin + (long)width) break;
            dv = dir[i * width + (size_t)(d - dmin)];
        } else {
            dv = dir[i * width + j];
        }
        if (dv == 0) {
            if (i == 0 || j == 0) break;
            if (bases_match(query[i - 1], target[j - 1], alpha)) matches++;
            i--; j--; aln_len++; q_aln++; t_aln++;
        } else if (dv == 1) {
            i--; aln_len++; q_aln++;
        } else if (dv == 2) {
            j--; aln_len++; t_aln++;
        } else {
            break;
        }
    }
    finish_aln(out, score_at_end, matches, aln_len, q_aln, t_aln, i + 1, j + 1);
    /* finish_aln derives the ends from the starts and consumed counts;
     * they equal q_end/s_end by the traceback invariant. */
    out->qend = q_end;
    out->send = s_end;
}

static int align_full(const uint8_t *query, size_t n, const uint8_t *target, size_t m,
                      SlushAlphabet alpha, SlushAlignMode mode, SlushAlignment *out) {
    if (n == 0 || m == 0 || (double)(n + 1) * (double)(m + 1) > MAX_ALIGN_CELLS) return 0;
    size_t w = m + 1, cells = (n + 1) * w;
    ensure_dp_buffers(cells);
    int32_t *score = score_buf;
    uint8_t *dir = dir_buf;
    memset(score, 0, cells * sizeof(int32_t));
    memset(dir, 3, cells);
    int local = mode == SLUSH_ALIGN_LOCAL;
    const int gap = -5;
    if (!local) {
        for (size_t i = 1; i <= n; i++) { score[i * w] = (int32_t)i * gap; dir[i * w] = 1; }
        for (size_t j = 1; j <= m; j++) { score[j] = (int32_t)j * gap; dir[j] = 2; }
    }
    const uint16_t *qe, *te;
    encode_pair(query, n, target, m, alpha, &qe, &te);
    const int is_prot = alpha == SLUSH_ALPHA_PROTEIN;
    int32_t best = INT32_MIN;
    size_t bi = 0, bj = 0;
    for (size_t i = 1; i <= n; i++) {
        for (size_t j = 1; j <= m; j++) {
            size_t at = i * w + j;
            int32_t v = score[at - w - 1]
                      + (is_prot ? pair_mat[qe[i - 1] * PAIR_CODES + te[j - 1]]
                                 : (qe[i - 1] == te[j - 1] ? 2 : -3));
            uint8_t d = 0;
            int32_t up = score[at - w] + gap, left = score[at - 1] + gap;
            if (up > v) { v = up; d = 1; }
            if (left > v) { v = left; d = 2; }
            if (local && v < 0) { v = 0; d = 3; }
            score[at] = v;
            dir[at] = d;
            if (v > best) { best = v; bi = i; bj = j; }
        }
    }
    size_t ei = local ? bi : n, ej = local ? bj : m;
    int32_t end_score = score[ei * w + ej];
    finish_traceback(ei, ej, ei, ej, query, target, alpha, dir, w, 0, 0, end_score, out, NULL);
    return out->aln_len != 0;
}

static int align_banded(const uint8_t *query, size_t n, const uint8_t *target, size_t m,
                        SlushAlphabet alpha, SlushAlignMode mode, long dmin, long dmax,
                        SlushAlignment *out, int *edge_touch) {
    if (n == 0 || m == 0 || dmax < dmin) return 0;
    size_t width = (size_t)(dmax - dmin + 1);
    if ((double)(n + 1) * (double)width > MAX_BANDED_CELLS) return 0;
    size_t cells = (n + 1) * width;
    ensure_dp_buffers(cells);
    int32_t *score = score_buf;
    uint8_t *dir = dir_buf;
    for (size_t i = 0; i < cells; i++) { score[i] = NEG_INF; dir[i] = 3; }
    int local = mode == SLUSH_ALIGN_LOCAL;
    const int gap = -5;
    long in_lo = dmin, in_hi = dmax;
    for (size_t j = 0; j <= m; j++) {
        long d = -(long)j;
        if (d >= in_lo && d <= in_hi) {
            size_t at = (size_t)d + (size_t)(-dmin);
            score[at] = local ? 0 : (int32_t)j * gap;
            dir[at] = (!local && j > 0) ? 2 : 3;
        }
    }
    for (size_t i = 1; i <= n; i++) {
        long d = (long)i;
        if (d >= in_lo && d <= in_hi) {
            size_t at = i * width + (size_t)(d - dmin);
            score[at] = local ? 0 : (int32_t)i * gap;
            dir[at] = local ? 3 : 1;
        }
    }
    const uint16_t *qe, *te;
    encode_pair(query, n, target, m, alpha, &qe, &te);
    const int is_prot = alpha == SLUSH_ALPHA_PROTEIN;
    int32_t best = INT32_MIN;
    size_t bi = 0, bj = 0;
    for (size_t i = 1; i <= n; i++) {
        long js = (long)i - dmax > 1 ? (long)i - dmax : 1;
        long je = (long)i - dmin < (long)m ? (long)i - dmin : (long)m;
        for (long jl = js; jl <= je; jl++) {
            size_t j = (size_t)jl;
            long d = (long)i - (long)j;
            size_t at = i * width + (size_t)(d - dmin);
            int32_t v = NEG_INF;
            uint8_t dv = 3;
            int32_t diag = score[(i - 1) * width + (size_t)(d - dmin)];
            if (diag > NEG_INF / 2) {
                v = diag + (is_prot ? pair_mat[qe[i - 1] * PAIR_CODES + te[j - 1]]
                                    : (qe[i - 1] == te[j - 1] ? 2 : -3));
                dv = 0;
            }
            if (d - 1 >= dmin) {
                int32_t up = score[(i - 1) * width + (size_t)(d - 1 - dmin)];
                if (up > NEG_INF / 2 && up + gap > v) { v = up + gap; dv = 1; }
            }
            if (d + 1 <= dmax) {
                int32_t left = score[i * width + (size_t)(d + 1 - dmin)];
                if (left > NEG_INF / 2 && left + gap > v) { v = left + gap; dv = 2; }
            }
            if (local && v < 0) { v = 0; dv = 3; }
            score[at] = v;
            dir[at] = dv;
            if (v > best) { best = v; bi = i; bj = j; }
        }
    }
    size_t ei = local ? bi : n, ej = local ? bj : m;
    long de = (long)ei - (long)ej;
    int ok = de >= in_lo && de <= in_hi;
    int32_t end_score = ok ? score[ei * width + (size_t)(de - dmin)] : 0;
    if (ok && end_score > NEG_INF / 2)
        finish_traceback(ei, ej, ei, ej, query, target, alpha, dir, width, dmin, 1, end_score, out, edge_touch);
    return ok && out->aln_len != 0;
}

/* Best shared k-mer diagonal by vote count. */
typedef struct { uint64_t key; size_t pos; } Win;

static int cmp_win(const void *a, const void *b) {
    const Win *x = a, *y = b;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    return x->pos < y->pos ? -1 : (x->pos > y->pos ? 1 : 0);
}

static uint64_t window_key(const uint8_t *seq, size_t pos, size_t k, SlushAlphabet alpha,
                           int *ok) {
    uint64_t key = 0;
    *ok = 1;
    for (size_t z = 0; z < k; z++) {
        uint8_t b = seq[pos + z];
        if (alpha == SLUSH_ALPHA_NUCLEOTIDE) {
            if (b == 'U') b = 'T';
            uint64_t code = b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : b == 'T' ? 3 : 4;
            if (code == 4) { *ok = 0; return 0; }
            key = (key << 2) | code;
        } else {
            key = (key << 8) | b;
        }
    }
    return key;
}

typedef struct { long d; size_t votes; } Vote;

static int cmp_vote(const void *a, const void *b) {
    const Vote *x = a, *y = b;
    if (x->votes != y->votes) return x->votes > y->votes ? -1 : 1;
    long ax = x->d < 0 ? -x->d : x->d, ay = y->d < 0 ? -y->d : y->d;
    if (ax != ay) return ax < ay ? -1 : 1;
    return x->d < y->d ? -1 : (x->d > y->d ? 1 : 0);
}

static int anchor_diagonal(const uint8_t *q, size_t qlen, const uint8_t *t, size_t tlen,
                           SlushAlphabet alpha, long *out, size_t *out_best,
                           size_t *out_second) {
    size_t k = alpha == SLUSH_ALPHA_NUCLEOTIDE ? 12 : 5;
    if (qlen < k || tlen < k) return 0;
    size_t nt = tlen - k + 1;
    Win *wins = xmalloc(nt * sizeof(Win));
    size_t nw = 0;
    for (size_t p = 0; p < nt; p++) {
        int ok;
        uint64_t key = window_key(t, p, k, alpha, &ok);
        if (ok) { wins[nw].key = key; wins[nw].pos = p; nw++; }
    }
    qsort(wins, nw, sizeof(Win), cmp_win);
    /* Distinct diagonals can exceed the number of query windows: one
     * query window matching up to 32 target windows (repetitive k-mers)
     * yields up to 32 distinct diagonals. Grow dynamically. */
    size_t cap = qlen - k + 1;
    Vote *votes = xmalloc(cap * sizeof(Vote));
    size_t nv = 0;
    for (size_t qp = 0; qp + k <= qlen; qp++) {
        int ok;
        uint64_t key = window_key(q, qp, k, alpha, &ok);
        if (!ok) continue;
        size_t lo = 0, hi = nw;
        while (lo < hi) {
            size_t mid = (lo + hi) / 2;
            if (wins[mid].key < key) lo = mid + 1;
            else hi = mid;
        }
        for (size_t i = lo; i < nw && wins[i].key == key && i < lo + 32; i++) {
            long d = (long)qp - (long)wins[i].pos;
            size_t j;
            for (j = 0; j < nv && votes[j].d != d; j++) {}
            if (j == nv) {
                if (nv == cap) {
                    cap *= 2;
                    votes = xrealloc(votes, cap * sizeof(Vote));
                }
                votes[nv].d = d; votes[nv].votes = 1; nv++;
            }
            else votes[j].votes++;
        }
    }
    int found = 0;
    if (nv > 0) {
        qsort(votes, nv, sizeof(Vote), cmp_vote);
        *out = votes[0].d;
        if (out_best) *out_best = votes[0].votes;
        if (out_second) *out_second = nv > 1 ? votes[1].votes : 0;
        found = 1;
    }
    XFREE(votes);
    XFREE(wins);
    return found;
}

static int align_oriented(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                          SlushAlphabet alpha, SlushAlignMode mode, SlushAlignment *out) {
    if (n == 0 || m == 0) return 0;
    double full_cells = (double)(n + 1) * (double)(m + 1);
    if (full_cells <= MAX_ALIGN_CELLS) {
        /* SIMD global first for protein: ksw2 SSE beats the scalar banded
         * DP even unbanded at these sizes, and skips anchor voting.
         * (Scores are identical; rare tied-optimal CIGARs may differ —
         * make check validates the golden fixtures.) */
        if (mode == SLUSH_ALIGN_GLOBAL && alpha == SLUSH_ALPHA_PROTEIN
            && align_gg2_ksw2(q, n, t, m, alpha, -1, out))
            return 1;
        /* Large matrix: try an exact band around the best-voted diagonal first
         * when the band covers a small fraction of the full DP. The banded DP
         * uses the same recurrence and tie-breaking, so a contained optimum is
         * bit-identical to the full DP. */
        if (full_cells > 5000) {
            long d0 = 0;
            size_t anchor_best = 0, anchor_second = 0;
            if (anchor_diagonal(q, n, t, m, alpha, &d0, &anchor_best, &anchor_second)) {
                long margin = (long)(n / 5);
                if (margin < 32) margin = 32;
                if (margin > 512) margin = 512;
                long dmin = d0 - margin, dmax = d0 + margin;
                int spans_ends = dmin <= 0 && dmax >= (long)n - (long)m
                                 && dmin <= (long)n - (long)m && dmax >= 0;
                double band_cells = (double)(n + 1) * (double)(dmax - dmin + 1);
                /* Accept the banded result only when (a) the anchor
                 * diagonal is uniquely dominant — at least half the
                 * shorter sequence's windows and at least twice the
                 * runner-up, as true for near-exact alignments and
                 * false for repetitive/duplicated ambiguity where the
                 * banded optimum can sit on the wrong diagonal region
                 * entirely (equivalence fuzz test) — and
                 * (b) the path stays off the band edge (possible
                 * excursion outside). Otherwise exact DP decides.
                 * The over-budget local slice path below remains
                 * heuristic by necessity. */
                size_t kk = alpha == SLUSH_ALPHA_NUCLEOTIDE ? 12 : 5;
                size_t shorter = n < m ? n : m;
                size_t minwin = shorter >= kk ? shorter - kk + 1 : 0;
                /* Uniquely dominant: >=50% of the shorter sequence's
                 * windows and >=2x the runner-up diagonal (rejects
                 * duplicated-region ambiguity). */
                int dominant = minwin > 0 && anchor_best * 2 >= minwin
                            && anchor_best >= 2 * anchor_second;
                int edge_touch = 0;
                if (dominant && (mode == SLUSH_ALIGN_LOCAL || spans_ends)
                    && band_cells * 2 < full_cells
                    && align_banded(q, n, t, m, alpha, mode, dmin, dmax, out, &edge_touch)
                    && !edge_touch)
                    return 1;
            }
        }
        /* No second SIMD attempt: the protein-global case already
         * attempted above is the only one align_gg2_ksw2 serves here. */
        return align_full(q, n, t, m, alpha, mode, out);
    }
    if (mode == SLUSH_ALIGN_GLOBAL) {
        size_t span = n > m ? n : m;
        long margin = (long)(span / 20);
        if (margin < 64) margin = 64;
        if (margin > 1024) margin = 1024;
        long dend = (long)n - (long)m;
        long dmin = (dend < 0 ? dend : 0) - margin;
        long dmax = (dend > 0 ? dend : 0) + margin;
        return align_banded(q, n, t, m, alpha, mode, dmin, dmax, out, NULL);
    }
    /* Over-budget local: anchor-sliced band. */
    long d0 = 0;
    if (!anchor_diagonal(q, n, t, m, alpha, &d0, NULL, NULL)) return 0;
    const long margin = 512;
    long il = d0 - margin;
    long ih = d0 + (long)m + margin;
    if (il < 0) il = 0;
    if (ih > (long)n) ih = (long)n;
    if (ih < 0) ih = 0;
    long jl = -d0 - margin;
    long jh = -d0 + ih + margin;
    if (jl < 0) jl = 0;
    if (jh > (long)m) jh = (long)m;
    if (jh < 0) jh = 0;
    if (ih <= il || jh <= jl) return 0;
    size_t i_lo = (size_t)il, i_hi = (size_t)ih, j_lo = (size_t)jl, j_hi = (size_t)jh;
    long d0_slice = d0 - ((long)i_lo - (long)j_lo);
    if (!align_banded(q + i_lo, i_hi - i_lo, t + j_lo, j_hi - j_lo, alpha, mode,
                      d0_slice - margin, d0_slice + margin, out, NULL)) return 0;
    out->qstart += i_lo;
    out->qend += i_lo;
    out->sstart += j_lo;
    out->send += j_lo;
    return 1;
}

int slush_align(const uint8_t *q, size_t qlen, const uint8_t *t, size_t tlen,
                SlushAlphabet alpha, SlushAlignMode mode, SlushAlignment *out) {
    memset(out, 0, sizeof(*out));
    if (alpha != SLUSH_ALPHA_NUCLEOTIDE)
        return align_oriented(q, qlen, t, tlen, alpha, mode, out);
    SlushAlignment fwd;
    int have_fwd = align_oriented(q, qlen, t, tlen, alpha, mode, &fwd);
    uint8_t *rc = xmalloc(qlen ? qlen : 1);
    slush_revcomp(q, qlen, rc);
    int same = qlen > 0 && memcmp(rc, q, qlen) == 0;
    if (same) {
        XFREE(rc);
        if (have_fwd) *out = fwd;
        return have_fwd;
    }
    SlushAlignment rev;
    int have_rev = align_oriented(rc, qlen, t, tlen, alpha, mode, &rev);
    XFREE(rc);
    if (have_rev) {
        size_t qs = rev.qstart, qe = rev.qend;
        rev.qstart = qlen - qe + 1;
        rev.qend = qlen - qs + 1;
    }
    if (have_fwd && have_rev) {
        *out = rev.score > fwd.score ? rev : fwd;
        return 1;
    }
    if (have_fwd) { *out = fwd; return 1; }
    if (have_rev) { *out = rev; return 1; }
    return 0;
}

double slush_aln_pident(const SlushAlignment *a) {
    return a->aln_len ? 100.0 * (double)a->matches / (double)a->aln_len : 0.0;
}
double slush_aln_qcov(const SlushAlignment *a, size_t qlen) {
    return qlen ? 100.0 * (double)a->q_aligned / (double)qlen : 0.0;
}
double slush_aln_tcov(const SlushAlignment *a, size_t tlen) {
    return tlen ? 100.0 * (double)a->t_aligned / (double)tlen : 0.0;
}
