#include "align.h"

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

/* 26x26 int8 ksw2 matrix: standard residues use BLOSUM62, non-standard
 * follow pair_score (X/X=-1, Z/Z=4, other equal=1). */
static int8_t ksw_matrix[26 * 26];
static pthread_once_t ksw_once = PTHREAD_ONCE_INIT;
static const char AA_ORDER[] = "ARNDCQEGHILKMFPSTWYV";

static void init_ksw_matrix(void) {
    for (int i = 0; i < 26; i++) {
        for (int j = 0; j < 26; j++) {
            int vi = -1, vj = -1;
            for (int k = 0; k < 20; k++) {
                if (AA_ORDER[k] == 'A' + i) vi = k;
                if (AA_ORDER[k] == 'A' + j) vj = k;
            }
            if (vi >= 0 && vj >= 0) ksw_matrix[i * 26 + j] = (int8_t)BLOSUM62[vi][vj];
            else if (i == j) ksw_matrix[i * 26 + j] =
                ('A' + i == 'X') ? -1 : ('A' + i == 'Z') ? 4 : 1;
            else ksw_matrix[i * 26 + j] = -1;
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
        uint8_t na = a == 'U' ? 'T' : a, nb = b == 'U' ? 'T' : b;
        return na == nb ? 2 : -3;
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
static int align_simd(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                      SlushAlphabet alpha, SlushAlignMode mode, SlushAlignment *out) {
    if (mode != SLUSH_ALIGN_GLOBAL || alpha != SLUSH_ALPHA_PROTEIN) return 0;
    if (n == 0 || m == 0 || n > INT32_MAX || m > INT32_MAX) return 0;
    pthread_once(&ksw_once, init_ksw_matrix);
    uint8_t *qe = xmalloc(n), *te = xmalloc(m);
    for (size_t i = 0; i < n; i++) qe[i] = (q[i] >= 'A' && q[i] <= 'Z') ? (uint8_t)(q[i] - 'A') : 20;
    for (size_t i = 0; i < m; i++) te[i] = (t[i] >= 'A' && t[i] <= 'Z') ? (uint8_t)(t[i] - 'A') : 20;
    int m_cig = 0, n_cig = 0;
    uint32_t *cig = NULL;
    int score = ksw_gg2_sse(NULL, (int)n, qe, (int)m, te, 26, ksw_matrix,
                            0, 5, -1, &m_cig, &n_cig, &cig);
    if (cig == NULL) { XFREE(qe); XFREE(te); return 0; }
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
    XFREE(qe);
    XFREE(te);
    return aln_len != 0;
}

#define MAX_ALIGN_CELLS 16000000u
#define MAX_BANDED_CELLS 64000000u
#define NEG_INF (-1000000000)

static int bases_match(uint8_t a, uint8_t b, SlushAlphabet alpha) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) {
        uint8_t na = a == 'U' ? 'T' : a, nb = b == 'U' ? 'T' : b;
        return na == nb;
    }
    return a == b;
}

/* Reusable per-thread DP scratch. */
static __thread int32_t *score_buf;
static __thread uint8_t *dir_buf;
static __thread size_t buf_cap;

static void ensure_dp_buffers(size_t cells) {
    if (cells <= buf_cap) return;
    free(score_buf);
    free(dir_buf);
    score_buf = xmalloc(cells * sizeof(int32_t));
    dir_buf = xmalloc(cells);
    buf_cap = cells;
}

void slush_align_thread_cleanup(void) {
    free(score_buf);
    free(dir_buf);
    score_buf = NULL;
    dir_buf = NULL;
    buf_cap = 0;
}

static void finish_traceback(size_t i, size_t j, size_t q_end, size_t s_end,
                             const uint8_t *query, const uint8_t *target,
                             SlushAlphabet alpha, const uint8_t *dir, size_t width,
                             long dmin, int banded, int32_t score_at_end,
                             SlushAlignment *out) {
    size_t matches = 0, aln_len = 0, q_aln = 0, t_aln = 0;
    while (i > 0 || j > 0) {
        long d = (long)i - (long)j;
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
    out->score = score_at_end;
    out->matches = matches;
    out->aln_len = aln_len;
    out->q_aligned = q_aln;
    out->t_aligned = t_aln;
    out->qstart = i + 1;
    out->qend = q_end;
    out->sstart = j + 1;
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
    int32_t best = INT32_MIN;
    size_t bi = 0, bj = 0;
    for (size_t i = 1; i <= n; i++) {
        for (size_t j = 1; j <= m; j++) {
            size_t at = i * w + j;
            int32_t v = score[at - w - 1] + pair_score(query[i - 1], target[j - 1], alpha);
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
    finish_traceback(ei, ej, ei, ej, query, target, alpha, dir, w, 0, 0, end_score, out);
    return out->aln_len != 0;
}

static int align_banded(const uint8_t *query, size_t n, const uint8_t *target, size_t m,
                        SlushAlphabet alpha, SlushAlignMode mode, long dmin, long dmax,
                        SlushAlignment *out) {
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
                v = diag + pair_score(query[i - 1], target[j - 1], alpha);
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
        finish_traceback(ei, ej, ei, ej, query, target, alpha, dir, width, dmin, 1, end_score, out);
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
                           SlushAlphabet alpha, long *out) {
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
        /* Large matrix: try an exact band around the best-voted diagonal first
         * when the band covers a small fraction of the full DP. The banded DP
         * uses the same recurrence and tie-breaking, so a contained optimum is
         * bit-identical to the full DP. */
        if (full_cells > 5000) {
            long d0 = 0;
            if (anchor_diagonal(q, n, t, m, alpha, &d0)) {
                long margin = (long)(n / 5);
                if (margin < 32) margin = 32;
                if (margin > 512) margin = 512;
                long dmin = d0 - margin, dmax = d0 + margin;
                int spans_ends = dmin <= 0 && dmax >= (long)n - (long)m
                                 && dmin <= (long)n - (long)m && dmax >= 0;
                double band_cells = (double)(n + 1) * (double)(dmax - dmin + 1);
                if ((mode == SLUSH_ALIGN_LOCAL || spans_ends)
                    && band_cells * 2 < full_cells
                    && align_banded(q, n, t, m, alpha, mode, dmin, dmax, out))
                    return 1;
            }
        }
        if (align_simd(q, n, t, m, alpha, mode, out)) return 1;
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
        return align_banded(q, n, t, m, alpha, mode, dmin, dmax, out);
    }
    /* Over-budget local: anchor-sliced band. */
    long d0 = 0;
    if (!anchor_diagonal(q, n, t, m, alpha, &d0)) return 0;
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
                      d0_slice - margin, d0_slice + margin, out)) return 0;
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
    for (size_t i = 0; i < qlen; i++) {
        uint8_t b = q[qlen - 1 - i];
        switch (b) {
            case 'A': b = 'T'; break; case 'T': case 'U': b = 'A'; break;
            case 'C': b = 'G'; break; case 'G': b = 'C'; break;
            case 'R': b = 'Y'; break; case 'Y': b = 'R'; break;
            case 'K': b = 'M'; break; case 'M': b = 'K'; break;
            case 'B': b = 'V'; break; case 'V': b = 'B'; break;
            case 'D': b = 'H'; break; case 'H': b = 'D'; break;
            default: break;
        }
        rc[i] = b;
    }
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

int32_t slush_aln_self_score(const uint8_t *seq, size_t len, SlushAlphabet alphabet) {
    int32_t sum = 0;
    for (size_t i = 0; i < len; i++) sum += pair_score(seq[i], seq[i], alphabet);
    return sum;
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
