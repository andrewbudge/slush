/* Byte-exact verification against frozen golden vectors. */
#include "test.h"
#include "test_golden.h"

#include "align.h"
#include "sketch.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t parse_u64(const char *s) {
    uint64_t v = 0;
    while (*s) {
        int hi = -1;
        if (*s >= '0' && *s <= '9') hi = *s - '0';
        else if (*s >= 'a' && *s <= 'f') hi = *s - 'a' + 10;
        else if (*s >= 'A' && *s <= 'F') hi = *s - 'A' + 10;
        if (hi < 0) break;
        v = (v << 4) | (uint64_t)hi;
        s++;
    }
    return v;
}

static void check_hex_bytes(const char *want, const uint8_t *got, size_t n, const char *label) {
    uint8_t expected[4096];
    size_t m = unhex(want, expected, sizeof(expected));
    if (m != n) { (void)label; FAILm("byte length mismatch"); return; }
    CHECK(memcmp(expected, got, n) == 0);
}

static void check_u32_list(const char *want, const uint32_t *got, size_t n, const char *label) {
    size_t i = 0;
    while (*want && i < n) {
        uint32_t v = 0;
        for (int j = 0; j < 8 && *want; j++, want++) {
            int d = -1;
            if (*want >= '0' && *want <= '9') d = *want - '0';
            else if (*want >= 'a' && *want <= 'f') d = *want - 'a' + 10;
            else if (*want >= 'A' && *want <= 'F') d = *want - 'A' + 10;
            if (d < 0) break;
            v = (v << 4) | (uint32_t)d;
        }
        if (got[i++] != v) { (void)label; FAILm("band-key mismatch"); }
        while (*want == ' ') want++;
    }
    CHECK(i == n);
}

static void test_normalize(void) {
    SlushSketchParams p;
    slush_sp_protein_default(&p);
    size_t len = 0, err = 0;
    uint8_t *out = slush_normalize((const uint8_t *)"acde-fg*", 8, &p, &len, &err);
    CHECK(out != NULL);
    CHECK(len == 7);
    CHECK(out != NULL && memcmp(out, "ACDEFG*", 7) == 0);
    XFREE(out);

    CHECK(slush_sp_new(&p, 12, 256, SLUSH_ALPHA_NUCLEOTIDE, 1) == 0);
    out = slush_normalize((const uint8_t *)"acgu-Nry", 8, &p, &len, &err);
    CHECK(out != NULL);
    CHECK(len == 7);
    CHECK(out != NULL && memcmp(out, "ACGTNRY", 7) == 0);
    XFREE(out);

    out = slush_normalize((const uint8_t *)"ACGTZ", 5, &p, &len, &err);
    CHECK(out == NULL);
    CHECK(err == 4);
}

static void test_protein_vectors(void) {
    SlushSketchParams p;
    slush_sp_protein_default(&p);
    CHECK(p.k == 6 && p.bins == 128);

    uint8_t norm[4096], sk[4096];
    uint64_t occ[64];
    size_t nlen = unhex(field(golden_text(), "protein.norm"), norm, sizeof(norm));
    CHECK(nlen == 130);
    slush_sketch(norm, nlen, &p, sk, occ);
    check_hex_bytes(field(golden_text(), "protein.sketch"), sk, slush_sketch_bytes(&p), "protein.sketch");
    CHECK(slush_exact_key(norm, nlen, &p) == parse_u64(field(golden_text(), "protein.exact_key")));

    uint32_t keys[256];
    size_t nb = slush_band_keys(sk, &p, keys);
    CHECK(nb == 16);
    check_u32_list(field(golden_text(), "protein.band_keys"), keys, nb, "protein.band_keys");
    nb = slush_frag_keys(sk, &p, keys);
    CHECK(nb == 25);
    check_u32_list(field(golden_text(), "protein.frag_keys"), keys, nb, "protein.frag_keys");

    uint8_t var[4096], vsk[4096];
    size_t vlen = unhex(field(golden_text(), "protein.variant.norm"), var, sizeof(var));
    CHECK(vlen == nlen);
    slush_sketch(var, vlen, &p, vsk, NULL);
    check_hex_bytes(field(golden_text(), "protein.variant.sketch"), vsk,
                    slush_sketch_bytes(&p), "protein.variant.sketch");
    uint32_t d = (uint32_t)p.bins - slush_matching_bins(sk, vsk, slush_sketch_bytes(&p));
    CHECK(d == (uint32_t)strtoul(field(golden_text(), "protein.variant.bin_distance"), NULL, 10));
}

static void test_nucleotide_vectors(void) {
    SlushSketchParams p;
    CHECK(slush_sp_new(&p, 12, 256, SLUSH_ALPHA_NUCLEOTIDE, 1) == 0);
    uint8_t norm[4096], sk[4096], rc[4096], rsk[4096];
    size_t nlen = unhex(field(golden_text(), "nucleotide.norm"), norm, sizeof(norm));
    CHECK(nlen == 47);
    slush_sketch(norm, nlen, &p, sk, NULL);
    check_hex_bytes(field(golden_text(), "nucleotide.sketch"), sk,
                    slush_sketch_bytes(&p), "nucleotide.sketch");
    slush_revcomp(norm, nlen, rc);
    check_hex_bytes(field(golden_text(), "nucleotide.revcomp"), rc, nlen, "nucleotide.revcomp");
    slush_sketch(rc, nlen, &p, rsk, NULL);
    check_hex_bytes(field(golden_text(), "nucleotide.revcomp.sketch"), rsk,
                    slush_sketch_bytes(&p), "nucleotide.revcomp.sketch");
    CHECK(slush_matching_bins(sk, rsk, slush_sketch_bytes(&p))
          == (uint32_t)strtoul(field(golden_text(), "nucleotide.matching_bins"), NULL, 10));
}

static void test_score(void) {
    CHECK(slush_sketch_score(0, 128) == 100);
    CHECK(slush_sketch_score(50, 128) == 61);
    CHECK(slush_sketch_score(128, 128) == 0);
    CHECK(slush_sketch_score(999, 128) == 0);
}

/* Regression: repetitive protein 5-mers give one query window up to 32
 * target matches with distinct diagonals, overflowing the anchor vote
 * table when it was sized by query-window count (heap overflow in
 * anchor_diagonal, found by ASan at 20k-ref scale). */
static void test_align_repetitive(void) {
    uint8_t q[127], t[200];
    memset(q, 'A', sizeof(q));
    memset(t, 'A', sizeof(t));
    SlushAlignment a;
    CHECK(slush_align(q, sizeof(q), t, sizeof(t), SLUSH_ALPHA_PROTEIN,
                      SLUSH_ALIGN_LOCAL, &a) == 1);
    CHECK(a.matches == sizeof(q));
    CHECK(slush_aln_pident(&a) == 100.0);
}

/* ---- alignment equivalence fuzz (gate for SIMD/encoded-band paths) ----
 * Independent scalar reference DP (score only). slush_align must return
 * the optimal score on every case; CIGAR/tie-breaking may differ. */
static const int REF_BLOSUM[20][20] = {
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
static const char REF_AA_ORDER[] = "ARNDCQEGHILKMFPSTWYV";

static int ref_pair(uint8_t a, uint8_t b, int prot) {
    if (!prot) {
        if (a == 'U') a = 'T';
        if (b == 'U') b = 'T';
        return a == b ? 2 : -3;
    }
    const char *ia = strchr(REF_AA_ORDER, a), *ib = strchr(REF_AA_ORDER, b);
    if (ia && ib) return REF_BLOSUM[ia - REF_AA_ORDER][ib - REF_AA_ORDER];
    if (a == b) return a == 'X' ? -1 : a == 'Z' ? 4 : 1;
    return -1;
}

static int ref_dp_score(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                        int prot, int local) {
    int32_t prev[512], cur[512];
    for (size_t j = 0; j <= m; j++) prev[j] = local ? 0 : -(int32_t)(5 * j);
    int best = 0;
    for (size_t i = 1; i <= n; i++) {
        cur[0] = local ? 0 : -(int32_t)(5 * i);
        for (size_t j = 1; j <= m; j++) {
            int v = prev[j - 1] + ref_pair(q[i - 1], t[j - 1], prot);
            int up = prev[j] - 5, left = cur[j - 1] - 5;
            if (up > v) v = up;
            if (left > v) v = left;
            if (local && v < 0) v = 0;
            cur[j] = v;
            if (v > best) best = v;
        }
        memcpy(prev, cur, (m + 1) * sizeof(int32_t));
    }
    return local ? best : prev[m];
}

/* Reference traceback replicating align_full's preference order
 * (diag, then up, then left on strict improvement). Used only to
 * *measure* how often fast paths (ksw2/banded) pick a different
 * tied-optimal alignment: fields are compared and counted, not
 * asserted — score equality above is the hard gate. */
typedef struct {
    int score;
    size_t matches, aln_len, q_aln, t_aln, qstart, qend, sstart, send;
} RefAln;

static RefAln ref_traceback(const uint8_t *q, size_t n, const uint8_t *t, size_t m,
                            int prot, int local) {
    static int32_t sc[301 * 302];
    static uint8_t dir[301 * 302];
    size_t w = m + 1;
    memset(sc, 0, (n + 1) * w * sizeof(int32_t));
    memset(dir, 3, (n + 1) * w);
    if (!local) {
        for (size_t i = 1; i <= n; i++) { sc[i * w] = -(int32_t)(5 * i); dir[i * w] = 1; }
        for (size_t j = 1; j <= m; j++) { sc[j] = -(int32_t)(5 * j); dir[j] = 2; }
    }
    int32_t best = INT32_MIN;
    size_t bi = 0, bj = 0;
    for (size_t i = 1; i <= n; i++) {
        for (size_t j = 1; j <= m; j++) {
            size_t at = i * w + j;
            int32_t v = sc[at - w - 1] + ref_pair(q[i - 1], t[j - 1], prot);
            uint8_t d = 0;
            int32_t up = sc[at - w] - 5, left = sc[at - 1] - 5;
            if (up > v) { v = up; d = 1; }
            if (left > v) { v = left; d = 2; }
            if (local && v < 0) { v = 0; d = 3; }
            sc[at] = v;
            dir[at] = d;
            if (v > best) { best = v; bi = i; bj = j; }
        }
    }
    size_t i = local ? bi : n, j = local ? bj : m;
    RefAln r = {0};
    r.score = sc[i * w + j];
    r.qend = i;
    r.send = j;
    while (i > 0 || j > 0) {
        uint8_t dv = dir[i * w + j];
        if (dv == 0) {
            uint8_t a = q[i - 1], b = t[j - 1];
            if (!prot) { if (a == 'U') a = 'T'; if (b == 'U') b = 'T'; }
            if (a == b) r.matches++;
            i--; j--; r.aln_len++; r.q_aln++; r.t_aln++;
        } else if (dv == 1) { i--; r.aln_len++; r.q_aln++; }
        else if (dv == 2) { j--; r.aln_len++; r.t_aln++; }
        else break;
    }
    r.qstart = i + 1;
    r.sstart = j + 1;
    return r;
}

static uint64_t fuzz_state = 0x243F6A8885A308D3ULL;
static uint32_t fuzz_next(void) {
    fuzz_state = fuzz_state * 6364136223846793005ULL + 1442695040888963407ULL;
    return (uint32_t)(fuzz_state >> 33);
}

static void test_align_equivalence(void) {
    static const char *const prot_alpha[] = {"ARNDCQEGHILKMFPSTWYV", "AR", "A",
                                             "ARNDCQEGHILKMFPSTWYV", "ARNDXZBU*AC", "AR"};
    /* note: style 4 alphabet deliberately includes non-standard residues
     * (X Z B U *) — but no space: normalized sequences never contain it */
    static const char *const nt_alpha[] = {"ACGT", "AC", "A", "ACGT", "ACGTNRYSW", "AC"};
    uint8_t q[300], t[300], rc[300];
    int tie_diff[4] = {0}, tie_total[4] = {0};
    fuzz_state = 0x243F6A8885A308D3ULL;
    for (int iter = 0; iter < 3000; iter++) {
        int prot = iter % 2, style = (iter / 2) % 6, local = (iter / 12) % 2;
        const char *alpha = prot ? prot_alpha[style] : nt_alpha[style];
        size_t alen = strlen(alpha);
        size_t n = 1 + fuzz_next() % 280, m = 1 + fuzz_next() % 280;
        for (size_t i = 0; i < n; i++)
            q[i] = (uint8_t)(style == 2 && fuzz_next() % 10 ? alpha[0]
                                   : style == 5 ? alpha[i % alen]
                                                : alpha[fuzz_next() % alen]);
        if (style == 3) { /* related target: mutated copy of query */
            for (size_t j = 0; j < m; j++) {
                uint8_t c = q[j % n];
                if (fuzz_next() % 10 == 0) c = (uint8_t)alpha[fuzz_next() % alen];
                t[j] = c;
            }
        } else {
            for (size_t j = 0; j < m; j++)
                t[j] = (uint8_t)(style == 2 && fuzz_next() % 10 ? alpha[0]
                                       : style == 5 ? alpha[j % alen]
                                                    : alpha[fuzz_next() % alen]);
        }
        int ref = ref_dp_score(q, n, t, m, prot, local);
        if (!prot) {
            for (size_t i = 0; i < n; i++) {
                uint8_t b = q[n - 1 - i];
                rc[i] = b == 'A' ? 'T' : b == 'T' || b == 'U' ? 'A'
                        : b == 'C' ? 'G' : b == 'G' ? 'C'
                        : b == 'R' ? 'Y' : b == 'Y' ? 'R'
                        : b == 'K' ? 'M' : b == 'M' ? 'K'
                        : b == 'B' ? 'V' : b == 'V' ? 'B'
                        : b == 'D' ? 'H' : b == 'H' ? 'D' : b;
            }
            int rref = ref_dp_score(rc, n, t, m, 0, local);
            if (rref > ref) ref = rref;
        }
        SlushAlignment a;
        int rcv = slush_align(q, n, t, m, prot ? SLUSH_ALPHA_PROTEIN : SLUSH_ALPHA_NUCLEOTIDE,
                              local ? SLUSH_ALIGN_LOCAL : SLUSH_ALIGN_GLOBAL, &a);
        if (rcv != 1) {
            if (local && ref <= 0) continue;
            printf("iter %d prot=%d style=%d local=%d n=%zu m=%zu: slush_align=0 ref=%d\n",
                   iter, prot, style, local, n, m, ref);
            FAILm("slush_align returned 0");
        }
        if (a.score != ref) {
            printf("iter %d prot=%d style=%d local=%d n=%zu m=%zu: score %d != ref %d\n",
                   iter, prot, style, local, n, m, a.score, ref);
            printf("  q=%.*s\n  t=%.*s\n", (int)n, q, (int)m, t);
            FAILm("alignment score mismatch vs reference DP");
        }
        /* Tie-breaking measurement: equal score, possibly different
         * traceback fields vs scalar preference order. Counted and
         * reported, not asserted (decision pending — see bench/PLAN.md). */
        RefAln rr;
        if (prot) {
            rr = ref_traceback(q, n, t, m, 1, local);
        } else {
            RefAln fwd = ref_traceback(q, n, t, m, 0, local);
            RefAln rev = ref_traceback(rc, n, t, m, 0, local);
            if (rev.score > fwd.score) {
                size_t qs = rev.qstart, qe = rev.qend;
                rev.qstart = n - qe + 1;
                rev.qend = n - qs + 1;
                rr = rev;
            } else rr = fwd;
        }
        int cat = prot * 2 + local;
        tie_total[cat]++;
        if (a.matches != rr.matches || a.aln_len != rr.aln_len
            || a.q_aligned != rr.q_aln || a.t_aligned != rr.t_aln
            || a.qstart != rr.qstart || a.qend != rr.qend
            || a.sstart != rr.sstart || a.send != rr.send)
            tie_diff[cat]++;
    }
    printf("tie-fields differ from scalar preference: nt-global %d/%d, nt-local %d/%d, "
           "prot-global %d/%d, prot-local %d/%d\n",
           tie_diff[0], tie_total[0], tie_diff[1], tie_total[1],
           tie_diff[2], tie_total[2], tie_diff[3], tie_total[3]);
}

/* slush_align_gg2 (ksw2 global) must match the reference global DP
 * score exactly on protein and ACGT-nucleotide inputs. */
static void test_align_gg2_equivalence(void) {
    static const char *const prot_alpha = "ARNDCQEGHILKMFPSTWYVXZBU*";
    static const char *const nt_alpha = "ACGT";
    uint8_t q[300], t[300];
    fuzz_state = 0xA0761D6478BD642FULL;
    for (int iter = 0; iter < 800; iter++) {
        int prot = iter % 2;
        const char *alpha = prot ? prot_alpha : nt_alpha;
        size_t alen = strlen(alpha);
        size_t n = 1 + fuzz_next() % 280, m = 1 + fuzz_next() % 280;
        for (size_t i = 0; i < n; i++) q[i] = (uint8_t)alpha[fuzz_next() % alen];
        if (iter % 3 == 0) { /* related target */
            for (size_t j = 0; j < m; j++) {
                uint8_t c = q[j % n];
                if (fuzz_next() % 10 == 0) c = (uint8_t)alpha[fuzz_next() % alen];
                t[j] = c;
            }
        } else {
            for (size_t j = 0; j < m; j++) t[j] = (uint8_t)alpha[fuzz_next() % alen];
        }
        int ref = ref_dp_score(q, n, t, m, prot, 0);
        SlushAlignment a;
        int rcv = slush_align_gg2(q, n, t, m,
                                  prot ? SLUSH_ALPHA_PROTEIN : SLUSH_ALPHA_NUCLEOTIDE, &a);
        if (rcv != 1 || a.score != ref) {
            printf("gg2 iter %d prot=%d n=%zu m=%zu: rc=%d score=%d ref=%d\n",
                   iter, prot, n, m, rcv, a.score, ref);
            printf("  q=%.*s\n  t=%.*s\n", (int)n, q, (int)m, t);
            FAILm("gg2 score mismatch vs reference DP");
        }
    }
}

TEST sketch_normalize(void) { test_normalize(); PASS(); }
TEST sketch_protein_vectors(void) { test_protein_vectors(); PASS(); }
TEST sketch_nucleotide_vectors(void) { test_nucleotide_vectors(); PASS(); }
TEST sketch_score_rounding(void) { test_score(); PASS(); }
TEST align_repetitive(void) { test_align_repetitive(); PASS(); }
TEST align_equivalence(void) { test_align_equivalence(); PASS(); }
TEST align_gg2_equivalence(void) { test_align_gg2_equivalence(); PASS(); }

SUITE(sketch) {
    RUN_TEST(sketch_normalize);
    RUN_TEST(sketch_protein_vectors);
    RUN_TEST(sketch_nucleotide_vectors);
    RUN_TEST(sketch_score_rounding);
    RUN_TEST(align_repetitive);
    RUN_TEST(align_equivalence);
    RUN_TEST(align_gg2_equivalence);
}

GREATEST_MAIN_DEFS();

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    load_golden();
    GREATEST_MAIN_BEGIN();
    RUN_SUITE(sketch);
    GREATEST_MAIN_END();
}
