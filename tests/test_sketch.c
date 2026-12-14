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

TEST sketch_normalize(void) { test_normalize(); PASS(); }
TEST sketch_protein_vectors(void) { test_protein_vectors(); PASS(); }
TEST sketch_nucleotide_vectors(void) { test_nucleotide_vectors(); PASS(); }
TEST sketch_score_rounding(void) { test_score(); PASS(); }
TEST align_repetitive(void) { test_align_repetitive(); PASS(); }

SUITE(sketch) {
    RUN_TEST(sketch_normalize);
    RUN_TEST(sketch_protein_vectors);
    RUN_TEST(sketch_nucleotide_vectors);
    RUN_TEST(sketch_score_rounding);
    RUN_TEST(align_repetitive);
}

GREATEST_MAIN_DEFS();

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    load_golden();
    GREATEST_MAIN_BEGIN();
    RUN_SUITE(sketch);
    GREATEST_MAIN_END();
}
