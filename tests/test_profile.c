/* Profile resolution, input autodetection, and per-profile defaults. */
#include "test.h"

#include "profile.h"
#include "util.h"

#include <stdio.h>
#include <string.h>
#include <unistd.h>

static void write_text(const char *path, const char *text) {
    FILE *f = fopen(path, "wb");
    if (f == NULL) slush_die("cannot create %s", path);
    fputs(text, f);
    fclose(f);
}

static void test_explicit_profile(void) {
    CHECK(slush_resolve_profile("nucleotide", "/no/such/input") == SLUSH_ALPHA_NUCLEOTIDE);
    CHECK(slush_resolve_profile("protein", "/no/such/input") == SLUSH_ALPHA_PROTEIN);
}

static void test_autodetect(void) {
    char dir[] = "/tmp/opencode/slush-profile-tests.XXXXXX";
    if (mkdtemp(dir) == NULL) slush_die("mkdtemp failed");
    char path[512];

    /* IUPAC ambiguity below the 10% cutoff still reads as nucleotide. */
    snprintf(path, sizeof(path), "%s/nt.faa", dir);
    write_text(path,
               ">nt1\n"
               "acgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgt\n"
               "ACGTACGTACGTACGTACGTNRYACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG\n");
    CHECK(slush_resolve_profile(NULL, path) == SLUSH_ALPHA_NUCLEOTIDE);

    snprintf(path, sizeof(path), "%s/protein.faa", dir);
    write_text(path,
               ">p1\n"
               "MKTLLVFGADHIKLMNPQRSTVWY\n"
               "MKTLLVFGADHIKLMNPQRSTVWY\n"
               "MKTLLVFGADHIKLMNPQRSTVWY\n"
               "MKTLLVFGADHIKLMNPQRSTVWY\n");
    CHECK(slush_resolve_profile(NULL, path) == SLUSH_ALPHA_PROTEIN);

    /* Too little sequence to classify falls back to the protein profile. */
    snprintf(path, sizeof(path), "%s/short.faa", dir);
    write_text(path, ">s1\nACGTACGT\n");
    CHECK(slush_resolve_profile(NULL, path) == SLUSH_ALPHA_PROTEIN);

    /* Missing input also falls back, leaving the open error to the caller. */
    snprintf(path, sizeof(path), "%s/missing.faa", dir);
    CHECK(slush_resolve_profile(NULL, path) == SLUSH_ALPHA_PROTEIN);

    static const char *const names[] = {"nt.faa", "protein.faa", "short.faa"};
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++) {
        snprintf(path, sizeof(path), "%s/%s", dir, names[i]);
        unlink(path);
    }
    rmdir(dir);
}

static void test_profile_defaults(void) {
    int k, bins, canonical;
    slush_profile_sketch_defaults(SLUSH_ALPHA_NUCLEOTIDE, &k, &bins, &canonical);
    CHECK(k == 8 && bins == 1024 && canonical == 1);
    slush_profile_sketch_defaults(SLUSH_ALPHA_PROTEIN, &k, &bins, &canonical);
    CHECK(k == 4 && bins == 256 && canonical == 0);

    int w;
    slush_profile_db_defaults(SLUSH_ALPHA_NUCLEOTIDE, &k, &w, &canonical);
    CHECK(k == 15 && w == 40 && canonical == 1);
    slush_profile_db_defaults(SLUSH_ALPHA_PROTEIN, &k, &w, &canonical);
    CHECK(k == 6 && w == 16 && canonical == 0);
}

TEST profile_explicit(void) { test_explicit_profile(); PASS(); }
TEST profile_autodetect(void) { test_autodetect(); PASS(); }
TEST profile_defaults(void) { test_profile_defaults(); PASS(); }

SUITE(profile_suite) {
    RUN_TEST(profile_explicit);
    RUN_TEST(profile_autodetect);
    RUN_TEST(profile_defaults);
}

GREATEST_MAIN_DEFS();

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    GREATEST_MAIN_BEGIN();
    RUN_SUITE(profile_suite);
    GREATEST_MAIN_END();
}
