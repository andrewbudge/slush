/* v17 loader validation and read-only postings checks. */
#include "test.h"
#include "test_golden.h"

#include "index.h"
#include "sketch.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static void test_small_index(void) {
    SlushIndex idx;
    char err[256];
    if (slush_index_load(&idx, "tests/fixtures/small.slsh", err, sizeof(err)) != 0)
        slush_die("small fixture failed to load: %s", err);
    CHECK(idx.n_hits == 3);
    CHECK(idx.params.sketch.k == 4 && idx.params.sketch.bins == 256);
    CHECK(idx.params.bucket_bits == 12);
    CHECK(idx.stride == 260);

    uint8_t want[256];
    size_t n = unhex(field(golden_text(), "protein.sketch"), want, sizeof(want));
    CHECK(n == 256);
    const uint8_t *sk = slush_index_sketch(&idx, 0);
    CHECK(sk != NULL && memcmp(sk, want, 256) == 0);
    uint32_t len = 0;
    CHECK(slush_index_ref_len(&idx, 0, &len) == 0 && len == 130);
    CHECK(slush_index_sketch(&idx, 3) == NULL);

    uint32_t keys[64];
    const char *hex = field(golden_text(), "protein.band_keys");
    for (size_t j = 0; j < 64; j++, hex += 8) {
        keys[j] = 0;
        for (size_t h = 0; h < 8; h++) keys[j] = (keys[j] << 4) | (uint32_t)hexval(hex[h]);
    }
    size_t lo, hi;
    for (size_t j = 0; j < 64; j++) {
        slush_prange(&idx.bands, keys[j], &lo, &hi);
        int have0 = 0, have1 = 0;
        for (size_t i = lo; i < hi; i++) {
            if (slush_pkey_at(&idx.bands, i) != keys[j]) continue;
            uint32_t rid = slush_ref_at(&idx.bands, i);
            if (rid == 0) have0 = 1;
            if (rid == 1) have1 = 1;
        }
        CHECK(have0 && have1);
    }

    uint64_t exact = 0;
    for (const char *p = field(golden_text(), "protein.exact_key"); *p; p++) {
        int d = hexval(*p);
        if (d < 0) break;
        exact = (exact << 4) | (uint64_t)d;
    }
    slush_prange(&idx.exact, exact, &lo, &hi);
    int have0 = 0, have1 = 0;
    for (size_t i = lo; i < hi; i++) {
        if (slush_ekey_at(&idx.exact, i) != exact) continue;
        uint32_t rid = slush_ref_at(&idx.exact, i);
        if (rid == 0) have0 = 1;
        if (rid == 1) have1 = 1;
    }
    CHECK(have0 && have1);
    slush_index_close(&idx);
}

static void test_nt_index(void) {
    SlushIndex idx;
    char err[256];
    if (slush_index_load(&idx, "tests/fixtures/nt.slsh", err, sizeof(err)) != 0)
        slush_die("nt fixture failed to load: %s", err);
    CHECK(idx.n_hits == 2);
    CHECK(idx.params.sketch.k == 8 && idx.params.sketch.bins == 256);
    CHECK(idx.params.sketch.alphabet == SLUSH_ALPHA_NUCLEOTIDE);
    CHECK(idx.params.sketch.canonical == 1);
    CHECK(idx.params.bucket_bits == 12 && idx.stride == 260);
    slush_index_close(&idx);
}

static void copy_file(const char *src, const char *dst) {
    FILE *in = fopen(src, "rb"), *out = fopen(dst, "wb");
    if (in == NULL || out == NULL) slush_die("cannot copy fixture");
    unsigned char buf[65536];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), in)) > 0) fwrite(buf, 1, n, out);
    fclose(in);
    fclose(out);
}

static void patch_u32(const char *path, size_t off, uint32_t v) {
    FILE *f = fopen(path, "r+b");
    if (f == NULL) slush_die("cannot patch %s", path);
    fseek(f, (long)off, SEEK_SET);
    unsigned char b[4] = {(unsigned char)v, (unsigned char)(v >> 8),
                          (unsigned char)(v >> 16), (unsigned char)(v >> 24)};
    fwrite(b, 1, 4, f);
    fclose(f);
}

static void patch_byte(const char *path, size_t off, unsigned char v) {
    FILE *f = fopen(path, "r+b");
    if (f == NULL) slush_die("cannot patch %s", path);
    fseek(f, (long)off, SEEK_SET);
    fwrite(&v, 1, 1, f);
    fclose(f);
}

static void expect_reject(const char *path, const char *label) {
    SlushIndex idx;
    char err[256];
    if (slush_index_load(&idx, path, err, sizeof(err)) == 0) {
        (void)label;
        FAILm("corrupt index was accepted");
        slush_index_close(&idx);
    } else {
        CHECK(err[0] != '\0');
    }
}

static void test_corruption(void) {
    char dir[] = "/tmp/opencode/slush-index-tests.XXXXXX";
    if (mkdtemp(dir) == NULL) slush_die("mkdtemp failed");
    char path[512];

    snprintf(path, sizeof(path), "%s/bad-magic.slsh", dir);
    copy_file("tests/fixtures/small.slsh", path);
    patch_byte(path, 0, 'X');
    expect_reject(path, "bad magic");

    snprintf(path, sizeof(path), "%s/bad-version.slsh", dir);
    copy_file("tests/fixtures/small.slsh", path);
    patch_u32(path, 4, 14);
    expect_reject(path, "bad version");

    snprintf(path, sizeof(path), "%s/truncated.slsh", dir);
    FILE *f = fopen(path, "wb");
    unsigned char header[55];
    FILE *src = fopen("tests/fixtures/small.slsh", "rb");
    if (fread(header, 1, sizeof(header), src) != sizeof(header)) slush_die("short fixture");
    fwrite(header, 1, sizeof(header), f);
    fclose(src);
    fclose(f);
    expect_reject(path, "truncated header");

    SlushIndex good;
    char err[256];
    if (slush_index_load(&good, "tests/fixtures/small.slsh", err, sizeof(err)) != 0)
        slush_die("cannot load fixture: %s", err);
    size_t bucket_off = good.band_buckets_off, off_off = good.off_off;
    slush_index_close(&good);

    snprintf(path, sizeof(path), "%s/bad-buckets.slsh", dir);
    copy_file("tests/fixtures/small.slsh", path);
    patch_u32(path, bucket_off + 3999 * 4, 5);
    patch_u32(path, bucket_off + 4000 * 4, 0);
    expect_reject(path, "non-monotonic buckets");

    snprintf(path, sizeof(path), "%s/bad-offsets.slsh", dir);
    copy_file("tests/fixtures/small.slsh", path);
    patch_u32(path, off_off + 4, 0xFFFFFFFFu);
    expect_reject(path, "bad cold offsets");

    snprintf(path, sizeof(path), "%s/bad-alpha.slsh", dir);
    copy_file("tests/fixtures/small.slsh", path);
    patch_byte(path, 48, 2);
    expect_reject(path, "bad alphabet");

    static const char *const names[] = {"bad-magic.slsh", "bad-version.slsh", "truncated.slsh",
                                        "bad-buckets.slsh", "bad-offsets.slsh", "bad-alpha.slsh"};
    for (size_t i = 0; i < sizeof(names) / sizeof(names[0]); i++) {
        snprintf(path, sizeof(path), "%s/%s", dir, names[i]);
        unlink(path);
    }
    rmdir(dir);
}

TEST index_small(void) { test_small_index(); PASS(); }
TEST index_nucleotide(void) { test_nt_index(); PASS(); }
TEST index_corruption(void) { test_corruption(); PASS(); }

SUITE(index_suite) {
    RUN_TEST(index_small);
    RUN_TEST(index_nucleotide);
    RUN_TEST(index_corruption);
}

GREATEST_MAIN_DEFS();

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    load_golden();
    GREATEST_MAIN_BEGIN();
    RUN_SUITE(index_suite);
    GREATEST_MAIN_END();
}
