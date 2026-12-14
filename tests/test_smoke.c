#include "test.h"
#include "util.h"

#include <string.h>

static void test_malloc_free(void) {
    void *p = xmalloc(1024);
    CHECK(p != NULL);
    memset(p, 0xAB, 1024);
    XFREE(p);
    CHECK(p == NULL);
}

static void test_calloc_zeroes(void) {
    unsigned char *p = xcalloc(64, 1);
    for (size_t i = 0; i < 64; i++) CHECK(p[i] == 0);
    XFREE(p);
}

static void test_strdup_and_clock(void) {
    char *s = xstrdup("slush");
    CHECK(strcmp(s, "slush") == 0);
    CHECK(slush_now_ns() > 0);
    XFREE(s);
}

TEST alloc_free(void) { test_malloc_free(); PASS(); }
TEST calloc_zeroes(void) { test_calloc_zeroes(); PASS(); }
TEST strdup_and_clock(void) { test_strdup_and_clock(); PASS(); }

SUITE(smoke) {
    RUN_TEST(alloc_free);
    RUN_TEST(calloc_zeroes);
    RUN_TEST(strdup_and_clock);
}

GREATEST_MAIN_DEFS();

int main(int argc, char **argv) {
    setvbuf(stdout, NULL, _IONBF, 0);
    GREATEST_MAIN_BEGIN();
    RUN_SUITE(smoke);
    GREATEST_MAIN_END();
}
