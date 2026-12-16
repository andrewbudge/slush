#include "test_golden.h"
#include "test.h"
#include "util.h"

#include <stdio.h>
#include <string.h>

static char golden[1 << 20];

const char *golden_text(void) { return golden; }

const char *field(const char *text, const char *key) {
    char prefix[128];
    snprintf(prefix, sizeof(prefix), "\n%s ", key);
    const char *p = strstr(text, prefix);
    if (p != NULL) return p + strlen(prefix);
    size_t n = strlen(key);
    if (strncmp(text, key, n) == 0 && text[n] == ' ') return text + n + 1;
    return NULL;
}

int hexval(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

size_t unhex(const char *s, uint8_t *out, size_t cap) {
    size_t n = 0;
    while (s != NULL && s[0] != '\0' && s[1] != '\0' && n < cap) {
        int hi = hexval(s[0]), lo = hexval(s[1]);
        if (hi < 0 || lo < 0) break;
        out[n++] = (uint8_t)((hi << 4) | lo);
        s += 2;
    }
    return n;
}

uint64_t parse_hex_u64(const char *s) {
    uint64_t v = 0;
    int d;
    while ((d = hexval(*s)) >= 0) {
        v = (v << 4) | (uint64_t)d;
        s++;
    }
    return v;
}

uint32_t parse_hex_u32(const char *s) {
    uint32_t v = 0;
    for (int i = 0; i < 8; i++) {
        int d = hexval(s[i]);
        if (d < 0) break;
        v = (v << 4) | (uint32_t)d;
    }
    return v;
}

void load_golden(void) {
    FILE *f = fopen("tests/golden.txt", "rb");
    if (f == NULL) slush_die("cannot open tests/golden.txt (run from repo root)");
    size_t n = fread(golden, 1, sizeof(golden) - 1, f);
    golden[n] = '\0';
    fclose(f);
    if (n < 100) slush_die("golden vectors file is too short");
}
