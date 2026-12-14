#ifndef TEST_GOLDEN_H
#define TEST_GOLDEN_H

#include <stddef.h>
#include <stdint.h>

/* Shared test helpers used by test_sketch and test_index. */

const char *field(const char *text, const char *key);
int hexval(char c);
size_t unhex(const char *s, uint8_t *out, size_t cap);
void load_golden(void);
const char *golden_text(void);

#endif
