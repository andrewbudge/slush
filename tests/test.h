#ifndef SLUSH_TEST_H
#define SLUSH_TEST_H

/* Helper functions are plain `void`; longjmp-based failures let CHECK work
 * from inside them without changing every helper's return type. */
#define GREATEST_USE_LONGJMP 1
#include "greatest.h"

#define CHECK(cond) ASSERT_OR_LONGJMP(cond)
#undef FAILm
#define FAILm(...) FAIL_WITH_LONGJMPm(__VA_ARGS__)

#endif /* SLUSH_TEST_H */
