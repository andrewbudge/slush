#ifndef SLUSH_UTIL_H
#define SLUSH_UTIL_H

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

/* Checked allocation wrappers. Every allocation in slush goes through one of
 * these so ownership is obvious and a failure never returns NULL to callers. */
void *xmalloc(size_t n);
void *xcalloc(size_t n, size_t size);
void *xrealloc(void *p, size_t n);
char *xstrdup(const char *s);

/* Error reporting. slush_die exits with status 2; no cleanup is attempted. */
void slush_die(const char *fmt, ...) __attribute__((noreturn));
void slush_warn(const char *fmt, ...);

/* SPAdes-style log: [INFO] HH:MM:SS message (source.c:line) */
void slush_log(const char *file, int line, const char *fmt, ...);
#define LOG(...) slush_log(__FILE__, __LINE__, __VA_ARGS__)

/* Periodic status lines during long searches. */
void slush_status_start(void);
void slush_status(uint64_t done, uint64_t hits);
void slush_status_done(uint64_t done, uint64_t hits);

/* Monotonic nanosecond clock for bench/--perf-stats (not a wall clock). */
uint64_t slush_now_ns(void);

#include "config.h"

/* Worker thread count: --threads CLI wins, then SLUSH_THREADS env,
 * else min(cpus, 8). Explicit requests honoured up to a cap of 64. */
int slush_resolve_threads(const SlushConfig *cfg);

#define XFREE(p) do { free((void *)(p)); (p) = NULL; } while (0)

#endif /* SLUSH_UTIL_H */
