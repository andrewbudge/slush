#ifndef SLUSH_UTIL_H
#define SLUSH_UTIL_H

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <pthread.h>

#include "config.h"

/* Checked allocation wrappers. Every allocation in slush goes through one of
 * these so ownership is obvious and a failure never returns NULL to callers. */
void *xmalloc(size_t n);
void *xcalloc(size_t n, size_t size);
void *xrealloc(void *p, size_t n);
char *xstrdup(const char *s);

/* Grow-only retained-buffer helper: reallocates *p to hold at least
 * `need` elements of `elem` bytes when *cap is smaller, and returns
 * the (possibly new) buffer. Shared by the per-thread scratch buffers
 * in sketch.c/align.c/db.c. */
void *slush_ensure_cap(void **p, size_t *cap, size_t need, size_t elem);

/* Error reporting. slush_die exits with status 2; no cleanup is attempted. */
void slush_die(const char *fmt, ...) __attribute__((noreturn));
void slush_warn(const char *fmt, ...);

/* SPAdes-style log: [INFO] HH:MM:SS message (source.c:line), with
 * HH:MM:SS the wall-clock time at emission (not program start). */
void slush_log(const char *file, int line, const char *fmt, ...);
#define LOG(...) slush_log(__FILE__, __LINE__, __VA_ARGS__)

/* Periodic status lines during long-running commands. The labels name
 * the two counters and the rate unit, e.g. ("queries", "hits", "q")
 * for search and ("records", "indexed", "rec") for index/createdb. */
void slush_status_start(const char *done_label, const char *hits_label, const char *rate_label);
void slush_status(uint64_t done, uint64_t hits);
void slush_status_done(uint64_t done, uint64_t hits);

/* Monotonic nanosecond clock for bench/--perf-stats (not a wall clock). */
uint64_t slush_now_ns(void);

/* Worker thread count: --threads CLI wins, then SLUSH_THREADS env,
 * else min(cpus, 8). Explicit requests honoured up to a cap of 64. */
int slush_resolve_threads(const SlushConfig *cfg);

/* Query batch size for the parallel search drivers: SLUSH_BATCH env,
 * else 4096, clamped to 1e6. */
size_t slush_batch_size(void);

/* Checked pthread_create: dies on failure instead of silently running
 * a short-handed batch. */
void slush_spawn(pthread_t *t, void *(*fn)(void *), void *arg);

/* NUMA-aware worker placement: pin worker `worker` of `nworkers` to a
 * CPU of its node (best-effort; failures are ignored). */
void slush_bind_worker(int worker, int nworkers);

/* Little-endian accessors for the on-disk formats (single definition;
 * the mmap'd postings readers in index.h build on these). */
static inline uint32_t slush_rd32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}
static inline uint64_t slush_rd64(const uint8_t *p) {
    return (uint64_t)slush_rd32(p) | ((uint64_t)slush_rd32(p + 4) << 32);
}
static inline void slush_wr32(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8);
    p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
}
static inline void slush_wr64(uint8_t *p, uint64_t v) {
    slush_wr32(p, (uint32_t)v);
    slush_wr32(p + 4, (uint32_t)(v >> 32));
}

/* Low-nbits mask, and extraction of an nbits-wide LSB-first field at
 * bit offset `off` from a 128-bit little-endian window (lo, hi). */
static inline uint64_t slush_mask64(unsigned nbits) {
    return nbits >= 64 ? UINT64_MAX : ((1ULL << nbits) - 1);
}
static inline uint64_t slush_bit_field(uint64_t lo, uint64_t hi, unsigned off,
                                       unsigned nbits) {
    if (nbits == 0) return 0;
    uint64_t mask = slush_mask64(nbits);
    if (off >= 64) return (hi >> (off - 64)) & mask;
    if (off + nbits <= 64) return (lo >> off) & mask;
    return ((lo >> off) | (hi << (64 - off))) & mask;
}

/* Bits needed to hold ids 0..n-1 (0 when n <= 1). */
static inline unsigned slush_rid_bits_for(uint64_t n) {
    return n > 1
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)(n - 1)))
        : 0;
}

/* splitmix64 finalizer; the frozen sketch/db hash constant. */
static inline uint64_t slush_mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

/* LEB128 varints (postcard strings in .slsh cold meta, exception lists
 * in packed .slshdb sequences). slush_put_varint returns the next free
 * byte. slush_get_varint assumes the bytes are present (validated
 * files); slush_get_varint_bounded returns NULL instead of reading
 * past lim. */
uint8_t *slush_put_varint(uint8_t *p, uint64_t v);
const uint8_t *slush_get_varint(const uint8_t *p, uint64_t *out);
const uint8_t *slush_get_varint_bounded(const uint8_t *p, const uint8_t *lim, uint64_t *out);
unsigned slush_varint_bytes(uint64_t v);

/* Stable LSD radix sort by the little-endian key at offset 0 of each
 * element (key_bytes <= 8, elem_bytes >= 8); elements are elem_bytes
 * wide. Stability plus (rid,pos)-ordered input yields (key,rid,pos)
 * order in .slsh postings and .slshdb seeds. */
void slush_radix_sort(void *a, size_t n, size_t elem_bytes, unsigned key_bytes);

/* Malloc'd copy of s[0..e) trimmed of surrounding spaces/tabs. */
char *slush_dup_range(const char *s, const char *e);

/* Malloc'd "a" "b" concatenation (index sidecar / spool paths). */
char *slush_strconcat(const char *a, const char *b);

/* Header-format-aware sequence id: token mode returns the name as-is;
 * pipe mode returns the trimmed segment before the first '|'. */
char *slush_header_id(const char *name, SlushHeaderFormat fmt);

#define XFREE(p) do { free((void *)(p)); (p) = NULL; } while (0)

#endif /* SLUSH_UTIL_H */
