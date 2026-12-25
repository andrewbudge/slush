#include "util.h"

#include <stdarg.h>
#include <sched.h>
#include <unistd.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static void oom(void) {
    fputs("slush: out of memory\n", stderr);
    exit(2);
}

/* Current wall-clock time ("HH:MM:SS") at the moment of the log
 * call, so each line is stamped when it is emitted rather than with
 * the program start time (which made long phases look instant). */
static const char *now_time_str(void) {
    static __thread char buf[16]; /* "HH:MM:SS\0" */
    time_t t = time(NULL);
    struct tm tm_buf;
    localtime_r(&t, &tm_buf);
    snprintf(buf, sizeof(buf), "%02d:%02d:%02d",
             tm_buf.tm_hour, tm_buf.tm_min, tm_buf.tm_sec);
    return buf;
}

void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (p == NULL) oom();
    return p;
}

void *xcalloc(size_t n, size_t size) {
    void *p = calloc(n ? n : 1, size ? size : 1);
    if (p == NULL) oom();
    return p;
}

void *xrealloc(void *p, size_t n) {
    void *q = realloc(p, n ? n : 1);
    if (q == NULL) oom();
    return q;
}

char *xstrdup(const char *s) {
    size_t n = strlen(s) + 1;
    char *p = xmalloc(n);
    memcpy(p, s, n);
    return p;
}

void *slush_ensure_cap(void **p, size_t *cap, size_t need, size_t elem) {
    if (need > *cap) {
        *p = xrealloc(*p, need * elem);
        *cap = need;
    }
    return *p;
}

static void vreport(const char *prefix, const char *fmt, va_list ap) {
    fputs(prefix, stderr);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
}

void slush_die(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vreport("slush: ", fmt, ap);
    va_end(ap);
    exit(2);
}

void slush_warn(const char *fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vreport("slush: warning: ", fmt, ap);
    va_end(ap);
}

void slush_log(const char *file, int line, const char *fmt, ...) {
    const char *bn = strrchr(file, '/');
    bn = bn ? bn + 1 : file;

    fprintf(stderr, "[INFO] %s ", now_time_str());
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, " (%s:%d)\n", bn, line);
}

/* Periodic status state */
static uint64_t g_status_start_ns;
static uint64_t g_status_last_ns;
static uint64_t g_status_last;
static int g_status_active;
static const char *g_status_done_label = "queries";
static const char *g_status_hits_label = "hits";
static const char *g_status_rate_label = "q";

/* Status refresh interval. Time-based (not count-based) so the gap
 * between updates stays constant however long the run goes: a
 * count-based step of 1% of done-so-far grows without bound and the
 * line appears to freeze late in long runs. */
#define SLUSH_STATUS_INTERVAL_NS 1000000000ULL

void slush_status_start(const char *done_label, const char *hits_label, const char *rate_label) {
    g_status_start_ns = slush_now_ns();
    g_status_last_ns = g_status_start_ns;
    g_status_last = 0;
    g_status_active = 1;
    if (done_label) g_status_done_label = done_label;
    if (hits_label) g_status_hits_label = hits_label;
    if (rate_label) g_status_rate_label = rate_label;
}

void slush_status(uint64_t done, uint64_t hits) {
    if (!g_status_active || done == g_status_last) return;

    uint64_t now_ns = slush_now_ns();
    if (now_ns - g_status_last_ns < SLUSH_STATUS_INTERVAL_NS) return;
    g_status_last = done;
    g_status_last_ns = now_ns;

    double elapsed_s = (double)(now_ns - g_status_start_ns) / 1e9;
    double rate = elapsed_s > 0 ? (double)done / elapsed_s : 0;

    fprintf(stderr, "\r[INFO] %s %s=%llu %s=%llu %.0f %s/s (%.1fs)",
            now_time_str(), g_status_done_label,
            (unsigned long long)done, g_status_hits_label, (unsigned long long)hits,
            rate, g_status_rate_label, elapsed_s);
    fflush(stderr);
}

void slush_status_done(uint64_t done, uint64_t hits) {
    g_status_active = 0;
    uint64_t elapsed_ns = slush_now_ns() - g_status_start_ns;
    double elapsed_s = (double)elapsed_ns / 1e9;

    /* Overwrite the in-place line with final newline */
    fprintf(stderr, "\r[INFO] %s processed %llu %s, %llu %s (%.1fs)\n",
            now_time_str(), (unsigned long long)done, g_status_done_label,
            (unsigned long long)hits, g_status_hits_label, elapsed_s);
}

int slush_resolve_threads(const SlushConfig *cfg) {
    int n;
    if (cfg != NULL && cfg->threads > 0) {
        n = cfg->threads;
    } else {
        const char *envt = getenv("SLUSH_THREADS");
        if (envt != NULL) {
            n = atoi(envt);
        } else {
            long np = sysconf(_SC_NPROCESSORS_ONLN);
            n = np > 0 ? (int)np : 1;
            if (n > 8) n = 8;
        }
    }
    if (n < 1) n = 1;
    if (n > 64) n = 64;
    return n;
}

uint64_t slush_now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

size_t slush_batch_size(void) {
    size_t batch = 4096;
    const char *envb = getenv("SLUSH_BATCH");
    if (envb != NULL) {
        long b = strtol(envb, NULL, 10);
        if (b > 0) batch = (size_t)b;
    }
    if (batch > 1000000) batch = 1000000;
    return batch;
}

void slush_spawn(pthread_t *t, void *(*fn)(void *), void *arg) {
    if (pthread_create(t, NULL, fn, arg) != 0) slush_die("pthread_create failed");
}

static int parse_cpulist(const char *path, cpu_set_t *set) {
    FILE *f = fopen(path, "r");
    if (f == NULL) return -1;
    char line[4096];
    if (fgets(line, sizeof(line), f) == NULL) { fclose(f); return -1; }
    fclose(f);
    CPU_ZERO(set);
    char *p = line;
    while (*p != '\0') {
        while (*p == ' ' || *p == '\t' || *p == '\n' || *p == ',') p++;
        if (*p == '\0') break;
        char *end = NULL;
        long a = strtol(p, &end, 10);
        long b = a;
        if (*end == '-') { p = end + 1; b = strtol(p, &end, 10); }
        p = end;
        for (long i = a; i <= b && i < CPU_SETSIZE; i++) CPU_SET((int)i, set);
    }
    return CPU_COUNT(set) > 0 ? 0 : -1;
}

/* NUMA-aware placement: on multi-node hosts, pin a worker to a CPU of its
 * node; otherwise spread workers across the online CPUs. */
void slush_bind_worker(int worker, int nworkers) {
    (void)nworkers;
    cpu_set_t set;
    char path[256];
    cpu_set_t nodes[16];
    int nn = 0;
    for (int i = 0; i < 16; i++) {
        snprintf(path, sizeof(path), "/sys/devices/system/node/node%d/cpulist", i);
        if (parse_cpulist(path, &nodes[nn]) == 0) nn++;
        else break;
    }
    if (nn > 1) {
        set = nodes[worker % nn];
    } else if (parse_cpulist("/sys/devices/system/cpu/online", &set) != 0) {
        return;
    }
    int wanted = nn > 1 ? worker / nn : worker;
    int seen = 0, chosen = -1;
    for (int c = 0; c < CPU_SETSIZE; c++) {
        if (!CPU_ISSET(c, &set)) continue;
        if (seen++ == wanted) { chosen = c; break; }
    }
    if (chosen >= 0) {
        CPU_ZERO(&set);
        CPU_SET(chosen, &set);
        (void)sched_setaffinity(0, sizeof(set), &set);
    }
}

uint8_t *slush_put_varint(uint8_t *p, uint64_t v) {
    while (v >= 0x80) {
        *p++ = (uint8_t)((v & 0x7F) | 0x80);
        v >>= 7;
    }
    *p++ = (uint8_t)v;
    return p;
}

/* Shared varint core; lim == NULL selects the legacy unbounded form
 * (assumes a well-formed varint is present, truncating after the
 * 10th byte on malformed input, as before). */
static const uint8_t *get_varint_core(const uint8_t *p, const uint8_t *lim,
                                      uint64_t *out) {
    uint64_t v = 0;
    unsigned shift = 0;
    while (lim == NULL || p < lim) {
        uint8_t b = *p++;
        if (shift < 64) v |= (uint64_t)(b & 0x7F) << shift;
        if (!(b & 0x80)) { *out = v; return p; }
        shift += 7;
        if (shift >= 70) break;
    }
    if (lim == NULL) { *out = v; return p; }
    return NULL;
}

const uint8_t *slush_get_varint(const uint8_t *p, uint64_t *out) {
    return get_varint_core(p, NULL, out);
}

const uint8_t *slush_get_varint_bounded(const uint8_t *p, const uint8_t *lim, uint64_t *out) {
    return get_varint_core(p, lim, out);
}

unsigned slush_varint_bytes(uint64_t v) {
    unsigned n = 1;
    while (v >= 0x80) { v >>= 7; n++; }
    return n;
}

void slush_radix_sort(void *a, size_t n, size_t elem_bytes, unsigned key_bytes) {
    if (n < 2) return;
    uint8_t *tmp = xmalloc(n * elem_bytes);
    uint8_t *src = a, *dst = tmp;
    for (unsigned pass = 0; pass < key_bytes; pass++) {
        size_t count[256] = {0};
        unsigned shift = pass * 8;
        for (size_t i = 0; i < n; i++) {
            uint64_t key = slush_rd64(src + i * elem_bytes);
            count[(key >> shift) & 0xFF]++;
        }
        size_t sum = 0;
        for (int b = 0; b < 256; b++) {
            size_t c = count[b];
            count[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; i++) {
            uint8_t *e = src + i * elem_bytes;
            uint64_t key = slush_rd64(e);
            size_t slot = (key >> shift) & 0xFF;
            memcpy(dst + count[slot]++ * elem_bytes, e, elem_bytes);
        }
        uint8_t *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * elem_bytes);
    free(tmp);
}

char *slush_dup_range(const char *s, const char *e) {
    while (s < e && (*s == ' ' || *s == '\t')) s++;
    while (e > s && (e[-1] == ' ' || e[-1] == '\t')) e--;
    char *out = xmalloc((size_t)(e - s) + 1);
    memcpy(out, s, (size_t)(e - s));
    out[e - s] = '\0';
    return out;
}

char *slush_strconcat(const char *a, const char *b) {
    size_t n = strlen(a), m = strlen(b);
    char *out = xmalloc(n + m + 1);
    memcpy(out, a, n);
    memcpy(out + n, b, m + 1);
    return out;
}

char *slush_header_id(const char *name, SlushHeaderFormat fmt) {
    const char *s = name ? name : "";
    if (fmt != SLUSH_HEADER_PIPE) return xstrdup(s);
    const char *bar = strchr(s, '|');
    if (bar == NULL) return xstrdup(s);
    return slush_dup_range(s, bar);
}
