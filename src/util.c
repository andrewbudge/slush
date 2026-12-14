#include "util.h"

#include <stdarg.h>
#include <unistd.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static void oom(void) {
    fputs("slush: out of memory\n", stderr);
    exit(2);
}

/* Wall-clock timestamp of program start, captured once. */
static char g_start_time[16]; /* "HH:MM:SS\0" */
static int g_time_init;

static const char *start_time_str(void) {
    if (!g_time_init) {
        time_t t = time(NULL);
        struct tm tm_buf;
        localtime_r(&t, &tm_buf);
        snprintf(g_start_time, sizeof(g_start_time), "%02d:%02d:%02d",
                 tm_buf.tm_hour, tm_buf.tm_min, tm_buf.tm_sec);
        g_time_init = 1;
    }
    return g_start_time;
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

void slush_die(const char *fmt, ...) {
    va_list ap;
    fputs("slush: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    exit(2);
}

void slush_warn(const char *fmt, ...) {
    va_list ap;
    fputs("slush: warning: ", stderr);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
}

void slush_log(const char *file, int line, const char *fmt, ...) {
    const char *bn = strrchr(file, '/');
    bn = bn ? bn + 1 : file;

    fprintf(stderr, "[INFO] %s ", start_time_str());
    va_list ap;
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fprintf(stderr, " (%s:%d)\n", bn, line);
}

/* Periodic status state */
static uint64_t g_status_start_ns;
static uint64_t g_status_last;
static int g_status_active;

void slush_status_start(void) {
    g_status_start_ns = slush_now_ns();
    g_status_last = 0;
    g_status_active = 1;
}

void slush_status(uint64_t done, uint64_t hits) {
    if (!g_status_active) return;

    /* Report at ~1% intervals or every 10k, whichever is larger */
    uint64_t step = done > 10000 ? done / 100 : 10000;
    if (step < 10000) step = 10000;
    if (done - g_status_last < step && done != g_status_last) return;
    g_status_last = done;

    uint64_t elapsed_ns = slush_now_ns() - g_status_start_ns;
    double elapsed_s = (double)elapsed_ns / 1e9;
    double rate = elapsed_s > 0 ? (double)done / elapsed_s : 0;

    fprintf(stderr, "\r[INFO] %s queries=%llu hits=%llu %.0f q/s (%.1fs)",
            start_time_str(), (unsigned long long)done, (unsigned long long)hits,
            rate, elapsed_s);
    fflush(stderr);
}

void slush_status_done(uint64_t done, uint64_t hits) {
    g_status_active = 0;
    uint64_t elapsed_ns = slush_now_ns() - g_status_start_ns;
    double elapsed_s = (double)elapsed_ns / 1e9;

    /* Overwrite the in-place line with final newline */
    fprintf(stderr, "\r[INFO] %s processed %llu queries, %llu hits (%.1fs)\n",
            start_time_str(), (unsigned long long)done, (unsigned long long)hits, elapsed_s);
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
