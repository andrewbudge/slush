/* Query cascade: exact → tier-1 → fragment sketch matching, with optional
 * alignment verification. */
#include "search.h"

#include "align.h"
#include "db.h"
#include "index.h"
#include "sketch.h"
#include "util.h"

#include <fcntl.h>
#include <pthread.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

#define DEDUP_BITS 18
#define DEDUP_SLOTS (1u << DEDUP_BITS)

typedef struct {
    uint32_t *slots;
    uint32_t *stamps;
    size_t mask;
    uint32_t gen;
} Dedup;

static void dedup_init(Dedup *d) {
    d->slots = xcalloc(DEDUP_SLOTS, sizeof(uint32_t));
    d->stamps = xcalloc(DEDUP_SLOTS, sizeof(uint32_t));
    d->mask = DEDUP_SLOTS - 1;
    d->gen = 0;
}

static void dedup_free(Dedup *d) {
    XFREE(d->slots);
    XFREE(d->stamps);
}

static void dedup_begin(Dedup *d) {
    d->gen++;
    if (d->gen == 0) { /* wrap: clear stamps rather than dropping candidates */
        memset(d->stamps, 0, DEDUP_SLOTS * sizeof(uint32_t));
        d->gen = 1;
    }
}

/* `list` contains the rids accepted so far; used for the overflow fallback
 * so no candidate is ever silently dropped. */
static int dedup_insert(Dedup *d, uint32_t rid, const uint32_t *list, size_t nlist) {
    size_t i = ((size_t)rid * 2654435761u) & d->mask;
    for (size_t probe = 0; probe < 64; probe++) {
        size_t at = (i + probe) & d->mask;
        if (d->stamps[at] != d->gen) {
            d->stamps[at] = d->gen;
            d->slots[at] = rid;
            return 1;
        }
        if (d->slots[at] == rid) return 0;
    }
    for (size_t j = 0; j < nlist; j++)
        if (list[j] == rid) return 0;
    return 1;
}

typedef struct {
    uint32_t d;
    uint32_t rid;
} Scored;

static int cmp_scored(const void *a, const void *b) {
    const Scored *x = a, *y = b;
    if (x->d != y->d) return x->d < y->d ? -1 : 1;
    return x->rid < y->rid ? -1 : (x->rid > y->rid ? 1 : 0);
}

static uint32_t rd32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}

/* Collect distinct candidates from one postings table and score each by
 * sketch bin distance. */
static size_t collect_scored(const SlushIndex *idx, const SlushPostings *table,
                             const uint8_t *qsk, const uint32_t *keys, size_t nkeys,
                             Dedup *dedup, Scored **out, uint32_t *distinct) {
    uint32_t *rids = NULL;
    size_t nrids = 0, cap = 0;
    dedup_begin(dedup);
    /* Phase 1: resolve every bucket range and prefetch all postings
     * starts up front — the previous one-entry-ahead prefetch never
     * overlapped the ~100 ns random-access latency (cachegrind: 90% of
     * D1 misses in prange/pkey over the mmap'd tables). nkeys <= 820
     * (fragment bands at bins=4096). */
    size_t los[820], his[820];
    for (size_t j = 0; j < nkeys; j++) {
        slush_prange(table, keys[j], &los[j], &his[j]);
        if (his[j] > los[j])
            __builtin_prefetch(table->data + los[j] * table->entry_size, 0, 1);
    }
    for (size_t j = 0; j < nkeys; j++) {
        size_t lo = los[j], hi = his[j];
        for (size_t i = lo; i < hi; i++) {
            if (table->entry_size == 8 && slush_pkey_at(table, i) != keys[j]) continue;
            if (table->entry_size == 12 && slush_ekey_at(table, i) != keys[j]) continue;
            uint32_t rid = slush_ref_at(table, i);
            if (!dedup_insert(dedup, rid, rids, nrids)) continue;
            if (nrids == cap) {
                cap = cap ? cap * 2 : 64;
                rids = xrealloc(rids, cap * sizeof(uint32_t));
            }
            rids[nrids++] = rid;
        }
    }
    *distinct = (uint32_t)nrids;
    size_t n = 0;
    Scored *scored = xmalloc((nrids ? nrids : 1) * sizeof(Scored));
    size_t skbytes = slush_sketch_bytes(&idx->params.sketch);
    for (size_t i = 0; i < nrids; i++) {
        const uint8_t *rsk = slush_index_sketch(idx, rids[i]);
        if (i + 1 < nrids) {
            const uint8_t *nxt = slush_index_sketch(idx, rids[i + 1]);
            if (nxt != NULL) __builtin_prefetch(nxt, 0, 0);
        }
        if (rsk == NULL) continue;
        scored[n].d = (uint32_t)idx->params.sketch.bins - slush_matching_bins(qsk, rsk, skbytes);
        scored[n].rid = rids[i];
        n++;
    }
    XFREE(rids);
    *out = scored;
    return n;
}

/* Decode one postcard ColdMeta record: three length-prefixed UTF-8 strings.
 * Returns malloc'd id/accession; organism is skipped. */
static void cold_meta(const SlushIndex *idx, uint32_t rid, char **id, char **acc) {
    *id = *acc = NULL;
    if ((uint64_t)rid >= idx->n_hits) return;
    uint32_t start = rd32(idx->map + idx->off_off + (size_t)rid * 4);
    uint32_t end = rd32(idx->map + idx->off_off + (size_t)(rid + 1) * 4);
    if (end < start || (size_t)end > idx->map_len - idx->cold_off) return;
    const uint8_t *p = idx->map + idx->cold_off + start;
    const uint8_t *lim = idx->map + idx->cold_off + end;
    for (int field = 0; field < 3; field++) {
        uint64_t len = 0, shift = 0;
        while (p < lim) {
            uint8_t c = *p++;
            len |= (uint64_t)(c & 0x7F) << shift;
            if ((c & 0x80) == 0) break;
            shift += 7;
        }
        if (len > (uint64_t)(lim - p)) { XFREE(*id); *id = NULL; return; }
        if (field == 0) {
            *id = xmalloc((size_t)len + 1);
            memcpy(*id, p, (size_t)len);
            (*id)[len] = '\0';
        } else if (field == 1) {
            *acc = xmalloc((size_t)len + 1);
            memcpy(*acc, p, (size_t)len);
            (*acc)[len] = '\0';
        }
        p += len;
    }
}

typedef struct {
    char status;
    uint32_t rid;
    uint32_t d;
    uint32_t score;
} Hit;

static char *query_id(const kseq_t *seq, SlushHeaderFormat fmt) {
    const char *name = seq->name.s ? seq->name.s : "";
    if (fmt == SLUSH_HEADER_TOKEN) return xstrdup(name);
    const char *bar = strchr(name, '|');
    if (bar == NULL) return xstrdup(name);
    while (name < bar && (*name == ' ' || *name == '\t')) name++;
    const char *end = bar;
    while (end > name && (end[-1] == ' ' || end[-1] == '\t')) end--;
    char *out = xmalloc((size_t)(end - name) + 1);
    memcpy(out, name, (size_t)(end - name));
    out[end - name] = '\0';
    return out;
}

static void emit(FILE *out, const char *status, const char *qid, const char *bid,
                 const char *acc, uint32_t d, uint32_t score, size_t qlen, uint32_t ref_len) {
    fprintf(out, "%s\t%s\t%s\t%s\t%u\t%u\t%zu\t%u\n",
            status, qid, bid ? bid : "", acc ? acc : "", d, score, qlen, ref_len);
}

static void run_query(const SlushIndex *idx, const uint8_t *norm, size_t qlen,
                      const SlushConfig *cfg, Dedup *dedup, FILE *out,
                      const char *qid, uint64_t *cand_sum, uint64_t *hit_sum) {
    const SlushSketchParams *sp = &idx->params.sketch;
    int bins = sp->bins;
    uint32_t min_len_floor = 6u > (uint32_t)sp->k ? 6u : (uint32_t)sp->k;
    uint32_t min_len = cfg->min_len > min_len_floor ? cfg->min_len : min_len_floor;
    if (qlen < min_len) {
        emit(out, "U", qid, NULL, NULL, 0, 0, qlen, 0);
        return;
    }

    /* Exact tier: 64-bit key + equal length, lowest ref id first. */
    uint64_t key = slush_exact_key(norm, qlen, sp);
    size_t lo, hi;
    slush_prange(&idx->exact, key, &lo, &hi);
    for (size_t i = lo; i < hi; i++) {
        if (slush_ekey_at(&idx->exact, i) != key) continue;
        uint32_t rid = slush_ref_at(&idx->exact, i);
        uint32_t rlen = 0;
        if (slush_index_ref_len(idx, rid, &rlen) == 0 && rlen == qlen) {
            char *bid = NULL, *acc = NULL;
            cold_meta(idx, rid, &bid, &acc);
            emit(out, "C", qid, bid, acc, 0, 100, qlen, rlen);
            XFREE(bid);
            XFREE(acc);
            *cand_sum += 1;
            *hit_sum += 1;
            return;
        }
    }

    /* Per-query scratch on the stack (bins <= 4096 by construction):
     * sketch <= 2048 B, occupancy <= 64 words, tier bands <= 512.
     * Avoids heap allocations per query. */
    uint8_t sk[2048];
    uint64_t occ[64];
    uint32_t bkeys[512];
    slush_sketch(norm, qlen, sp, sk, occ);

    size_t nb = slush_band_keys(sk, sp, bkeys);
    Scored *scored = NULL;
    uint32_t distinct = 0;
    size_t n = collect_scored(idx, &idx->bands, sk, bkeys, nb, dedup, &scored, &distinct);
    qsort(scored, n, sizeof(Scored), cmp_scored);
    *cand_sum += distinct;

    size_t topk = cfg->topk > 0 ? (size_t)cfg->topk : 1;
    size_t nnear = 0;
    for (size_t i = 0; i < n && nnear < topk; i++) {
        if (slush_sketch_score(scored[i].d, bins) < cfg->sketch_score) break;
        nnear++;
    }
    if (nnear > 0) {
        for (size_t i = 0; i < nnear; i++) {
            char *bid = NULL, *acc = NULL;
            cold_meta(idx, scored[i].rid, &bid, &acc);
            uint32_t rlen = 0;
            slush_index_ref_len(idx, scored[i].rid, &rlen);
            emit(out, "N", qid, bid, acc, scored[i].d,
                 slush_sketch_score(scored[i].d, bins), qlen, rlen);
            XFREE(bid);
            XFREE(acc);
            *hit_sum += 1;
        }
        XFREE(scored);
        return;
    }
    XFREE(scored);

    emit(out, "U", qid, NULL, NULL, 0, 0, qlen, 0);
}

/* ---------------- parallel query batches ---------------- */

typedef struct {
    char *qid;
    uint8_t *norm;
    size_t qlen;
} Query;

typedef struct {
    const SlushIndex *idx;
    const SlushConfig *cfg;
    Dedup dedup;
    FILE *mem;
    char *buf;
    size_t buflen;
    uint64_t cand_sum, nhits;
    const Query *batch;
    size_t first, last; /* contiguous chunk: output order is preserved */
    int worker, nworkers;
} Worker;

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
static void bind_worker(int worker, int nworkers) {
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

int slush_cmd_search(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->index == NULL) slush_die("search requires QUERIES and INDEX");
    if (slush_db_is_db_path(cfg->index)) return slush_cmd_search_db(cfg);
    slush_die("search requires a .slshdb database (build with 'slush createdb'); "
              ".slsh indexes are for 'compare'");
}

/* ---------------- compare (sketch-only) ---------------- */

static void *compare_worker_main(void *arg) {
    Worker *w = arg;
    bind_worker(w->worker, w->nworkers);
    dedup_init(&w->dedup);
    w->mem = open_memstream(&w->buf, &w->buflen);
    if (w->mem == NULL) slush_die("cannot create per-thread output buffer");
    for (size_t i = w->first; i < w->last; i++) {
        const Query *q = &w->batch[i];
        run_query(w->idx, q->norm, q->qlen, w->cfg, &w->dedup,
                  w->mem, q->qid, &w->cand_sum, &w->nhits);
    }
    fflush(w->mem);
    dedup_free(&w->dedup);
    slush_sketch_thread_cleanup();
    return NULL;
}

int slush_cmd_compare(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->index == NULL) slush_die("compare requires QUERIES and INDEX");
    if (cfg->frag_occ_gate < 0.0 || cfg->frag_occ_gate > 1.0)
        slush_die("--frag-occ-gate must be between 0 and 1");

    SlushIndex idx;
    char err[256];
    LOG("loading index %s", cfg->index);
    if (slush_index_load(&idx, cfg->index, err, sizeof(err)) != 0) slush_die("%s", err);
    const SlushSketchParams *sp = &idx.params.sketch;
    LOG("index params: kmer=%d bucket_bits=%u bins=%d bands=%zux8 alphabet=%s canonical=%s",
        sp->k, idx.params.bucket_bits, sp->bins, slush_tier_bands(sp),
        sp->alphabet == SLUSH_ALPHA_PROTEIN ? "protein" : "nucleotide",
        sp->canonical ? "true" : "false");

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open query file %s", cfg->input);
    kseq_t *seq = kseq_init(fp);
    FILE *out = stdout;
    if (cfg->output != NULL) {
        out = fopen(cfg->output, "wb");
        if (out == NULL) slush_die("cannot open output %s", cfg->output);
    }
    fputs("status\tquery_id\thit_id\thit_accession\tbin_distance\tsketch_score\tquery_len\tref_len\n", out);

    int nthreads = slush_resolve_threads(cfg);
    size_t BATCH = 4096;
    const char *envb = getenv("SLUSH_BATCH");
    if (envb != NULL) {
        long b = strtol(envb, NULL, 10);
        if (b > 0) BATCH = (size_t)b;
    }
    if (BATCH > 1000000) BATCH = 1000000;
    Query *batch = xmalloc(BATCH * sizeof(Query));
    Worker *workers = xmalloc((size_t)nthreads * sizeof(Worker));
    pthread_t *tids = xmalloc((size_t)nthreads * sizeof(pthread_t));
    uint64_t nqueries = 0, nhits = 0, cand_sum = 0;
    slush_status_start();
    int rc;
    while ((rc = kseq_read(seq)) >= 0) {
        size_t nb = 0;
        do {
            char *qid = query_id(seq, cfg->header_format);
            size_t nlen = 0, errpos = 0;
            uint8_t *norm = slush_normalize((const uint8_t *)seq->seq.s, (size_t)seq->seq.l,
                                            sp, &nlen, &errpos);
            if (norm == NULL) nlen = 0;
            batch[nb].qid = qid;
            batch[nb].norm = norm;
            batch[nb].qlen = nlen;
            nb++;
        } while (nb < BATCH && (rc = kseq_read(seq)) >= 0);
        nqueries += nb;
        size_t nt = (size_t)nthreads < nb ? (size_t)nthreads : nb;
        for (size_t i = 0; i < nt; i++) {
            Worker *w = &workers[i];
            w->idx = &idx; w->cfg = cfg;
            w->mem = NULL; w->buf = NULL; w->buflen = 0;
            w->cand_sum = 0; w->nhits = 0;
            w->batch = batch;
            w->first = i * nb / nt;
            w->last = (i + 1) * nb / nt;
            w->worker = (int)i; w->nworkers = (int)nt;
            pthread_create(&tids[i], NULL, compare_worker_main, w);
        }
        for (size_t i = 0; i < nt; i++) pthread_join(tids[i], NULL);
        for (size_t i = 0; i < nt; i++) {
            Worker *w = &workers[i];
            if (w->buflen != 0) fwrite(w->buf, 1, w->buflen, out);
            cand_sum += w->cand_sum;
            nhits += w->nhits;
            fclose(w->mem);
            free(w->buf);
        }
        for (size_t i = 0; i < nb; i++) {
            XFREE(batch[i].qid);
            XFREE(batch[i].norm);
        }
        slush_status(nqueries, nhits);
    }
    if (rc < -1) slush_warn("error reading query file %s", cfg->input);
    slush_status_done(nqueries, nhits);
    if (cfg->perf_stats)
        fprintf(stderr, "perf: queries=%llu hits=%llu candidates=%llu mean_candidates=%.2f\n",
                (unsigned long long)nqueries, (unsigned long long)nhits,
                (unsigned long long)cand_sum,
                nqueries ? (double)cand_sum / (double)nqueries : 0.0);
    XFREE(batch);
    XFREE(workers);
    XFREE(tids);
    kseq_destroy(seq);
    gzclose(fp);
    if (out != stdout) fclose(out);
    slush_index_close(&idx);
    return 0;
}
