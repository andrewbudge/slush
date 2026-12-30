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

/* Long queries are split into overlapping windows before sketching so flanks
 * and other genes do not dilute the whole-query sketch. All aggregation stays
 * sketch-only: window hits are merged by reference id using the best sketch
 * distance and the number of windows that supported the hit (sketch-level
 * containment/support). */
#define COMPARE_WINDOW_LEN 2000u
#define COMPARE_WINDOW_STEP 1000u
#define AGG_INIT_SLOTS 1024u

typedef struct {
    uint32_t rid;
    uint32_t best_d;
    uint32_t support; /* qualifying windows */
} AggHit;

typedef struct {
    AggHit *hits;
    size_t nhits, hits_cap;
    size_t *slots;
    uint32_t *stamps;
    size_t cap; /* power of two */
    uint32_t gen;
} AggState;

static size_t agg_slot(uint32_t rid, size_t mask) {
    return ((size_t)rid * 2654435761u) & mask;
}

static void agg_init(AggState *a) {
    memset(a, 0, sizeof(*a));
    a->cap = AGG_INIT_SLOTS;
    a->slots = xmalloc(a->cap * sizeof(*a->slots));
    a->stamps = xcalloc(a->cap, sizeof(*a->stamps));
}

static void agg_free(AggState *a) {
    XFREE(a->hits);
    XFREE(a->slots);
    XFREE(a->stamps);
    a->nhits = a->hits_cap = 0;
    a->cap = 0;
    a->gen = 0;
}

static void agg_begin(AggState *a) {
    a->nhits = 0;
    if (++a->gen == 0) { /* wrap: clear stamps rather than losing entries */
        memset(a->stamps, 0, a->cap * sizeof(*a->stamps));
        a->gen = 1;
    }
}

static void agg_rehash(AggState *a, size_t newcap) {
    size_t *slots = xmalloc(newcap * sizeof(*slots));
    uint32_t *stamps = xcalloc(newcap, sizeof(*stamps));
    size_t mask = newcap - 1;
    for (size_t i = 0; i < a->nhits; i++) {
        size_t slot = agg_slot(a->hits[i].rid, mask);
        while (stamps[slot]) slot = (slot + 1) & mask;
        stamps[slot] = 1;
        slots[slot] = i;
    }
    XFREE(a->slots);
    XFREE(a->stamps);
    a->slots = slots;
    a->stamps = stamps;
    a->cap = newcap;
    a->gen = 1;
}

static AggHit *agg_get(AggState *a, uint32_t rid) {
    for (;;) {
        size_t mask = a->cap - 1;
        size_t slot = agg_slot(rid, mask);
        while (a->stamps[slot] == a->gen) {
            AggHit *h = &a->hits[a->slots[slot]];
            if (h->rid == rid) return h;
            slot = (slot + 1) & mask;
        }
        if ((a->nhits + 1) * 2 > a->cap) {
            agg_rehash(a, a->cap * 2);
            continue;
        }
        if (a->nhits == a->hits_cap) {
            size_t ncap = a->hits_cap ? a->hits_cap * 2 : 64;
            a->hits = xrealloc(a->hits, ncap * sizeof(*a->hits));
            a->hits_cap = ncap;
        }
        a->stamps[slot] = a->gen;
        a->slots[slot] = a->nhits;
        AggHit *h = &a->hits[a->nhits++];
        h->rid = rid;
        h->best_d = UINT32_MAX;
        h->support = 0;
        return h;
    }
}

static int cmp_agg(const void *a, const void *b) {
    const AggHit *x = a, *y = b;
    if (x->best_d != y->best_d) return x->best_d < y->best_d ? -1 : 1;
    if (x->support != y->support) return x->support > y->support ? -1 : 1;
    return x->rid < y->rid ? -1 : (x->rid > y->rid ? 1 : 0);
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
     * D1 misses in prange/postings over the mmap'd tables). nkeys <= 1024
     * (v18 bands at bins=4096). */
    size_t los[SLUSH_MAX_BANDS], his[SLUSH_MAX_BANDS];
    for (size_t j = 0; j < nkeys; j++) {
        slush_prange(table, keys[j], &los[j], &his[j]);
        if (his[j] > los[j])
            __builtin_prefetch(table->data + los[j] * table->entry_size, 0, 1);
    }
    for (size_t j = 0; j < nkeys; j++) {
        size_t lo = los[j], hi = his[j];
        /* Entries in this bucket share the key prefix, so compare the
         * stored suffix against the query key's suffix. */
        uint64_t want_suffix = (uint64_t)keys[j] & slush_post_suffix_mask(table);
        for (size_t i = lo; i < hi; i++) {
            if (slush_post_suffix(table, i) != want_suffix) continue;
            uint32_t rid = slush_post_rid(table, i);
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
    uint32_t start = slush_rd32(idx->map + idx->off_off + (size_t)rid * 4);
    uint32_t end = slush_rd32(idx->map + idx->off_off + (size_t)(rid + 1) * 4);
    if (end < start || (size_t)end > idx->map_len - idx->cold_off) return;
    const uint8_t *p = idx->map + idx->cold_off + start;
    const uint8_t *lim = idx->map + idx->cold_off + end;
    for (int field = 0; field < 3; field++) {
        uint64_t len = 0;
        p = slush_get_varint_bounded(p, lim, &len);
        if (p == NULL) { XFREE(*id); *id = NULL; return; }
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

static void emit(FILE *out, const char *status, const char *qid, const char *bid,
                 const char *acc, uint32_t d, uint32_t score, size_t qlen, uint32_t ref_len) {
    fprintf(out, "%s\t%s\t%s\t%s\t%u\t%u\t%zu\t%u\n",
            status, qid, bid ? bid : "", acc ? acc : "", d, score, qlen, ref_len);
}

static void run_query(const SlushIndex *idx, const uint8_t *norm, size_t qlen,
                      const SlushConfig *cfg, Dedup *dedup, AggState *agg, FILE *out,
                      const char *qid, uint64_t *cand_sum, uint64_t *hit_sum) {
    const SlushSketchParams *sp = &idx->params.sketch;
    int bins = sp->bins;
    size_t min_len = slush_effective_min_len(cfg->min_len, sp->k);
    if (qlen < min_len) {
        emit(out, "U", qid, NULL, NULL, 0, 0, qlen, 0);
        return;
    }

    /* Exact tier: 64-bit key + equal length, lowest ref id first. */
    uint64_t key = slush_exact_key(norm, qlen, sp);
    size_t lo, hi;
    slush_prange(&idx->exact, key, &lo, &hi);
    uint64_t want_suffix = key & slush_post_suffix_mask(&idx->exact);
    for (size_t i = lo; i < hi; i++) {
        if (slush_post_suffix(&idx->exact, i) != want_suffix) continue;
        uint32_t rid = slush_post_rid(&idx->exact, i);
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

    /* Per-query scratch on the stack (sized by SLUSH_MAX_BINS /
     * SLUSH_MAX_BANDS; valid bin counts guarantee the fit). */
    uint8_t sk[SLUSH_MAX_BINS];
    uint32_t bkeys[SLUSH_MAX_BANDS];
    size_t topk = cfg->topk > 0 ? (size_t)cfg->topk : 1;

    if (qlen > COMPARE_WINDOW_LEN) {
        agg_begin(agg);
        size_t start = 0;
        for (;;) {
            if (start + COMPARE_WINDOW_LEN >= qlen)
                start = qlen - COMPARE_WINDOW_LEN;
            slush_sketch(norm + start, COMPARE_WINDOW_LEN, sp, sk);
            size_t nb = slush_band_keys(sk, sp, bkeys);
            Scored *scored = NULL;
            uint32_t distinct = 0;
            size_t n = collect_scored(idx, &idx->bands, sk, bkeys, nb, dedup,
                                      &scored, &distinct);
            *cand_sum += distinct;
            for (size_t j = 0; j < n; j++) {
                if (slush_sketch_score(scored[j].d, bins) < cfg->sketch_score) continue;
                AggHit *h = agg_get(agg, scored[j].rid);
                if (scored[j].d < h->best_d) h->best_d = scored[j].d;
                h->support++;
            }
            XFREE(scored);
            if (start == qlen - COMPARE_WINDOW_LEN) break;
            start += COMPARE_WINDOW_STEP;
        }
        if (agg->nhits > 0) {
            qsort(agg->hits, agg->nhits, sizeof(AggHit), cmp_agg);
            size_t nnear = agg->nhits < topk ? agg->nhits : topk;
            for (size_t i = 0; i < nnear; i++) {
                const AggHit *h = &agg->hits[i];
                char *bid = NULL, *acc = NULL;
                cold_meta(idx, h->rid, &bid, &acc);
                uint32_t rlen = 0;
                slush_index_ref_len(idx, h->rid, &rlen);
                emit(out, "N", qid, bid, acc, h->best_d,
                     slush_sketch_score(h->best_d, bins), qlen, rlen);
                XFREE(bid);
                XFREE(acc);
                *hit_sum += 1;
            }
            return;
        }
        emit(out, "U", qid, NULL, NULL, 0, 0, qlen, 0);
        return;
    }

    slush_sketch(norm, qlen, sp, sk);
    size_t nb = slush_band_keys(sk, sp, bkeys);
    Scored *scored = NULL;
    uint32_t distinct = 0;
    size_t n = collect_scored(idx, &idx->bands, sk, bkeys, nb, dedup, &scored, &distinct);
    qsort(scored, n, sizeof(Scored), cmp_scored);
    *cand_sum += distinct;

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
    AggState agg;
    FILE *mem;
    char *buf;
    size_t buflen;
    uint64_t cand_sum, nhits;
    const Query *batch;
    size_t first, last; /* contiguous chunk: output order is preserved */
    int worker, nworkers;
} Worker;

int slush_cmd_search(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->index == NULL) slush_die("search requires QUERIES and INDEX");
    if (slush_db_is_db_path(cfg->index)) return slush_cmd_search_db(cfg);
    slush_die("search requires a .slshdb database (build with 'slush createdb'); "
              ".slsh indexes are for 'compare'");
}

/* ---------------- compare (sketch-only) ---------------- */

static void *compare_worker_main(void *arg) {
    Worker *w = arg;
    slush_bind_worker(w->worker, w->nworkers);
    dedup_init(&w->dedup);
    agg_init(&w->agg);
    w->mem = open_memstream(&w->buf, &w->buflen);
    if (w->mem == NULL) slush_die("cannot create per-thread output buffer");
    for (size_t i = w->first; i < w->last; i++) {
        const Query *q = &w->batch[i];
        run_query(w->idx, q->norm, q->qlen, w->cfg, &w->dedup, &w->agg,
                  w->mem, q->qid, &w->cand_sum, &w->nhits);
    }
    fflush(w->mem);
    dedup_free(&w->dedup);
    agg_free(&w->agg);
    slush_sketch_thread_cleanup();
    return NULL;
}

int slush_cmd_compare(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->index == NULL) slush_die("compare requires QUERIES and INDEX");

    SlushIndex idx;
    char err[256];
    LOG("loading index %s", cfg->index);
    if (slush_index_load(&idx, cfg->index, err, sizeof(err)) != 0) slush_die("%s", err);
    const SlushSketchParams *sp = &idx.params.sketch;
    LOG("index params: kmer=%d bucket_bits=%u bins=%d bands=%zux4 alphabet=%s canonical=%s",
        sp->k, idx.params.bucket_bits, sp->bins, slush_tier_bands(sp),
        slush_alphabet_name(sp->alphabet),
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
    size_t BATCH = slush_batch_size();
    Query *batch = xmalloc(BATCH * sizeof(Query));
    Worker *workers = xmalloc((size_t)nthreads * sizeof(Worker));
    pthread_t *tids = xmalloc((size_t)nthreads * sizeof(pthread_t));
    uint64_t nqueries = 0, nhits = 0, cand_sum = 0;
    slush_status_start("queries", "hits", "q");
    int rc;
    while ((rc = kseq_read(seq)) >= 0) {
        size_t nb = 0;
        do {
            char *qid = slush_header_id(seq->name.s ? seq->name.s : "", cfg->header_format);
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
            slush_spawn(&tids[i], compare_worker_main, w);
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
