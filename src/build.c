/* v17 index writer. Records are sketched in batches by a worker pool;
 * --shards splits each batch into internal chunks whose results are
 * merged back in input order, so the single output index is identical
 * regardless of thread/shard counts. */
#include "build.h"

#include "index.h"
#include "sketch.h"
#include "util.h"

#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

#define PLSH_VERSION 17u

typedef struct {
    char *id, *accession, *organism;
    uint32_t len;
    uint8_t *sketch;
    uint64_t exact_key;
} Hit;

typedef struct { uint32_t key, rid; } Post32;
typedef struct { uint64_t key; uint32_t rid; } Post64;

static void put32(FILE *f, uint32_t v) {
    unsigned char b[4] = {(unsigned char)v, (unsigned char)(v >> 8),
                          (unsigned char)(v >> 16), (unsigned char)(v >> 24)};
    fwrite(b, 1, 4, f);
}
static void put64(FILE *f, uint64_t v) {
    put32(f, (uint32_t)v);
    put32(f, (uint32_t)(v >> 32));
}
static char *index_suffix(const char *path, const char *suffix) {
    size_t n = strlen(path), m = strlen(suffix);
    char *out = xmalloc(n + m + 1);
    memcpy(out, path, n);
    memcpy(out + n, suffix, m + 1);
    return out;
}

static char *trim(const char *s, const char *e) {
    while (s < e && (*s == ' ' || *s == '\t')) s++;
    while (e > s && (e[-1] == ' ' || e[-1] == '\t')) e--;
    char *out = xmalloc((size_t)(e - s) + 1);
    memcpy(out, s, (size_t)(e - s));
    out[e - s] = '\0';
    return out;
}

static char *first_token(const char *header) {
    const char *p = header;
    while (*p == ' ' || *p == '\t') p++;
    const char *s = p;
    while (*p && *p != ' ' && *p != '\t') p++;
    return trim(s, p);
}

static void parse_meta(const char *header, SlushHeaderFormat fmt,
                       char **id, char **acc, char **org) {
    *id = xstrdup("");
    *acc = xstrdup("");
    *org = xstrdup("");
    if (fmt != SLUSH_HEADER_PIPE) {
        XFREE(*id);
        *id = first_token(header);
        return;
    }
    const char *bar = strchr(header, '|');
    if (bar == NULL) {
        XFREE(*id);
        *id = first_token(header);
        return;
    }
    XFREE(*id);
    *id = trim(header, bar);
    const char *rest = bar + 1;
    const char *p = rest;
    while (*p == ' ' || *p == '\t') p++;
    const char *s = p;
    while (*p && *p != ' ' && *p != '\t') p++;
    XFREE(*acc);
    *acc = trim(s, p);
    const char *lb = NULL;
    for (const char *q = rest; *q; q++) if (*q == '[') lb = q;
    if (lb != NULL) {
        size_t rem = strlen(lb);
        if (rem >= 2 && lb[rem - 1] == ']') {
            XFREE(*org);
            *org = trim(lb + 1, lb + rem - 1);
        }
    }
}

/* ---- batched multi-threaded record processing -------------------------
 * The reader copies one batch of records (bounded by count and by raw
 * sequence bytes), workers sketch them in shards (chunks) grabbed from
 * an atomic counter, and the caller merges per-record results back in
 * input order. Output order therefore never depends on scheduling. */
#define INDEX_BATCH_RECORDS 8192u
#define INDEX_BATCH_BYTES (32u << 20)

enum { IDXREC_INVALID = 0, IDXREC_SHORT = 1, IDXREC_KEEP = 2 };

typedef struct {
    char *header;     /* owned: reconstructed "name comment" header */
    uint8_t *seq;     /* owned: raw sequence copy from kseq */
    size_t seq_len;
    Hit hit;          /* valid when status == IDXREC_KEEP */
    int status;
} IndexInput;

typedef struct {
    IndexInput *recs;
    size_t n;
    const SlushIndexParams *params;
    SlushHeaderFormat header_format;
    size_t minlen;
    size_t chunk_records;
    size_t nchunks;
    atomic_size_t next_chunk;
} IndexWorkerCtx;

static char *record_header(const kseq_t *ks) {
    char *header = xstrdup(ks->name.s ? ks->name.s : "");
    if (ks->comment.s && ks->comment.l > 0) {
        size_t hn = strlen(header), cn = (size_t)ks->comment.l;
        char *full = xmalloc(hn + cn + 2);
        memcpy(full, header, hn);
        full[hn] = ' ';
        memcpy(full + hn + 1, ks->comment.s, cn);
        full[hn + cn + 1] = '\0';
        XFREE(header);
        header = full;
    }
    return header;
}

static int process_index_record(const SlushIndexParams *params,
                                SlushHeaderFormat fmt, size_t minlen,
                                const char *header, const uint8_t *seq,
                                size_t seq_len, Hit *out) {
    memset(out, 0, sizeof(*out));
    size_t epos = 0, nlen = 0;
    uint8_t *norm = slush_normalize(seq, seq_len, &params->sketch, &nlen, &epos);
    if (norm == NULL) return IDXREC_INVALID;
    if (nlen < minlen) { XFREE(norm); return IDXREC_SHORT; }
    parse_meta(header, fmt, &out->id, &out->accession, &out->organism);
    out->len = (uint32_t)nlen;
    out->sketch = xmalloc(slush_sketch_bytes(&params->sketch));
    slush_sketch(norm, nlen, &params->sketch, out->sketch, NULL);
    out->exact_key = slush_exact_key(norm, nlen, &params->sketch);
    XFREE(norm);
    return IDXREC_KEEP;
}

static void *index_worker_main(void *arg) {
    IndexWorkerCtx *ctx = arg;
    for (;;) {
        size_t chunk = atomic_fetch_add_explicit(&ctx->next_chunk, 1,
                                                  memory_order_relaxed);
        if (chunk >= ctx->nchunks) break;
        size_t begin = chunk * ctx->chunk_records;
        if (begin >= ctx->n) break;
        size_t end = begin + ctx->chunk_records;
        if (end > ctx->n) end = ctx->n;
        for (size_t i = begin; i < end; i++) {
            IndexInput *r = &ctx->recs[i];
            r->status = process_index_record(ctx->params, ctx->header_format,
                                             ctx->minlen, r->header, r->seq,
                                             r->seq_len, &r->hit);
        }
    }
    slush_sketch_thread_cleanup();
    return NULL;
}

static void postcard_str(FILE *f, const char *s) {
    size_t n = strlen(s);
    while (n >= 0x80) {
        fputc((int)((n & 0x7F) | 0x80), f);
        n >>= 7;
    }
    fputc((int)n, f);
    fwrite(s, 1, strlen(s), f);
}

/* Stable LSD radix sorts. Postings are inserted in ascending ref_id, so a
 * stable key sort yields (key, ref_id) order — identical to Rust's sort.
 * Linear time beats qsort's O(n log n) at GTDB scale. */
static void radix32(Post32 *a, size_t n) {
    if (n < 2) return;
    Post32 *tmp = xmalloc(n * sizeof(Post32));
    Post32 *src = a, *dst = tmp;
    for (int pass = 0; pass < 4; pass++) {
        size_t count[256] = {0};
        unsigned shift = (unsigned)pass * 8;
        for (size_t i = 0; i < n; i++) count[(src[i].key >> shift) & 0xFF]++;
        size_t sum = 0;
        for (size_t b = 0; b < 256; b++) {
            size_t c = count[b];
            count[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; i++) {
            size_t slot = (src[i].key >> shift) & 0xFF;
            dst[count[slot]++] = src[i];
        }
        Post32 *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * sizeof(Post32));
    XFREE(tmp);
}

static void radix64(Post64 *a, size_t n) {
    if (n < 2) return;
    Post64 *tmp = xmalloc(n * sizeof(Post64));
    Post64 *src = a, *dst = tmp;
    for (int pass = 0; pass < 8; pass++) {
        size_t count[256] = {0};
        unsigned shift = (unsigned)pass * 8;
        for (size_t i = 0; i < n; i++) count[(src[i].key >> shift) & 0xFF]++;
        size_t sum = 0;
        for (size_t b = 0; b < 256; b++) {
            size_t c = count[b];
            count[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; i++) {
            size_t slot = (src[i].key >> shift) & 0xFF;
            dst[count[slot]++] = src[i];
        }
        Post64 *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * sizeof(Post64));
    XFREE(tmp);
}

static void write_buckets32(FILE *f, const Post32 *p, size_t n, unsigned bits) {
    size_t slots = ((size_t)1 << bits) + 1;
    uint32_t *buckets = xcalloc(slots, sizeof(uint32_t));
    size_t idx = 0;
    for (size_t slot = 0; slot + 1 < slots; slot++) {
        while (idx < n && (p[idx].key >> (32 - bits)) < slot) idx++;
        buckets[slot] = (uint32_t)idx;
    }
    buckets[slots - 1] = (uint32_t)n;
    fwrite(buckets, sizeof(uint32_t), slots, f);
    XFREE(buckets);
}

static void write_buckets64(FILE *f, const Post64 *p, size_t n, unsigned bits) {
    size_t slots = ((size_t)1 << bits) + 1;
    uint32_t *buckets = xcalloc(slots, sizeof(uint32_t));
    size_t idx = 0;
    for (size_t slot = 0; slot + 1 < slots; slot++) {
        while (idx < n && (p[idx].key >> (64 - bits)) < (uint64_t)slot) idx++;
        buckets[slot] = (uint32_t)idx;
    }
    buckets[slots - 1] = (uint32_t)n;
    fwrite(buckets, sizeof(uint32_t), slots, f);
    XFREE(buckets);
}

static void write_meta(const SlushConfig *cfg, const SlushIndexParams *params,
                       uint64_t n, uint32_t version) {
    const char *base = strrchr(cfg->output, '/');
    base = base ? base + 1 : cfg->output;
    char esc[1024];
    size_t e = 0;
    for (const char *p = base; *p && e + 2 < sizeof(esc); p++) {
        if (*p == '\\' || *p == '"') esc[e++] = '\\';
        esc[e++] = *p;
    }
    esc[e] = '\0';
    char *path = index_suffix(cfg->output, ".meta.json");
    FILE *f = fopen(path, "wb");
    if (f != NULL) {
        fprintf(f,
                "{\n  \"format_version\": %u,\n  \"tool\": \"slush\",\n"
                "  \"tool_version\": \"0.1.0\",\n  \"n_refs\": %llu,\n"
                "  \"params\": {\"kmer\": %d, \"bins\": %d, \"bucket_bits\": %u, "
                "\"alphabet\": \"%s\", \"canonical\": %s},\n"
                "  \"components\": {\"index\": \"%s\", \"seqpt\": %s, \"seqs\": %s}\n}\n",
                version, (unsigned long long)n, params->sketch.k, params->sketch.bins,
                params->bucket_bits,
                params->sketch.alphabet == SLUSH_ALPHA_PROTEIN ? "protein" : "nucleotide",
                params->sketch.canonical ? "true" : "false", esc,
                "false", "false");
        fclose(f);
    }
    XFREE(path);
}

static void free_hit(Hit *h) {
    XFREE(h->id);
    XFREE(h->accession);
    XFREE(h->organism);
    XFREE(h->sketch);
}

static void free_hits(Hit *hits, size_t n) {
    for (size_t i = 0; i < n; i++) free_hit(&hits[i]);
    XFREE(hits);
}

int slush_cmd_index(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->output == NULL) slush_die("index requires -i and -x");
    SlushIndexParams params;
    if (strcmp(cfg->profile, "nucleotide") == 0) {
        params.sketch.k = 8;
        params.sketch.bins = 256;
        params.sketch.alphabet = SLUSH_ALPHA_NUCLEOTIDE;
        params.sketch.canonical = 1;
        params.bucket_bits = 20;
    } else {
        slush_sp_protein_default(&params.sketch);
        params.bucket_bits = 24;
    }
    SlushAlphabet alpha = params.sketch.alphabet;
    int canonical = params.sketch.canonical;
    if (cfg->kmer >= 0) params.sketch.k = cfg->kmer;
    if (cfg->bins >= 0) params.sketch.bins = cfg->bins;
    if (cfg->alphabet == SLUSH_ALPHA_NUCLEOTIDE) alpha = SLUSH_ALPHA_NUCLEOTIDE;
    if (cfg->canonical) canonical = 1;
    if (cfg->bucket_bits >= 0) params.bucket_bits = (unsigned)cfg->bucket_bits;
    if (slush_sp_new(&params.sketch, params.sketch.k, params.sketch.bins, alpha, canonical) != 0)
        slush_die("invalid sketch parameters");
    if (params.bucket_bits < 1 || params.bucket_bits > 28) slush_die("invalid bucket bits");
    /* Worker/shard resolution: --threads > SLUSH_THREADS > min(cpus, 8)
     * via slush_resolve_threads(). --shards is the number of chunks per
     * batch (0 = auto: 4 per worker); shards==1 forces one chunk, hence
     * one worker, per batch. */
    size_t nworkers = (size_t)slush_resolve_threads(cfg);
    size_t desired_shards;
    if (cfg->shards == 0) {
        desired_shards = nworkers * 4;
    } else if (cfg->shards == 1) {
        nworkers = 1;
        desired_shards = 1;
    } else {
        if (nworkers > (size_t)cfg->shards) nworkers = (size_t)cfg->shards;
        desired_shards = (size_t)cfg->shards;
    }
    if (nworkers == 0) nworkers = 1;
    uint32_t version = PLSH_VERSION; /* v17: compare-only, no fragment tier */

    size_t floorlen = params.sketch.k > 6 ? (size_t)params.sketch.k : 6;
    size_t minlen = cfg->min_len > floorlen ? cfg->min_len : floorlen;

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->input);
    kseq_t *ks = kseq_init(fp);
    Hit *hits = NULL;
    size_t n = 0, cap = 0;
    size_t skipped_short = 0, skipped_invalid = 0;
    IndexInput *recs = xmalloc(INDEX_BATCH_RECORDS * sizeof(IndexInput));
    pthread_t *tids = xmalloc(nworkers * sizeof(pthread_t));
    IndexWorkerCtx ctx;
    ctx.recs = recs;
    ctx.params = &params;
    ctx.header_format = cfg->header_format;
    ctx.minlen = minlen;
    atomic_init(&ctx.next_chunk, 0);

    LOG("sketching %s with %zu threads (%zu shards per batch)", cfg->input, nworkers,
        cfg->shards ? (size_t)cfg->shards : nworkers * 4);
    for (;;) {
        size_t nb = 0, batch_bytes = 0;
        while (nb < INDEX_BATCH_RECORDS && batch_bytes < INDEX_BATCH_BYTES) {
            if (kseq_read(ks) < 0) break;
            IndexInput *r = &recs[nb];
            memset(r, 0, sizeof(*r));
            r->header = record_header(ks);
            r->seq_len = (size_t)ks->seq.l;
            r->seq = xmalloc(r->seq_len ? r->seq_len : 1);
            if (r->seq_len) memcpy(r->seq, ks->seq.s, r->seq_len);
            nb++;
            batch_bytes += r->seq_len;
        }
        if (nb == 0) break;

        size_t shards = desired_shards;
        if (shards > nb) shards = nb;
        if (shards == 0) shards = 1;
        ctx.n = nb;
        ctx.chunk_records = (nb + shards - 1) / shards;
        ctx.nchunks = (nb + ctx.chunk_records - 1) / ctx.chunk_records;
        atomic_store_explicit(&ctx.next_chunk, 0, memory_order_relaxed);
        size_t nt = nworkers;
        if (nt > ctx.nchunks) nt = ctx.nchunks;
        if (nt == 0) nt = 1;
        for (size_t i = 0; i < nt; i++) {
            if (pthread_create(&tids[i], NULL, index_worker_main, &ctx) != 0)
                slush_die("pthread_create failed");
        }
        for (size_t i = 0; i < nt; i++) pthread_join(tids[i], NULL);

        for (size_t i = 0; i < nb; i++) {
            IndexInput *r = &recs[i];
            if (r->status == IDXREC_INVALID) {
                skipped_invalid++;
            } else if (r->status == IDXREC_SHORT) {
                skipped_short++;
            } else if (r->status == IDXREC_KEEP) {
                if (cfg->limit && n >= (size_t)cfg->limit) {
                    free_hit(&r->hit);
                } else {
                    if (n == cap) {
                        cap = cap ? cap * 2 : 256;
                        hits = xrealloc(hits, cap * sizeof(Hit));
                    }
                    hits[n++] = r->hit;
                }
            }
            XFREE(r->header);
            XFREE(r->seq);
            memset(r, 0, sizeof(*r));
        }
        if (cfg->limit && n >= (size_t)cfg->limit) break;
    }
    XFREE(recs);
    XFREE(tids);
    kseq_destroy(ks);
    gzclose(fp);
    if (n >= (1ULL << 32)) slush_die("n_hits exceeds u32 ref ids");

    /* Adaptive bucket count when not specified: size the bucket arrays
     * to the posting volume (~4 entries/bucket on the largest table)
     * instead of a fixed 2^20/2^24. At 20k protein refs this shrinks
     * the index from ~200 MB (mostly empty bucket arrays) to ~13 MB;
     * explicit --bucket-bits always wins (goldens pin 12). */
    if (cfg->bucket_bits < 0) {
        size_t tb = slush_tier_bands(&params.sketch);
        uint64_t entries = (uint64_t)n * tb;
        unsigned bits = 12;
        while (bits < 24 && (((uint64_t)1 << bits) * 4) < entries) bits++;
        params.bucket_bits = bits;
    }

    LOG("writing %s", cfg->output);
    FILE *f = fopen(cfg->output, "wb");
    if (f == NULL) slush_die("cannot create %s", cfg->output);
    setvbuf(f, NULL, _IOFBF, 1 << 20);

    size_t tier_bands = slush_tier_bands(&params.sketch);
    size_t stride = slush_sketch_bytes(&params.sketch) + 4;
    put32(f, 0x48534C50u); /* "PLSH" little-endian */
    put32(f, version);
    put64(f, n);
    put32(f, (uint32_t)stride);
    put32(f, params.bucket_bits);
    put64(f, n * 12);
    put64(f, 0); /* frag_len: reserved, no fragment tier */
    put32(f, (uint32_t)params.sketch.k);
    put32(f, (uint32_t)params.sketch.bins);
    put32(f, (uint32_t)params.sketch.alphabet);
    put32(f, (uint32_t)params.sketch.canonical);

    for (size_t i = 0; i < n; i++) {
        fwrite(hits[i].sketch, 1, slush_sketch_bytes(&params.sketch), f);
        put32(f, hits[i].len);
    }
    Post32 *band = xmalloc((n * tier_bands != 0 ? n * tier_bands : 1) * sizeof(Post32));
    Post64 *exact = xmalloc((n ? n : 1) * sizeof(Post64));
    size_t nb = 0;
    uint32_t *offs = xmalloc((n + 1) * sizeof(uint32_t));
    offs[0] = 0;
    FILE *cold = tmpfile();
    if (cold == NULL) slush_die("cannot create temp file");
    setvbuf(cold, NULL, _IOFBF, 1 << 20);
    /* Build postings with per-hit scratch buffers. */
    uint32_t *bk = xmalloc((tier_bands ? tier_bands : 1) * sizeof(uint32_t));
    for (size_t i = 0; i < n; i++) {
        size_t nbk = slush_band_keys(hits[i].sketch, &params.sketch, bk);
        for (size_t j = 0; j < nbk; j++) { band[nb].key = bk[j]; band[nb].rid = (uint32_t)i; nb++; }
        exact[i].key = hits[i].exact_key;
        exact[i].rid = (uint32_t)i;
        postcard_str(cold, hits[i].id);
        postcard_str(cold, hits[i].accession);
        postcard_str(cold, hits[i].organism);
        uint64_t next = (uint64_t)ftell(cold);
        if (next > UINT32_MAX) slush_die("cold region exceeds 4 GiB");
        offs[i + 1] = (uint32_t)next;
    }
    XFREE(bk);
    fwrite(offs, sizeof(uint32_t), n + 1, f);
    XFREE(offs);

    radix32(band, nb);
    radix64(exact, n);
    put64(f, (uint64_t)nb * 8);
    for (size_t i = 0; i < nb; i++) { put32(f, band[i].key); put32(f, band[i].rid); }
    write_buckets32(f, band, nb, params.bucket_bits);
    XFREE(band);
    for (size_t i = 0; i < n; i++) { put64(f, exact[i].key); put32(f, exact[i].rid); }
    write_buckets64(f, exact, n, params.bucket_bits);
    XFREE(exact);

    rewind(cold);
    unsigned char buf[65536];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), cold)) > 0) fwrite(buf, 1, got, f);
    fclose(cold);
    fclose(f);

    write_meta(cfg, &params, n, version);
    LOG("%zu refs indexed (%zu short, %zu invalid)", n, skipped_short, skipped_invalid);
    free_hits(hits, n);
    return 0;
}
