/* .slshdb: positional-seed database (prototype format v1).
 *
 * Layout (all little-endian, 128-byte header):
 *   header   magic "PLSHDB01", version, alphabet, k, w, canonical,
 *            bucket_bits, reserved, nrefs, nseeds, section offsets
 *   buckets  (2^bucket_bits + 1) x u32 seed-entry offsets by key prefix
 *   seeds    nseeds x {u64 key; u32 rid; u32 pos}, sorted by (key,rid,pos)
 *   meta     nrefs  x {u32 id_off; u32 id_len; u32 seq_off; u32 seq_len}
 *   ids      concatenated reference ids (not NUL-terminated)
 *   seqs     concatenated normalized reference sequences
 *
 * Seeds are minimizers: for each window of w consecutive k-mers, the
 * minimum-hash k-mer (leftmost on ties), emitted at its position.
 * Search groups seed hits by (rid, diagonal) — candidate generation by
 * diagonal voting, the positional analogue of anchor_diagonal — then
 * verifies top candidates with slush_align on sliced regions.
 * Search is batched/threaded like the .slsh search path. */
#include "db.h"

#include "align.h"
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

#define DB_MAGIC "PLSHDB01"
#define DB_VERSION 1u
#define DB_HEADER 128u
#define DB_BUCKET_BITS 20u

typedef struct {
    SlushAlphabet alphabet;
    int k;
    int w;
    int canonical;
} DbParams;

typedef struct {
    uint64_t key;
    uint32_t rid;
    uint32_t pos;
} Seed;

typedef struct {
    uint32_t id_off, id_len, seq_off, seq_len;
} RefMeta;

typedef struct {
    int fd;
    const uint8_t *map;
    size_t map_len;
    DbParams p;
    uint64_t nrefs, nseeds;
    uint64_t buckets_off, seeds_off, meta_off, ids_off, seqs_off;
} Db;

static void resolve_db_params(const SlushConfig *cfg, DbParams *p) {
    if (strcmp(cfg->profile, "nucleotide") == 0) {
        p->k = 15;
        p->w = 10;
        p->alphabet = SLUSH_ALPHA_NUCLEOTIDE;
        p->canonical = 1;
    } else {
        p->k = 5;
        p->w = 8;
        p->alphabet = SLUSH_ALPHA_PROTEIN;
        p->canonical = 0;
    }
    if (cfg->kmer >= 0) p->k = cfg->kmer;
    if (cfg->window >= 0) p->w = cfg->window;
    if (cfg->alphabet == SLUSH_ALPHA_NUCLEOTIDE) p->alphabet = SLUSH_ALPHA_NUCLEOTIDE;
    if (cfg->canonical) p->canonical = 1;
    if (p->k < 2 || p->k > 31 || p->w < 1) slush_die("invalid seed parameters");
    if (p->alphabet == SLUSH_ALPHA_NUCLEOTIDE && p->k > 31) slush_die("k too large");
}

/* splitmix64 finalizer (same constants as sketch.c's mix). */
static uint64_t mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

static int nt_code(uint8_t b) {
    switch (b) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': case 'U': return 3;
        default: return -1;
    }
}

/* Minimizer (key,pos) pairs for one normalized sequence. Caller owns
 * the out_keys/out_pos arrays (NULL when the return is 0). Prototype
 * O(n*w) window scan; nt k-mers are rolling. */
static size_t minimizers(const uint8_t *seq, size_t len, const DbParams *p,
                         uint64_t **out_keys, uint32_t **out_pos) {
    *out_keys = NULL;
    *out_pos = NULL;
    if (len < (size_t)p->k) return 0;
    size_t nh = len - (size_t)p->k + 1;
    uint64_t *hashes = xmalloc(nh * sizeof(uint64_t));
    for (size_t i = 0; i < nh; i++) hashes[i] = UINT64_MAX;
    if (p->alphabet == SLUSH_ALPHA_NUCLEOTIDE) {
        uint64_t mask = p->k >= 32 ? UINT64_MAX : ((1ULL << (2 * p->k)) - 1);
        uint64_t fwd = 0, rc = 0;
        size_t run = 0;
        for (size_t i = 0; i < len; i++) {
            int c = nt_code(seq[i]);
            if (c < 0) { fwd = rc = 0; run = 0; continue; }
            fwd = ((fwd << 2) | (uint64_t)c) & mask;
            rc = (rc >> 2) | ((uint64_t)(3 - c) << (2 * (p->k - 1)));
            if (++run >= (size_t)p->k) {
                uint64_t code = p->canonical && rc < fwd ? rc : fwd;
                hashes[i - (size_t)p->k + 1] = mix64(code);
            }
        }
    } else {
        for (size_t i = 0; i < nh; i++) {
            uint64_t h = 1469598103934665603ULL;
            for (int j = 0; j < p->k; j++) {
                h ^= (uint64_t)seq[i + (size_t)j] + 1;
                h *= 1099511628211ULL;
            }
            hashes[i] = h;
        }
    }
    uint64_t *keys = xmalloc(nh * sizeof(uint64_t));
    uint32_t *poss = xmalloc(nh * sizeof(uint32_t));
    size_t nout = 0;
    size_t w = (size_t)p->w;
    /* Sliding-window minimum in O(nh) via a monotone deque (was an
     * O(nh*w) rescan per window). Semantics identical to the rescan:
     * leftmost minimum wins ties (back-pops use strict >), windows
     * with only invalid (UINT64_MAX) hashes emit nothing, and each
     * distinct minimizer position is emitted once in order. Invalid
     * hashes participate as ordinary MAX values in the deque. */
    size_t *dq = xmalloc(nh * sizeof(size_t));
    size_t head = 0, tail = 0, next_add = 0;
    for (size_t s = 0; s < nh; s++) {
        size_t end = s + w < nh ? s + w : nh;
        while (next_add < end) {
            while (tail > head && hashes[dq[tail - 1]] > hashes[next_add]) tail--;
            dq[tail++] = next_add++;
        }
        while (tail > head && dq[head] < s) head++;
        if (tail == head) continue;
        size_t best = dq[head];
        uint64_t best_h = hashes[best];
        if (best_h == UINT64_MAX) continue;
        /* Emit each distinct minimizer position once, in order. The
         * same position can win several consecutive windows. */
        if (nout > 0 && poss[nout - 1] == (uint32_t)best) continue;
        keys[nout] = best_h;
        poss[nout] = (uint32_t)best;
        nout++;
    }
    XFREE(dq);
    XFREE(hashes);
    *out_keys = keys;
    *out_pos = poss;
    return nout;
}

static int cmp_seed(const void *a, const void *b) {
    const Seed *x = a, *y = b;
    if (x->key != y->key) return x->key < y->key ? -1 : 1;
    if (x->rid != y->rid) return x->rid < y->rid ? -1 : 1;
    return x->pos < y->pos ? -1 : (x->pos > y->pos ? 1 : 0);
}

static void put_u32(FILE *f, uint32_t v) {
    uint8_t b[4] = {(uint8_t)v, (uint8_t)(v >> 8), (uint8_t)(v >> 16), (uint8_t)(v >> 24)};
    if (fwrite(b, 1, 4, f) != 4) slush_die("write failed");
}
static void put_u64(FILE *f, uint64_t v) {
    uint8_t b[8];
    for (int i = 0; i < 8; i++) b[i] = (uint8_t)(v >> (8 * i));
    if (fwrite(b, 1, 8, f) != 8) slush_die("write failed");
}
static uint32_t get_u32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}
static uint64_t get_u64(const uint8_t *p) {
    uint64_t v = 0;
    for (int i = 7; i >= 0; i--) v = (v << 8) | p[i];
    return v;
}

/* Header-format-aware id extraction (mirrors search.c's query_id). */
static char *db_id(const char *name, SlushHeaderFormat fmt) {
    const char *s = name ? name : "";
    if (fmt == SLUSH_HEADER_TOKEN) return xstrdup(s);
    const char *bar = strchr(s, '|');
    if (bar == NULL) return xstrdup(s);
    while (s < bar && (*s == ' ' || *s == '\t')) s++;
    const char *end = bar;
    while (end > s && (end[-1] == ' ' || end[-1] == '\t')) end--;
    char *out = xmalloc((size_t)(end - s) + 1);
    memcpy(out, s, (size_t)(end - s));
    out[end - s] = '\0';
    return out;
}

int slush_db_is_db_path(const char *path) {
    size_t n = strlen(path);
    return n > 7 && strcmp(path + n - 7, ".slshdb") == 0;
}

int slush_cmd_createdb(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->output == NULL) slush_die("createdb requires INPUT and OUTPUT");
    DbParams p;
    resolve_db_params(cfg, &p);
    SlushSketchParams sp;
    if (slush_sp_new(&sp, p.k, 256, p.alphabet, p.canonical) != 0)
        slush_die("invalid db sketch parameters");

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->input);
    kseq_t *ks = kseq_init(fp);
    Seed *seeds = NULL;
    size_t nseeds = 0, seeds_cap = 0;
    RefMeta *meta = NULL;
    size_t nrefs = 0, meta_cap = 0;
    uint8_t *id_blob = NULL, *seq_blob = NULL;
    size_t ids_len = 0, ids_cap = 0, seqs_len = 0, seqs_cap = 0;
    int rc;
    while ((rc = kseq_read(ks)) >= 0) {
        size_t err_pos = 0, nlen = 0;
        uint8_t *norm = slush_normalize((const uint8_t *)ks->seq.s, ks->seq.l, &sp, &nlen, &err_pos);
        if (norm == NULL) continue;
        if (nlen < cfg->min_len) { XFREE(norm); continue; }
        char *id_owned = xstrdup(ks->name.s ? ks->name.s : "");
        const char *id = id_owned;
        size_t idlen = strlen(id);
        if (nrefs == meta_cap) {
            meta_cap = meta_cap ? meta_cap * 2 : 1024;
            meta = xrealloc(meta, meta_cap * sizeof(RefMeta));
        }
        if (ids_len + idlen > ids_cap) {
            ids_cap = (ids_len + idlen) * 2 + 1024;
            id_blob = xrealloc(id_blob, ids_cap);
        }
        if (seqs_len + nlen > seqs_cap) {
            seqs_cap = (seqs_len + nlen) * 2 + 1024;
            seq_blob = xrealloc(seq_blob, seqs_cap);
        }
        meta[nrefs].id_off = (uint32_t)ids_len;
        meta[nrefs].id_len = (uint32_t)idlen;
        meta[nrefs].seq_off = (uint32_t)seqs_len;
        meta[nrefs].seq_len = (uint32_t)nlen;
        memcpy(id_blob + ids_len, id, idlen);
        ids_len += idlen;
        XFREE(id_owned);
        memcpy(seq_blob + seqs_len, norm, nlen);
        seqs_len += nlen;

        uint64_t *keys = NULL;
        uint32_t *poss = NULL;
        size_t ns = minimizers(norm, nlen, &p, &keys, &poss);
        for (size_t i = 0; i < ns; i++) {
            if (nseeds == seeds_cap) {
                seeds_cap = seeds_cap ? seeds_cap * 2 : 65536;
                seeds = xrealloc(seeds, seeds_cap * sizeof(Seed));
            }
            seeds[nseeds].key = keys[i];
            seeds[nseeds].rid = (uint32_t)nrefs;
            seeds[nseeds].pos = poss[i];
            nseeds++;
        }
        XFREE(keys);
        XFREE(poss);
        XFREE(norm);
        nrefs++;
    }
    kseq_destroy(ks);
    gzclose(fp);
    if (rc < -1) slush_warn("error reading %s", cfg->input);

    qsort(seeds, nseeds, sizeof(Seed), cmp_seed);
    /* Drop stop-seeds: keys occurring more than 256 times contribute
     * disproportionate hit-collection and chaining cost (repetitive
     * sequence) while carrying little discriminative value — every
     * query still has many other seeds. Measured max occurrence in
     * normal databases is <= ~300 (one key at 60k refs); repeat-tract
     * keys in pathological databases reach ~1000. */
    {
        const uint64_t maxocc = 256;
        size_t out_i = 0, i = 0;
        while (i < nseeds) {
            size_t j = i + 1;
            while (j < nseeds && seeds[j].key == seeds[i].key) j++;
            if (j - i <= maxocc) {
                memmove(seeds + out_i, seeds + i, (j - i) * sizeof(Seed));
                out_i += j - i;
            }
            i = j;
        }
        if (out_i != nseeds)
            LOG("createdb: dropped %zu stop-seeds (occ > %llu)", nseeds - out_i,
                (unsigned long long)maxocc);
        nseeds = out_i;
    }
    /* Adaptive bucket count (~4 seeds/bucket, clamped 12..24), stored
     * in the header so older .slshdb files remain readable. */
    unsigned db_bits = 12;
    while (db_bits < 24 && (((uint64_t)1 << db_bits) * 4) < nseeds) db_bits++;
    size_t nbuckets = (size_t)1 << db_bits;
    uint32_t *buckets = xcalloc(nbuckets + 1, sizeof(uint32_t));
    for (size_t i = 0; i < nseeds; i++)
        buckets[(size_t)(seeds[i].key >> (64 - db_bits)) + 1]++;
    for (size_t i = 0; i < nbuckets; i++) buckets[i + 1] += buckets[i];

    uint64_t buckets_off = DB_HEADER;
    uint64_t seeds_off = buckets_off + (uint64_t)(nbuckets + 1) * 4;
    uint64_t meta_off = seeds_off + (uint64_t)nseeds * sizeof(Seed);
    uint64_t ids_off = meta_off + (uint64_t)nrefs * sizeof(RefMeta);
    uint64_t seqs_off = ids_off + ids_len;
    uint64_t total = seqs_off + seqs_len;

    FILE *f = fopen(cfg->output, "wb");
    if (f == NULL) slush_die("cannot create %s", cfg->output);
    uint8_t hdr[DB_HEADER];
    memset(hdr, 0, sizeof(hdr));
    memcpy(hdr, DB_MAGIC, 8);
    uint32_t u32f[] = {DB_VERSION, (uint32_t)p.alphabet, (uint32_t)p.k,
                       (uint32_t)p.w, (uint32_t)p.canonical, db_bits, 0};
    for (int i = 0; i < 7; i++) {
        uint32_t v = u32f[i];
        memcpy(hdr + 8 + 4 * (size_t)i, &v, 4);
        /* values written little-endian on this format's native hosts;
         * byte-wise fixup below keeps it portable */
        uint8_t *q = hdr + 8 + 4 * (size_t)i;
        q[0] = (uint8_t)v; q[1] = (uint8_t)(v >> 8); q[2] = (uint8_t)(v >> 16); q[3] = (uint8_t)(v >> 24);
    }
    uint64_t u64f[] = {(uint64_t)nrefs, (uint64_t)nseeds, buckets_off, seeds_off,
                       meta_off, ids_off, seqs_off, total};
    for (int i = 0; i < 8; i++) {
        uint64_t v = u64f[i];
        uint8_t *q = hdr + 36 + 8 * (size_t)i;
        for (int j = 0; j < 8; j++) q[j] = (uint8_t)(v >> (8 * j));
    }
    if (fwrite(hdr, 1, sizeof(hdr), f) != sizeof(hdr)) slush_die("write failed");
    for (size_t i = 0; i <= nbuckets; i++) put_u32(f, buckets[i]);
    for (size_t i = 0; i < nseeds; i++) {
        put_u64(f, seeds[i].key);
        put_u32(f, seeds[i].rid);
        put_u32(f, seeds[i].pos);
    }
    for (size_t i = 0; i < nrefs; i++) {
        put_u32(f, meta[i].id_off);
        put_u32(f, meta[i].id_len);
        put_u32(f, meta[i].seq_off);
        put_u32(f, meta[i].seq_len);
    }
    if (ids_len && fwrite(id_blob, 1, ids_len, f) != ids_len) slush_die("write failed");
    if (seqs_len && fwrite(seq_blob, 1, seqs_len, f) != seqs_len) slush_die("write failed");
    fclose(f);
    LOG("createdb: %zu refs, %zu seeds -> %s", nrefs, nseeds, cfg->output);
    XFREE(seeds);
    XFREE(meta);
    XFREE(id_blob);
    XFREE(seq_blob);
    XFREE(buckets);
    return 0;
}

static void db_load(Db *db, const char *path) {
    memset(db, 0, sizeof(*db));
    db->fd = open(path, O_RDONLY);
    if (db->fd < 0) slush_die("cannot open %s", path);
    struct stat st;
    if (fstat(db->fd, &st) != 0) slush_die("cannot stat %s", path);
    db->map_len = (size_t)st.st_size;
    db->map = mmap(NULL, db->map_len, PROT_READ, MAP_PRIVATE, db->fd, 0);
    if (db->map == MAP_FAILED) slush_die("cannot mmap %s", path);
    if (db->map_len < DB_HEADER || memcmp(db->map, DB_MAGIC, 8) != 0
        || get_u32(db->map + 8) != DB_VERSION)
        slush_die("%s is not a .slshdb v1 database", path);
    db->p.alphabet = (SlushAlphabet)get_u32(db->map + 12);
    db->p.k = (int)get_u32(db->map + 16);
    db->p.w = (int)get_u32(db->map + 20);
    db->p.canonical = (int)get_u32(db->map + 24);
    db->nrefs = get_u64(db->map + 36);
    db->nseeds = get_u64(db->map + 44);
    db->buckets_off = get_u64(db->map + 52);
    db->seeds_off = get_u64(db->map + 60);
    db->meta_off = get_u64(db->map + 68);
    db->ids_off = get_u64(db->map + 76);
    db->seqs_off = get_u64(db->map + 84);
}

static const Seed *db_seed_at(const Db *db, size_t i) {
    return (const Seed *)(db->map + db->seeds_off + i * sizeof(Seed));
}

typedef struct {
    uint32_t rid;
    int32_t diag;    /* qpos - tpos */
    uint32_t qpos;
    uint32_t tpos;
} Hit;

/* Chain sort: by (rid, qpos, tpos). The diagonal key (forward
 * qpos-tpos, or anti-diagonal qpos+tpos for reverse-strand matches —
 * canonical seeds from a revcomp query share an anti-diagonal, not a
 * diagonal) is applied during DP chaining, not sorting. */
static int cmp_hit_r(const void *a, const void *b, void *arg) {
    (void)arg;
    const Hit *x = a, *y = b;
    if (x->rid != y->rid) return x->rid < y->rid ? -1 : 1;
    if (x->qpos != y->qpos) return x->qpos < y->qpos ? -1 : 1;
    return x->tpos < y->tpos ? -1 : (x->tpos > y->tpos ? 1 : 0);
}

static int32_t hit_key(const Hit *h, int anti) {
    return anti ? (int32_t)(h->qpos + h->tpos) : h->diag;
}

typedef struct {
    uint32_t rid;
    uint32_t hits;
    uint32_t span;
    uint32_t q_lo, q_hi;  /* query seed span (inclusive first/last qpos) */
    uint32_t t_lo, t_hi;  /* ref seed span */
    uint32_t a_q, a_t;    /* anchor hit (first seed of the best chain) */
    int anti;             /* reverse-strand group (anti-diagonal) */
} Group;

static int cmp_group(const void *a, const void *b) {
    const Group *x = a, *y = b;
    if (x->hits != y->hits) return x->hits > y->hits ? -1 : 1;
    return x->span > y->span ? -1 : (x->span < y->span ? 1 : 0);
}

typedef struct {
    char status;
    uint32_t rid;
    int32_t score;
    SlushAlignment aln;
    size_t rlen;
} DbHit;

static int cmp_dbhit(const void *a, const void *b) {
    /* Containment semantics: rank by ref coverage first (a fully
     * contained gene beats a longer partial flank-donor alignment),
     * then identity, then score. slush_aln_tcov needs rlen, carried
     * in the hit. */
    const DbHit *x = a, *y = b;
    double tx = slush_aln_tcov(&x->aln, x->rlen), ty = slush_aln_tcov(&y->aln, y->rlen);
    if (tx != ty) return tx > ty ? -1 : 1;
    double px = slush_aln_pident(&x->aln), py = slush_aln_pident(&y->aln);
    if (px != py) return px > py ? -1 : 1;
    if (x->aln.score != y->aln.score) return x->aln.score > y->aln.score ? -1 : 1;
    return 0;
}

static void db_emit(FILE *out, char status, const char *qid, const Db *db,
                    uint32_t rid, size_t qlen, const SlushAlignment *a, size_t rlen) {
    const RefMeta *m = (const RefMeta *)(db->map + db->meta_off + (size_t)rid * sizeof(RefMeta));
    /* Stored ids may be "id|accession" (pipe FASTA headers): split for
     * the hit_id/hit_accession columns like the .slsh search path. */
    const char *idp = (const char *)(db->map + db->ids_off + m->id_off);
    const char *bar = memchr(idp, '|', m->id_len);
    int id_part = bar ? (int)(bar - idp) : (int)m->id_len;
    const char *acc_part = bar ? bar + 1 : "";
    int acc_len = bar ? (int)(m->id_len - (size_t)id_part - 1) : 0;
    fprintf(out, "%c\t%s\t%.*s\t%.*s\t0\t0\t%zu\t%zu\t%.2f\t%zu\t%.2f\t%.2f\t%zu\t%zu\t%zu\t%zu\t%d\n",
            status, qid, id_part, idp, acc_len, acc_part,
            qlen, rlen, slush_aln_pident(a), a->aln_len,
            slush_aln_qcov(a, qlen), slush_aln_tcov(a, rlen),
            a->qstart, a->qend, a->sstart, a->send, a->score);
}

typedef struct {
    char *qid;
    uint8_t *norm;
    size_t qlen;
} DbQuery;

typedef struct {
    const Db *db;
    const SlushConfig *cfg;
    unsigned bucket_bits;
    const DbQuery *batch;
    size_t first, last;
    FILE *mem;
    char *buf;
    size_t buflen;
    Hit *hits;
    size_t hits_cap;
    Group *groups;
    size_t groups_cap;
    uint8_t *rcbuf;
    size_t rc_cap;
    uint64_t cand_sum, hit_sum;
} DbWorker;

static void db_process_query(DbWorker *w, const char *qid, const uint8_t *norm, size_t qlen) {
    const Db *db = w->db;
    const SlushConfig *cfg = w->cfg;
    /* Identity gate default by alphabet: nt species-level hits sit at
     * >=95% identity, protein orthologs at ~90% nominal identity align
     * at ~91% pident — a uniform 90 gate cut half of aa90s (measured).
     * Explicit --min-pident always wins. */
    const double min_pident = cfg->min_pident >= 0 ? cfg->min_pident
        : (db->p.alphabet == SLUSH_ALPHA_PROTEIN ? 70.0 : 90.0);
    FILE *out = w->mem;
    if (norm == NULL || qlen < (size_t)db->p.k) {
        fprintf(out, "U\t%s\t\t\t0\t0\t%zu\t0\t0.00\t0\t0.00\t0.00\t0\t0\t0\t0\t0\n", qid, qlen);
        return;
    }
    uint64_t *qkeys = NULL;
    uint32_t *qposs = NULL;
    size_t nq = minimizers(norm, qlen, &db->p, &qkeys, &qposs);
    size_t nhits_q = 0;
    for (size_t i = 0; i < nq; i++) {
        size_t pref = (size_t)(qkeys[i] >> (64 - w->bucket_bits));
        uint32_t lo = get_u32(db->map + db->buckets_off + pref * 4);
        uint32_t hi = get_u32(db->map + db->buckets_off + (pref + 1) * 4);
        for (uint32_t e = lo; e < hi; e++) {
            const Seed *sd = db_seed_at(db, e);
            if (sd->key != qkeys[i]) continue;
            if (nhits_q == w->hits_cap) {
                w->hits_cap = w->hits_cap ? w->hits_cap * 2 : 4096;
                w->hits = xrealloc(w->hits, w->hits_cap * sizeof(Hit));
            }
            w->hits[nhits_q].rid = sd->rid;
            w->hits[nhits_q].diag = (int32_t)qposs[i] - (int32_t)sd->pos;
            w->hits[nhits_q].qpos = qposs[i];
            w->hits[nhits_q].tpos = sd->pos;
            nhits_q++;
        }
    }
    XFREE(qkeys);
    XFREE(qposs);

    size_t ngroups = 0;
    if (nhits_q > 0) {
        /* DP chaining (two passes for nucleotide: forward diagonal
         * and anti-diagonal for revcomp queries; protein forward-only).
         * Per rid, hits sorted by qpos get chain scores dp[i] = best
         * predecessor chain within gap/drift tolerances; the best
         * chain per rid is traced back into one candidate group.
         * (Greedy sequential chaining was tried first and regressed:
         * a spurious hit poisons the chain. DP scoring is robust.) */
        int npasses = db->p.alphabet == SLUSH_ALPHA_NUCLEOTIDE ? 2 : 1;
        const int64_t dq_max = db->p.alphabet == SLUSH_ALPHA_NUCLEOTIDE ? 256 : 64;
        const int64_t dk_max = db->p.alphabet == SLUSH_ALPHA_NUCLEOTIDE ? 32 : 16;
        int32_t *dp = xmalloc(nhits_q * sizeof(int32_t));
        int32_t *prev = xmalloc(nhits_q * sizeof(int32_t));
        for (int pass = 0; pass < npasses; pass++) {
            int anti = pass;
            qsort_r(w->hits, nhits_q, sizeof(Hit), cmp_hit_r, &anti);
            size_t run_start = 0;
            for (size_t i = 0; i < nhits_q; i++) {
                if (i > run_start && w->hits[i].rid != w->hits[run_start].rid) {
                    /* close previous rid run: emit its best chain below
                     * (handled by the run-end scan after this loop) */
                    run_start = i;
                }
                int32_t best = 1, best_prev = -1;
                int64_t best_dk = INT64_MAX; /* tie-break: prefer diagonal-consistent predecessor */
                int64_t ki = hit_key(&w->hits[i], pass);
                int scanned = 0;
                for (int64_t j = (int64_t)i - 1; j >= (int64_t)run_start; j--) {
                    /* Bound the predecessor scan: repetitive hits form a
                     * dense (qpos x tpos) grid and an unbounded scan is
                     * quadratic in hits per rid (measured >300 s on a
                     * poly-A query vs 0.35 s bounded). 256 back is far
                     * beyond the true predecessor in non-repetitive data. */
                    if (++scanned > 256) break;
                    int64_t dq = (int64_t)w->hits[i].qpos - w->hits[j].qpos;
                    if (dq > dq_max) break;
                    int64_t dk = ki - (int64_t)hit_key(&w->hits[j], pass);
                    if (dk < 0) dk = -dk;
                    /* Drift-rate limit: true indels shift the diagonal
                     * occasionally (dk << dq); mirror-image false chains
                     * from the wrong-strand pass drift at dk = 2*dq. */
                    if (dk > dk_max || dk > dq + 8) continue;
                    if (dp[j] + 1 > best || (dp[j] + 1 == best && dk < best_dk)) {
                        best = dp[j] + 1; best_prev = (int32_t)j; best_dk = dk;
                    }
                }
                dp[i] = best;
                prev[i] = best_prev;
            }
            /* Emit the best chain per rid run. */
            for (size_t i = 0; i < nhits_q;) {
                size_t run_end = i + 1;
                while (run_end < nhits_q && w->hits[run_end].rid == w->hits[i].rid) run_end++;
                size_t best_i = i;
                for (size_t z = i; z < run_end; z++)
                    if (dp[z] > dp[best_i]) best_i = z;
                uint32_t t_lo = UINT32_MAX, t_hi = 0;
                uint32_t q_lo = UINT32_MAX, q_hi = 0;
                uint32_t anchor_q = 0, anchor_t = 0;
                for (int64_t c = (int64_t)best_i; c >= 0; c = prev[c]) {
                    if (w->hits[c].tpos < t_lo) t_lo = w->hits[c].tpos;
                    if (w->hits[c].tpos > t_hi) t_hi = w->hits[c].tpos;
                    if (w->hits[c].qpos < q_lo) q_lo = w->hits[c].qpos;
                    if (w->hits[c].qpos > q_hi) q_hi = w->hits[c].qpos;
                    if (prev[c] < 0) { /* chain head: anchor seed */
                        anchor_q = w->hits[c].qpos;
                        anchor_t = w->hits[c].tpos;
                    }
                }
                if (ngroups == w->groups_cap) {
                    w->groups_cap = w->groups_cap ? w->groups_cap * 2 : 1024;
                    w->groups = xrealloc(w->groups, w->groups_cap * sizeof(Group));
                }
                w->groups[ngroups].rid = w->hits[i].rid;
                w->groups[ngroups].hits = (uint32_t)dp[best_i];
                w->groups[ngroups].span = q_hi - q_lo;
                w->groups[ngroups].q_lo = q_lo;
                w->groups[ngroups].q_hi = q_hi;
                w->groups[ngroups].t_lo = t_lo;
                w->groups[ngroups].t_hi = t_hi;
                w->groups[ngroups].a_q = anchor_q;
                w->groups[ngroups].a_t = anchor_t;
                w->groups[ngroups].anti = pass;
                ngroups++;
                i = run_end;
            }
        }
        XFREE(dp);
        XFREE(prev);
        qsort(w->groups, ngroups, sizeof(Group), cmp_group);
    }

    size_t topk = cfg->topk > 0 ? (size_t)cfg->topk : 5;
    size_t min_hits = qlen >= (size_t)(4 * db->p.k) ? 2 : 1;
    DbHit *passing = xmalloc((topk ? topk : 1) * sizeof(DbHit));
    size_t n_pass = 0, n_cand = 0;
    /* Orientation handling: each rid yields up to two groups (forward
     * and anti-diagonal). A rid is only done once an orientation
     * produces a passing hit — a failed forward chain (spurious hits
     * on a revcomp query can out-chain the true anti-diagonal chain
     * at high seed density) must not block the anti-diagonal group
     * for the same rid. The candidate budget counts distinct rids
     * started, not orientations attempted. */
    uint32_t *started = xmalloc((topk ? topk : 1) * sizeof(uint32_t));
    size_t n_started = 0;
    for (size_t g = 0; g < ngroups; g++) {
        if (w->groups[g].hits < min_hits) break;
        uint32_t rid = w->groups[g].rid;
        int passed_rid = 0;
        for (size_t z = 0; z < n_pass; z++)
            if (passing[z].rid == rid) { passed_rid = 1; break; }
        if (passed_rid) continue;
        int seen_rid = 0;
        for (size_t z = 0; z < n_started; z++)
            if (started[z] == rid) { seen_rid = 1; break; }
        if (!seen_rid) {
            if (n_started >= topk) continue;
            started[n_started++] = rid;
        }
        const RefMeta *m = (const RefMeta *)(db->map + db->meta_off + (size_t)rid * sizeof(RefMeta));
        const uint8_t *rseq = db->map + db->seqs_off + m->seq_off;
        size_t rlen = m->seq_len;
        /* Interpreter: tight seed-span slices through ksw2 global
         * alignment (gg2). Fallback: sliced local scalar DP with
         * margin (ambiguous nt bytes, gg2 unavailable). Local/
         * containment semantics: status gates key on ref coverage,
         * not query coverage — a gene at 25% of a contig is a full
         * hit of that gene. */
        {
            /* Small margin beyond the seed span: alignments usually
             * extend a few bases past the first/last minimizer. */
            size_t qs0 = w->groups[g].q_lo > 32 ? w->groups[g].q_lo - 32 : 0;
            size_t qe0 = w->groups[g].q_hi + (size_t)db->p.k + 32;
            size_t ts0 = w->groups[g].t_lo > 32 ? w->groups[g].t_lo - 32 : 0;
            size_t te0 = w->groups[g].t_hi + (size_t)db->p.k + 32;
            if (qe0 > qlen) qe0 = qlen;
            if (te0 > rlen) te0 = rlen;
            SlushAlignment aln;
            int have = 0;
            if (qe0 > qs0 && te0 > ts0) {
                size_t qlen_s = qe0 - qs0;
                if (w->groups[g].anti) {
                    if (qlen_s > w->rc_cap) {
                        w->rcbuf = xrealloc(w->rcbuf, qlen_s);
                        w->rc_cap = qlen_s;
                    }
                    slush_revcomp(norm + qs0, qlen_s, w->rcbuf);
                    size_t tlen_s = te0 - ts0;
                    /* Banded anti-diagonal alignment: in rc-query vs
                     * forward-ref coordinates the path is a main
                     * diagonal (offset = anchor_rc - anchor_fwd);
                     * trim the leading excess of either slice at the
                     * anchor to centre it at band offset 0. Falls
                     * back to the unbanded alignment when the anchor
                     * sits outside the slice or the band cannot reach
                     * the end point. */
                    size_t aq_off = (size_t)((int64_t)w->groups[g].a_q - (int64_t)qs0);
                    size_t at_off = (size_t)((int64_t)w->groups[g].a_t - (int64_t)ts0);
                    if (aq_off + (size_t)db->p.k <= qlen_s && at_off + (size_t)db->p.k <= tlen_s) {
                        size_t aq_rc = qlen_s - aq_off - (size_t)db->p.k;
                        size_t trim_q = 0, trim_t = 0;
                        const uint8_t *qq = w->rcbuf, *tt = rseq + ts0;
                        size_t ql = qlen_s, tl = tlen_s;
                        if (aq_rc > at_off) { trim_q = aq_rc - at_off; qq += trim_q; ql -= trim_q; }
                        else if (at_off > aq_rc) { trim_t = at_off - aq_rc; tt += trim_t; tl -= trim_t; }
                        int band = (int)(ql > tl ? ql - tl : tl - ql) + 128;
                        if (ql > 0 && tl > 0 &&
                            slush_align_gg2_band(qq, ql, tt, tl, db->p.alphabet, band, &aln) == 1) {
                            size_t qs1 = aln.qstart + trim_q, qe1 = aln.qend + trim_q;
                            aln.qstart = qs0 + (qlen_s - qe1 + 1);
                            aln.qend = qs0 + (qlen_s - qs1 + 1);
                            aln.sstart += ts0 + trim_t;
                            aln.send += ts0 + trim_t;
                            have = 1;
                        }
                    }
                    if (!have && slush_align_gg2(w->rcbuf, qlen_s, rseq + ts0, tlen_s,
                                                 db->p.alphabet, &aln) == 1) {
                        size_t qs1 = aln.qstart, qe1 = aln.qend;
                        aln.qstart = qs0 + (qlen_s - qe1 + 1);
                        aln.qend = qs0 + (qlen_s - qs1 + 1);
                        aln.sstart += ts0;
                        aln.send += ts0;
                        have = 1;
                    }
                } else if (slush_align_gg2_band(norm + qs0, qlen_s, rseq + ts0, te0 - ts0,
                                              db->p.alphabet,
                                              (int)(qlen_s > (te0 - ts0) ? qlen_s - (te0 - ts0)
                                                                          : (te0 - ts0) - qlen_s) + 128,
                                              &aln) == 1) {
                    aln.qstart += qs0;
                    aln.qend += qs0;
                    aln.sstart += ts0;
                    aln.send += ts0;
                    have = 1;
                }
            }
            if (have) {
                double pi = slush_aln_pident(&aln);
                double tc = slush_aln_tcov(&aln, rlen);
                /* Two-tier acceptance: the tight-slice global alignment
                 * can overextend into slice flanks (forced end gaps
                 * depress pident and inflate tcov), so it may only
                 * pass outright at high identity; borderline results
                 * go through the anchor-extension confirm below, which
                 * ends at the true alignment boundary. */
                double tight_gate = min_pident > 80.0 ? min_pident : 80.0;
                char status = 0;
                if (pi + 1e-12 >= tight_gate) {
                    if (tc >= 80.0) status = 'A';
                    else if (tc >= 40.0) status = 'F';
                }
                if (status != 0) {
                    /* Tight-slice underestimate: a passing tcov here is
                     * a true pass (slice coverage <= full coverage). */
                    passing[n_pass].status = status;
                    passing[n_pass].rid = rid;
                    passing[n_pass].aln = aln;
                    passing[n_pass].rlen = rlen;
                    n_pass++;
                    continue;
                }
                /* Borderline screen: high identity but slice coverage
                 * may underestimate (seed insets, indel-segmented
                 * diagonals) — confirm with the margin LOCAL path
                 * below. Clear failures skip the scalar work. */
                if (!(pi >= min_pident - 30.0 && tc >= 10.0))
                    continue;
            }
        }
        const int64_t margin = 128 + db->p.k;
        int64_t qs = (int64_t)w->groups[g].q_lo - margin;
        int64_t ts = (int64_t)w->groups[g].t_lo - margin;
        if (qs < 0) qs = 0;
        if (ts < 0) ts = 0;
        int64_t qe = (int64_t)w->groups[g].q_hi + db->p.k + margin;
        int64_t te = (int64_t)w->groups[g].t_hi + db->p.k + margin;
        if (qe > (int64_t)qlen) qe = (int64_t)qlen;
        if (te > (int64_t)rlen) te = (int64_t)rlen;
        if (qe <= qs || te <= ts) continue;
        /* Anchor-extension confirm (ksw2 extz2, SIMD): extends both
         * directions from the chain's anchor seed over the margin
         * slice. When extz2 produces an alignment its verdict is
         * trusted (pass or fail); the scalar LOCAL path below runs
         * only when extz2 is unavailable (non-SSE2 builds). */
        {
            SlushAlignment xaln;
            int have_ext = 0;
            size_t aq = (size_t)((int64_t)w->groups[g].a_q - qs);
            size_t at = (size_t)((int64_t)w->groups[g].a_t - ts);
            if (w->groups[g].anti) {
                size_t L = (size_t)(qe - qs);
                if (L > w->rc_cap) {
                    w->rcbuf = xrealloc(w->rcbuf, L);
                    w->rc_cap = L;
                }
                slush_revcomp(norm + qs, L, w->rcbuf);
                size_t aq_rc = L - aq - (size_t)db->p.k;
                if (slush_align_anchor_extend(w->rcbuf, L, rseq + ts, (size_t)(te - ts),
                                              db->p.alphabet, aq_rc, at,
                                              (size_t)db->p.k, 128, &xaln) == 1) {
                    size_t qs1 = xaln.qstart, qe1 = xaln.qend;
                    xaln.qstart = (size_t)qs + (L - qe1 + 1);
                    xaln.qend = (size_t)qs + (L - qs1 + 1);
                    xaln.sstart += (size_t)ts;
                    xaln.send += (size_t)ts;
                    have_ext = 1;
                }
            } else if (slush_align_anchor_extend(norm + qs, (size_t)(qe - qs),
                                                 rseq + ts, (size_t)(te - ts),
                                                 db->p.alphabet, aq, at,
                                                 (size_t)db->p.k, 128, &xaln) == 1) {
                xaln.qstart += (size_t)qs;
                xaln.qend += (size_t)qs;
                xaln.sstart += (size_t)ts;
                xaln.send += (size_t)ts;
                have_ext = 1;
            }
            if (have_ext) {
                /* Span-coverage guard: if the extension died mid-span
                 * (diverged segment, ambiguous stretch), the scalar
                 * LOCAL below may do better — only trust extz verdicts
                 * whose alignment covers ~the whole chain span. */
                size_t span_q = (size_t)(w->groups[g].q_hi - w->groups[g].q_lo) + (size_t)db->p.k;
                size_t span_t = (size_t)(w->groups[g].t_hi - w->groups[g].t_lo) + (size_t)db->p.k;
                if (xaln.q_aligned * 10 < span_q * 9 || xaln.t_aligned * 10 < span_t * 9)
                    have_ext = 0;
            }
            if (have_ext) {
                double pi = slush_aln_pident(&xaln);
                double tc = slush_aln_tcov(&xaln, rlen);
                char status = 0;
                if (pi + 1e-12 >= min_pident) {
                    if (tc >= 80.0) status = 'A';
                    else if (tc >= 40.0) status = 'F';
                }
                if (status != 0) {
                    passing[n_pass].status = status;
                    passing[n_pass].rid = rid;
                    passing[n_pass].aln = xaln;
                    passing[n_pass].rlen = rlen;
                    n_pass++;
                    continue;
                }
                /* Extz produced an alignment but it does not pass:
                 * the verdict is trusted (the scalar LOCAL confirm
                 * measured zero rescues over ~4,300 borderline
                 * candidates across the regression datasets). */
                continue;
            }
        }
        SlushAlignment aln;
        if (slush_align(norm + qs, (size_t)(qe - qs), rseq + ts, (size_t)(te - ts),
                        db->p.alphabet, SLUSH_ALIGN_LOCAL, &aln) != 1)
            continue;
        aln.qstart += (size_t)qs;
        aln.qend += (size_t)qs;
        aln.sstart += (size_t)ts;
        aln.send += (size_t)ts;
        double pi = slush_aln_pident(&aln);
        double tc = slush_aln_tcov(&aln, rlen);
        char status = 0;
        if (pi + 1e-12 >= min_pident) {
            if (tc >= 80.0) status = 'A';
            else if (tc >= 40.0) status = 'F';
        }
        if (status == 0) continue;
        passing[n_pass].status = status;
        passing[n_pass].rid = rid;
        passing[n_pass].aln = aln;
        passing[n_pass].rlen = rlen;
        n_pass++;
    }
    n_cand = n_started;
    XFREE(started);
    w->cand_sum += n_cand;
    qsort(passing, n_pass, sizeof(DbHit), cmp_dbhit);
    for (size_t i = 0; i < n_pass; i++) {
        db_emit(out, passing[i].status, qid, db, passing[i].rid, qlen,
                &passing[i].aln, passing[i].rlen);
        w->hit_sum++;
    }
    if (n_pass == 0)
        fprintf(out, "U\t%s\t\t\t0\t0\t%zu\t0\t0.00\t0.00\t0.00\t0\t0\t0\t0\t0\n", qid, qlen);
    XFREE(passing);
}

static void *db_worker_main(void *arg) {
    DbWorker *w = arg;
    w->mem = open_memstream(&w->buf, &w->buflen);
    if (w->mem == NULL) slush_die("cannot create per-thread output buffer");
    for (size_t i = w->first; i < w->last; i++) {
        const DbQuery *q = &w->batch[i];
        db_process_query(w, q->qid, q->norm, q->qlen);
    }
    fflush(w->mem);
    slush_align_thread_cleanup();
    return NULL;
}

int slush_cmd_search_db(const SlushConfig *cfg) {
    Db db;
    db_load(&db, cfg->index);
    SlushSketchParams sp;
    if (slush_sp_new(&sp, db.p.k, 256, db.p.alphabet, db.p.canonical) != 0)
        slush_die("invalid db parameters in %s", cfg->index);
    unsigned bucket_bits = get_u32(db.map + 28);

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->input);
    kseq_t *ks = kseq_init(fp);
    FILE *out = stdout;
    if (cfg->output != NULL) {
        out = fopen(cfg->output, "wb");
        if (out == NULL) slush_die("cannot open %s", cfg->output);
    }
    fputs("status\tquery_id\thit_id\thit_accession\tbin_distance\tsketch_score\tquery_len\tref_len\t"
          "pident\taln_len\tqcov\ttcov\tqstart\tqend\tsstart\tsend\taln_score\n", out);

    int nthreads = slush_resolve_threads(cfg);
    size_t BATCH = 4096;
    const char *envb = getenv("SLUSH_BATCH");
    if (envb != NULL) {
        long b = strtol(envb, NULL, 10);
        if (b > 0) BATCH = (size_t)b;
    }
    if (BATCH > 1000000) BATCH = 1000000;
    DbQuery *batch = xmalloc(BATCH * sizeof(DbQuery));
    DbWorker *workers = xcalloc((size_t)nthreads, sizeof(DbWorker));
    pthread_t *tids = xmalloc((size_t)nthreads * sizeof(pthread_t));
    for (int i = 0; i < nthreads; i++) {
        workers[i].db = &db;
        workers[i].cfg = cfg;
        workers[i].bucket_bits = bucket_bits;
    }

    uint64_t nqueries = 0, nhits = 0, ncands = 0;
    slush_status_start();
    int rc;
    while ((rc = kseq_read(ks)) >= 0) {
        size_t nb = 0;
        do {
            size_t err_pos = 0, qlen = 0;
            uint8_t *norm = slush_normalize((const uint8_t *)ks->seq.s, ks->seq.l, &sp, &qlen, &err_pos);
            batch[nb].qid = db_id(ks->name.s, cfg->header_format);
            batch[nb].norm = norm;
            batch[nb].qlen = qlen;
            nb++;
        } while (nb < BATCH && (rc = kseq_read(ks)) >= 0);
        nqueries += nb;
        size_t nt = (size_t)nthreads < nb ? (size_t)nthreads : nb;
        for (size_t i = 0; i < nt; i++) {
            DbWorker *w = &workers[i];
            w->mem = NULL;
            w->buf = NULL;
            w->buflen = 0;
            w->cand_sum = 0;
            w->hit_sum = 0;
            w->batch = batch;
            w->first = i * nb / nt;
            w->last = (i + 1) * nb / nt;
            pthread_create(&tids[i], NULL, db_worker_main, w);
        }
        for (size_t i = 0; i < nt; i++) pthread_join(tids[i], NULL);
        for (size_t i = 0; i < nt; i++) {
            DbWorker *w = &workers[i];
            if (w->buflen != 0) fwrite(w->buf, 1, w->buflen, out);
            ncands += w->cand_sum;
            nhits += w->hit_sum;
            fclose(w->mem);
            free(w->buf);
            w->buf = NULL;
            w->mem = NULL;
        }
        for (size_t i = 0; i < nb; i++) {
            XFREE(batch[i].qid);
            XFREE(batch[i].norm);
        }
        slush_status(nqueries, nhits);
    }
    slush_status_done(nqueries, nhits);
    if (cfg->perf_stats)
        fprintf(stderr, "perf: queries=%llu hits=%llu candidates=%llu mean_candidates=%.2f\n",
                (unsigned long long)nqueries, (unsigned long long)nhits,
                (unsigned long long)ncands,
                nqueries ? (double)ncands / (double)nqueries : 0.0);
    for (int i = 0; i < nthreads; i++) {
        XFREE(workers[i].hits);
        XFREE(workers[i].groups);
        XFREE(workers[i].rcbuf);
    }
    XFREE(workers);
    XFREE(tids);
    XFREE(batch);
    kseq_destroy(ks);
    gzclose(fp);
    if (out != stdout) fclose(out);
    munmap((void *)db.map, db.map_len);
    close(db.fd);
    return 0;
}
