/* Query cascade: exact → tier-1 → fragment sketch matching, with optional
 * alignment verification. */
#include "search.h"

#include "align.h"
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

typedef struct {
    double occ;
    uint32_t d;
    uint32_t rid;
} Potential;

static int cmp_scored(const void *a, const void *b) {
    const Scored *x = a, *y = b;
    if (x->d != y->d) return x->d < y->d ? -1 : 1;
    return x->rid < y->rid ? -1 : (x->rid > y->rid ? 1 : 0);
}

static int cmp_potential(const void *a, const void *b) {
    const Potential *x = a, *y = b;
    if (x->occ > y->occ) return -1;
    if (x->occ < y->occ) return 1;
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
    for (size_t j = 0; j < nkeys; j++) {
        size_t lo, hi;
        slush_prange(table, keys[j], &lo, &hi);
        if (hi > lo) __builtin_prefetch(table->data + lo * table->entry_size, 0, 1);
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

static int occ_contains(const uint64_t *occ, int i) {
    return (occ[i / 64] >> (i % 64)) & 1u;
}

static int occ_count(const uint64_t *occ, int bins) {
    int n = 0;
    for (int i = 0; i < bins / 64; i++) n += __builtin_popcountll(occ[i]);
    return n;
}

static uint8_t nibble_at(const uint8_t *sk, int i) {
    return (uint8_t)((sk[i / 2] >> (4 * (i % 2))) & 0xF);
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
        if (len > (uint64_t)(lim - p)) return;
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
    size_t skbytes = slush_sketch_bytes(sp);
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

    uint8_t *sk = xmalloc(skbytes);
    uint64_t *occ = xmalloc(slush_occ_words(sp) * sizeof(uint64_t));
    slush_sketch(norm, qlen, sp, sk, occ);

    uint32_t *bkeys = xmalloc(slush_tier_bands(sp) * sizeof(uint32_t));
    size_t nb = slush_band_keys(sk, sp, bkeys);
    Scored *scored = NULL;
    uint32_t distinct = 0;
    size_t n = collect_scored(idx, &idx->bands, sk, bkeys, nb, dedup, &scored, &distinct);
    qsort(scored, n, sizeof(Scored), cmp_scored);
    *cand_sum += distinct;
    XFREE(bkeys);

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
        XFREE(occ);
        XFREE(sk);
        return;
    }
    XFREE(scored);

    /* Fragment tier: 5-bin bands + query-occupied-bin containment gate. */
    uint32_t *fkeys = xmalloc(slush_frag_bands(sp) * sizeof(uint32_t));
    size_t nf = slush_frag_keys(sk, sp, fkeys);
    scored = NULL;
    uint32_t fdistinct = 0;
    size_t nfscored = collect_scored(idx, &idx->frag, sk, fkeys, nf, dedup, &scored, &fdistinct);
    *cand_sum += fdistinct;
    XFREE(fkeys);

    int qocc = occ_count(occ, bins);
    Potential *pot = xmalloc((nfscored ? nfscored : 1) * sizeof(Potential));
    size_t npot = 0;
    if (qocc > 0) {
        for (size_t i = 0; i < nfscored; i++) {
            const uint8_t *rsk = slush_index_sketch(idx, scored[i].rid);
            uint32_t rlen = 0;
            if (rsk == NULL || slush_index_ref_len(idx, scored[i].rid, &rlen) != 0) continue;
            double ql = (double)qlen, rl = (double)rlen;
            if (ql <= 0.0 || rl <= 0.0) continue;
            double ratio = (ql < rl ? ql : rl) / (ql > rl ? ql : rl);
            if (ratio > 0.83) continue;
            int matches = 0;
            for (int b = 0; b < bins; b++)
                if (occ_contains(occ, b) && nibble_at(sk, b) == nibble_at(rsk, b)) matches++;
            double occ_match = (double)matches / (double)qocc;
            if (occ_match + 1e-12 < cfg->frag_occ_gate) continue;
            pot[npot].occ = occ_match;
            pot[npot].d = scored[i].d;
            pot[npot].rid = scored[i].rid;
            npot++;
        }
    }
    qsort(pot, npot, sizeof(Potential), cmp_potential);
    for (size_t i = 0; i < npot && i < topk; i++) {
        char *bid = NULL, *acc = NULL;
        cold_meta(idx, pot[i].rid, &bid, &acc);
        uint32_t rlen = 0;
        slush_index_ref_len(idx, pot[i].rid, &rlen);
        emit(out, "P", qid, bid, acc, pot[i].d,
             slush_sketch_score(pot[i].d, bins), qlen, rlen);
        XFREE(bid);
        XFREE(acc);
        *hit_sum += 1;
    }
    if (npot == 0) emit(out, "U", qid, NULL, NULL, 0, 0, qlen, 0);
    XFREE(pot);
    XFREE(scored);
    XFREE(occ);
    XFREE(sk);
}

/* ---------------- alignment verification (M4) ---------------- */

typedef struct {
    SlushSidecar side;
    int have_side;
    SlushBundle bundle;
    int have_bundle;
    int fasta_fd;
    const uint8_t *fasta_map;
    size_t fasta_len;
    size_t nram, capram;
    char **ram_ids;
    uint8_t **ram_seqs;
    size_t *ram_lens;
} RefSource;

static int is_plain_fasta(const char *path) {
    FILE *f = fopen(path, "rb");
    if (f == NULL) return 0;
    int a = fgetc(f), b = fgetc(f);
    fclose(f);
    return !(a == 0x1F && b == 0x8B);
}

static char *index_suffix(const char *path, const char *suffix) {
    size_t n = strlen(path), m = strlen(suffix);
    char *out = xmalloc(n + m + 1);
    memcpy(out, path, n);
    memcpy(out + n, suffix, m + 1);
    return out;
}

static void refs_init(RefSource *rs, const SlushConfig *cfg, const SlushIndex *idx,
                      char *err, size_t errsz) {
    memset(rs, 0, sizeof(*rs));
    rs->fasta_fd = -1;
    char *bundled = index_suffix(cfg->index, ".seqs");
    int have_bundled = access(bundled, F_OK) == 0;
    XFREE(bundled);

    /* Auto-detect refs FASTA next to the index: foo.slsh → foo.faa, foo.fa.gz, ... */
    char *autofasta = NULL;
    if (cfg->refs == NULL) {
        static const char *exts[] = {
            ".faa", ".fasta", ".fa", ".fna",
            ".faa.gz", ".fasta.gz", ".fa.gz", ".fna.gz", NULL
        };
        const char *base = cfg->index;
        size_t blen = strlen(base);
        size_t strip_len = blen;
        if (blen > 5 && strcmp(base + blen - 5, ".slsh") == 0) strip_len = blen - 5;
        char *cand = xmalloc(strip_len + 16);
        memcpy(cand, base, strip_len);
        for (int i = 0; exts[i]; i++) {
            strcpy(cand + strip_len, exts[i]);
            if (access(cand, F_OK) == 0) { autofasta = cand; break; }
        }
        if (autofasta == NULL) XFREE(cand);
    }
    const char *refs_path = cfg->refs ? cfg->refs : autofasta;

    if (refs_path == NULL && !have_bundled)
        slush_die("search requires reference sequences (.seqs bundle, .seqpt sidecar + .faa, or --refs FASTA)");

    if (refs_path != NULL && is_plain_fasta(refs_path)) {
        rs->fasta_fd = open(refs_path, O_RDONLY);
        if (rs->fasta_fd < 0) slush_die("cannot open %s", refs_path);
        struct stat st;
        if (fstat(rs->fasta_fd, &st) != 0 || st.st_size < 0) slush_die("cannot stat %s", refs_path);
        rs->fasta_len = (size_t)st.st_size;
        rs->fasta_map = mmap(NULL, rs->fasta_len, PROT_READ, MAP_PRIVATE, rs->fasta_fd, 0);
        if (rs->fasta_map == MAP_FAILED) slush_die("cannot mmap %s", refs_path);
        if (slush_sidecar_load(&rs->side, cfg->index, idx->n_hits, err, errsz) == 0) {
            rs->have_side = 1;
            LOG("alignment sequences: seqpt random access");
            XFREE(autofasta);
            return;
        }
        slush_warn("seqpt sidecar unusable (%s); loading references into RAM", err);
    }
    if (have_bundled) {
        char bundle_err[256];
        if (slush_bundle_load(&rs->bundle, cfg->index, idx->n_hits,
                              bundle_err, sizeof(bundle_err)) == 0) {
            rs->have_bundle = 1;
            LOG("alignment sequences: bundled random access");
            XFREE(autofasta);
            return;
        }
        slush_warn("bundled seqs unusable (%s)", bundle_err);
    }
    if (refs_path == NULL)
        slush_die("no usable reference sequences (need --refs or a valid .seqs bundle)");

    gzFile fp = gzopen(refs_path, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->refs);
    kseq_t *ks = kseq_init(fp);
    int rc;
    while ((rc = kseq_read(ks)) >= 0) {
        char *id = query_id(ks, cfg->header_format);
        size_t epos = 0, nlen = 0;
        uint8_t *norm = slush_normalize((const uint8_t *)ks->seq.s, (size_t)ks->seq.l,
                                        &idx->params.sketch, &nlen, &epos);
        if (norm == NULL) nlen = 0;
        if (rs->nram == rs->capram) {
            rs->capram = rs->capram ? rs->capram * 2 : 128;
            rs->ram_ids = xrealloc(rs->ram_ids, rs->capram * sizeof(char *));
            rs->ram_seqs = xrealloc(rs->ram_seqs, rs->capram * sizeof(uint8_t *));
            rs->ram_lens = xrealloc(rs->ram_lens, rs->capram * sizeof(size_t));
        }
        rs->ram_ids[rs->nram] = id;
        rs->ram_seqs[rs->nram] = norm;
        rs->ram_lens[rs->nram] = nlen;
        rs->nram++;
    }
    kseq_destroy(ks);
    gzclose(fp);
    fprintf(stderr, "loaded %zu reference sequences for alignment\n", rs->nram);
    XFREE(autofasta);
}

static void refs_close(RefSource *rs) {
    if (rs->have_side) slush_sidecar_close(&rs->side);
    if (rs->have_bundle) slush_bundle_close(&rs->bundle);
    if (rs->fasta_map != NULL && rs->fasta_map != MAP_FAILED)
        munmap((void *)rs->fasta_map, rs->fasta_len);
    if (rs->fasta_fd >= 0) close(rs->fasta_fd);
    for (size_t i = 0; i < rs->nram; i++) {
        XFREE(rs->ram_ids[i]);
        XFREE(rs->ram_seqs[i]);
    }
    XFREE(rs->ram_ids);
    XFREE(rs->ram_seqs);
    XFREE(rs->ram_lens);
}

static int refs_fetch(RefSource *rs, uint32_t rid, const char *bid,
                      const SlushSketchParams *sp, uint8_t **out, size_t *out_len) {
    if (rs->have_bundle) {
        return slush_bundle_fetch(&rs->bundle, rid, out, out_len);
    }
    if (rs->have_side) {
        const uint8_t *raw = NULL;
        size_t rawlen = 0, epos = 0;
        if (slush_sidecar_fetch(&rs->side, rs->fasta_map, rs->fasta_len, rid, &raw, &rawlen) != 0)
            return -1;
        uint8_t *norm = slush_normalize(raw, rawlen, sp, out_len, &epos);
        if (norm == NULL) return -1;
        *out = norm;
        return 0;
    }
    for (size_t i = 0; i < rs->nram; i++) {
        if (strcmp(rs->ram_ids[i], bid) == 0) {
            *out_len = rs->ram_lens[i];
            *out = xmalloc(*out_len ? *out_len : 1);
            memcpy(*out, rs->ram_seqs[i], *out_len);
            return 0;
        }
    }
    return -1;
}

typedef struct {
    char status;
    const char *bid;
    const char *acc;
    uint32_t d, score, rlen;
    size_t qlen;
    SlushAlignment aln;
} AlignHit;

static int cmp_alignhit(const void *a, const void *b) {
    const AlignHit *x = a, *y = b;
    double k1 = (double)x->aln.matches / (double)(x->qlen ? x->qlen : 1);
    double k2 = (double)y->aln.matches / (double)(y->qlen ? y->qlen : 1);
    if (k1 != k2) return k1 > k2 ? -1 : 1;
    double p1 = slush_aln_pident(&x->aln), p2 = slush_aln_pident(&y->aln);
    if (p1 != p2) return p1 > p2 ? -1 : 1;
    double c1 = slush_aln_qcov(&x->aln, x->qlen) + slush_aln_tcov(&x->aln, x->rlen);
    double c2 = slush_aln_qcov(&y->aln, y->qlen) + slush_aln_tcov(&y->aln, y->rlen);
    if (c1 != c2) return c1 > c2 ? -1 : 1;
    if (x->aln.score != y->aln.score) return x->aln.score > y->aln.score ? -1 : 1;
    return 0;
}

static void emit_align(FILE *out, char status, const char *qid, const char *bid,
                       const char *acc, uint32_t d, uint32_t score, size_t qlen,
                       uint32_t rlen, const SlushAlignment *a) {
    fprintf(out,
            "%c\t%s\t%s\t%s\t%u\t%u\t%zu\t%u\t%.2f\t%zu\t%.2f\t%.2f\t%zu\t%zu\t%zu\t%zu\t%d\n",
            status, qid, bid ? bid : "", acc ? acc : "", d, score, qlen, rlen,
            slush_aln_pident(a), a->aln_len, slush_aln_qcov(a, qlen),
            slush_aln_tcov(a, rlen), a->qstart, a->qend, a->sstart, a->send, a->score);
}

static void run_query_align(const SlushIndex *idx, const uint8_t *norm, size_t qlen,
                            const SlushConfig *cfg, RefSource *refs, Dedup *dedup,
                            FILE *out, const char *qid, uint64_t *cand_sum, uint64_t *hit_sum) {
    const SlushSketchParams *sp = &idx->params.sketch;
    size_t skbytes = slush_sketch_bytes(sp);
    int bins = sp->bins;
    uint32_t floorlen = 6u > (uint32_t)sp->k ? 6u : (uint32_t)sp->k;
    uint32_t minlen = cfg->min_len > floorlen ? cfg->min_len : floorlen;
    size_t topk = cfg->topk > 0 ? (size_t)cfg->topk : 1;
    if (qlen < minlen) {
        SlushAlignment zero;
        memset(&zero, 0, sizeof(zero));
        emit_align(out, 'U', qid, NULL, NULL, 0, 0, qlen, 0, &zero);
        return;
    }

    /* Exact tier: trivial full-length evidence (no DP). */
    uint64_t key = slush_exact_key(norm, qlen, sp);
    size_t lo, hi;
    slush_prange(&idx->exact, key, &lo, &hi);
    for (size_t i = lo; i < hi; i++) {
        if (slush_ekey_at(&idx->exact, i) != key) continue;
        uint32_t rid = slush_ref_at(&idx->exact, i);
        uint32_t rlen = 0;
        if (slush_index_ref_len(idx, rid, &rlen) != 0 || rlen != qlen) continue;
        char *bid = NULL, *acc = NULL;
        cold_meta(idx, rid, &bid, &acc);
        SlushAlignment a;
        memset(&a, 0, sizeof(a));
        a.score = 0;
        uint8_t *rseq = NULL;
        size_t rseqlen = 0;
        if (refs_fetch(refs, rid, bid, sp, &rseq, &rseqlen) == 0 && rseqlen == qlen
            && memcmp(rseq, norm, qlen) == 0)
            a.score = slush_aln_self_score(norm, qlen, sp->alphabet);
        XFREE(rseq);
        a.matches = a.aln_len = a.q_aligned = a.t_aligned = qlen;
        a.qstart = a.sstart = 1;
        a.qend = a.send = qlen;
        emit_align(out, 'C', qid, bid, acc, 0, 100, qlen, rlen, &a);
        XFREE(bid);
        XFREE(acc);
        *cand_sum += 1;
        *hit_sum += 1;
        return;
    }

    /* Tier 1: unfiltered candidates (alignment thresholds decide). */
    uint8_t *sk = xmalloc(skbytes);
    uint64_t *occ = xmalloc(slush_occ_words(sp) * sizeof(uint64_t));
    slush_sketch(norm, qlen, sp, sk, occ);
    uint32_t *bkeys = xmalloc(slush_tier_bands(sp) * sizeof(uint32_t));
    size_t nb = slush_band_keys(sk, sp, bkeys);
    Scored *tier = NULL;
    uint32_t distinct = 0;
    size_t ntier = collect_scored(idx, &idx->bands, sk, bkeys, nb, dedup, &tier, &distinct);
    qsort(tier, ntier, sizeof(Scored), cmp_scored);
    *cand_sum += distinct;
    XFREE(bkeys);

    /* Fragment tier potentials. */
    uint32_t *fkeys = xmalloc(slush_frag_bands(sp) * sizeof(uint32_t));
    size_t nf = slush_frag_keys(sk, sp, fkeys);
    Scored *frag = NULL;
    uint32_t fdistinct = 0;
    size_t nfrag = collect_scored(idx, &idx->frag, sk, fkeys, nf, dedup, &frag, &fdistinct);
    *cand_sum += fdistinct;
    XFREE(fkeys);
    int qocc = occ_count(occ, bins);
    Potential *pot = xmalloc((nfrag ? nfrag : 1) * sizeof(Potential));
    size_t npot = 0;
    if (qocc > 0) {
        for (size_t i = 0; i < nfrag; i++) {
            const uint8_t *rsk = slush_index_sketch(idx, frag[i].rid);
            uint32_t rlen = 0;
            if (rsk == NULL || slush_index_ref_len(idx, frag[i].rid, &rlen) != 0) continue;
            double ql = (double)qlen, rl = (double)rlen;
            if (ql <= 0 || rl <= 0) continue;
            if ((ql < rl ? ql : rl) / (ql > rl ? ql : rl) > 0.83) continue;
            int matches = 0;
            for (int b = 0; b < bins; b++)
                if (occ_contains(occ, b) && nibble_at(sk, b) == nibble_at(rsk, b)) matches++;
            double om = (double)matches / (double)qocc;
            if (om + 1e-12 < cfg->frag_occ_gate) continue;
            pot[npot].occ = om;
            pot[npot].d = frag[i].d;
            pot[npot].rid = frag[i].rid;
            npot++;
        }
    }
    qsort(pot, npot, sizeof(Potential), cmp_potential);

    /* Union: tier-1 tentative status wins on duplicate ids. */
    size_t ncand = ntier < topk ? ntier : topk;
    size_t capacity = ncand + (npot < topk ? npot : topk);
    AlignHit *passing = xmalloc((capacity ? capacity : 1) * sizeof(AlignHit));
    size_t n_pass = 0;
    for (size_t phase = 0; phase < 2; phase++) {
        size_t count = phase == 0 ? ncand : (npot < topk ? npot : topk);
        for (size_t z = 0; z < count; z++) {
            uint32_t rid = phase == 0 ? tier[z].rid : pot[z].rid;
            uint32_t d = phase == 0 ? tier[z].d : pot[z].d;
            char *bid = NULL, *acc = NULL;
            cold_meta(idx, rid, &bid, &acc);
            if (bid == NULL) { XFREE(acc); continue; }
            int dup = 0;
            for (size_t k = 0; k < n_pass; k++) {
                if (passing[k].bid != NULL && strcmp(passing[k].bid, bid) == 0) {
                    dup = 1;
                    break;
                }
            }
            if (dup) { XFREE(bid); XFREE(acc); continue; }
            uint8_t *rseq = NULL;
            size_t rlen = 0;
            if (refs_fetch(refs, rid, bid, sp, &rseq, &rlen) != 0 || rlen == 0) {
                XFREE(bid); XFREE(acc); XFREE(rseq);
                continue;
            }
            double ratio = rlen < qlen ? (double)rlen / (double)qlen : (double)qlen / (double)rlen;
            SlushAlignMode mode = ratio >= 0.8 ? SLUSH_ALIGN_GLOBAL : SLUSH_ALIGN_LOCAL;
            SlushAlignment aln;
            if (slush_align(norm, qlen, rseq, rlen, sp->alphabet, mode, &aln) != 1) {
                XFREE(bid); XFREE(acc); XFREE(rseq);
                continue;
            }
            double pi = slush_aln_pident(&aln);
            double qc = slush_aln_qcov(&aln, qlen), tc = slush_aln_tcov(&aln, rlen);
            char status = 0;
            if (pi + 1e-12 >= cfg->min_pident) {
                if (qc >= 80.0 && tc >= 80.0) status = 'A';
                else if (qc >= 50.0 && tc >= 20.0) status = 'F';
            }
            XFREE(rseq);
            if (status == 0) { XFREE(bid); XFREE(acc); continue; }
            AlignHit *h = &passing[n_pass++];
            h->status = status;
            h->qlen = qlen;
            h->bid = bid;
            h->acc = acc;
            h->d = d;
            h->score = slush_sketch_score(d, bins);
            h->rlen = (uint32_t)rlen;
            h->aln = aln;
        }
    }
    qsort(passing, n_pass, sizeof(AlignHit), cmp_alignhit);
    if (n_pass > topk) n_pass = topk;
    for (size_t i = 0; i < n_pass; i++) {
        emit_align(out, passing[i].status, qid, passing[i].bid, passing[i].acc,
                   passing[i].d, passing[i].score, qlen, passing[i].rlen, &passing[i].aln);
        XFREE(passing[i].bid);
        XFREE(passing[i].acc);
        *hit_sum += 1;
    }
    if (n_pass == 0) {
        SlushAlignment zero;
        memset(&zero, 0, sizeof(zero));
        emit_align(out, 'U', qid, NULL, NULL, 0, 0, qlen, 0, &zero);
    }
    XFREE(passing);
    XFREE(pot);
    XFREE(frag);
    XFREE(tier);
    XFREE(occ);
    XFREE(sk);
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
    RefSource *refs;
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

static void *worker_main(void *arg) {
    Worker *w = arg;
    bind_worker(w->worker, w->nworkers);
    dedup_init(&w->dedup);
    w->mem = open_memstream(&w->buf, &w->buflen);
    if (w->mem == NULL) slush_die("cannot create per-thread output buffer");
    for (size_t i = w->first; i < w->last; i++) {
        const Query *q = &w->batch[i];
        run_query_align(w->idx, q->norm, q->qlen, w->cfg, w->refs, &w->dedup,
                        w->mem, q->qid, &w->cand_sum, &w->nhits);
    }
    fflush(w->mem);
    dedup_free(&w->dedup);
    slush_align_thread_cleanup();
    return NULL;
}

int slush_cmd_search(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->index == NULL) slush_die("search requires QUERIES and INDEX");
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

    RefSource refs;
    char ref_err[256];
    refs_init(&refs, cfg, &idx, ref_err, sizeof(ref_err));
    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open query file %s", cfg->input);
    kseq_t *seq = kseq_init(fp);
    FILE *out = stdout;
    if (cfg->output != NULL) {
        out = fopen(cfg->output, "wb");
        if (out == NULL) slush_die("cannot open output %s", cfg->output);
    }
    fputs("status\tquery_id\thit_id\thit_accession\tbin_distance\tsketch_score\tquery_len\tref_len\t"
          "pident\taln_len\tqcov\ttcov\tqstart\tqend\tsstart\tsend\taln_score\n", out);

    int nthreads = 1;
    const char *envt = getenv("SLUSH_THREADS");
    if (envt != NULL) nthreads = atoi(envt);
    else {
        long np = sysconf(_SC_NPROCESSORS_ONLN);
        nthreads = np > 0 ? (int)np : 1;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 4) nthreads = 4; /* measured sweet spot: memory-latency bound */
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
            w->idx = &idx; w->cfg = cfg; w->refs = &refs;
            w->mem = NULL; w->buf = NULL; w->buflen = 0;
            w->cand_sum = 0; w->nhits = 0;
            w->batch = batch;
            w->first = i * nb / nt;
            w->last = (i + 1) * nb / nt;
            w->worker = (int)i; w->nworkers = (int)nt;
            pthread_create(&tids[i], NULL, worker_main, w);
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
    refs_close(&refs);
    kseq_destroy(seq);
    gzclose(fp);
    if (out != stdout) fclose(out);
    slush_index_close(&idx);
    return 0;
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

    int nthreads = 1;
    const char *envt = getenv("SLUSH_THREADS");
    if (envt != NULL) nthreads = atoi(envt);
    else {
        long np = sysconf(_SC_NPROCESSORS_ONLN);
        nthreads = np > 0 ? (int)np : 1;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 4) nthreads = 4;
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
            w->idx = &idx; w->cfg = cfg; w->refs = NULL;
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
