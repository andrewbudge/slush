/* v15 index writer (non-sharded). */
#include "build.h"

#include "index.h"
#include "sketch.h"
#include "util.h"

#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include <zstd.h>

#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

#define PLSH_VERSION 15u

typedef struct {
    char *id, *accession, *organism;
    uint32_t len;
    uint8_t *sketch;
    uint64_t exact_key;
    uint64_t src_off, src_len;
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

static int plain_fasta_path(const char *p) {
    static const char *const compressed[] = {".gz", ".zst", ".bgz", ".bgzf", ".fq", ".fastq"};
    size_t n = strlen(p);
    char lower[512];
    if (n >= sizeof(lower)) n = sizeof(lower) - 1;
    for (size_t i = 0; i < n; i++) lower[i] = (p[i] >= 'A' && p[i] <= 'Z') ? p[i] + 32 : p[i];
    lower[n] = '\0';
    for (size_t i = 0; i < sizeof(compressed) / sizeof(compressed[0]); i++) {
        size_t m = strlen(compressed[i]);
        if (n >= m && strcmp(lower + n - m, compressed[i]) == 0) return 0;
    }
    return 1;
}

/* (byte offset, raw sequence byte length) for each FASTA record, including
 * records later skipped for length. */
typedef struct { uint64_t off, len; } SrcOffset;
static SrcOffset *scan_offsets(const char *path, size_t *out_n) {
    *out_n = 0;
    if (!plain_fasta_path(path)) return NULL;
    int fd = open(path, O_RDONLY);
    if (fd < 0) return NULL;
    struct stat st;
    if (fstat(fd, &st) != 0 || st.st_size <= 0) { close(fd); return NULL; }
    size_t len = (size_t)st.st_size;
    const uint8_t *b = mmap(NULL, len, PROT_READ, MAP_PRIVATE, fd, 0);
    close(fd);
    if (b == MAP_FAILED) return NULL;
    SrcOffset *out = NULL;
    size_t n = 0, cap = 0;
    for (size_t i = 0; i < len; i++) {
        if (b[i] != '>') continue;
        size_t j = i + 1;
        while (j < len && b[j] != '\n') j++;
        size_t ss = (j + 1 < len) ? j + 1 : len;
        size_t k = ss, se = len;
        while (k < len) {
            if (b[k] == '>' && (k == 0 || b[k - 1] == '\n')) { se = k; break; }
            k++;
        }
        if (n == cap) { cap = cap ? cap * 2 : 16; out = xrealloc(out, cap * sizeof(SrcOffset)); }
        out[n].off = ss;
        out[n].len = se - ss;
        n++;
        i = se ? se - 1 : len;
    }
    munmap((void *)b, len);
    *out_n = n;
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
                       uint64_t n, int has_seqpt, int has_seqs) {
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
                PLSH_VERSION, (unsigned long long)n, params->sketch.k, params->sketch.bins,
                params->bucket_bits,
                params->sketch.alphabet == SLUSH_ALPHA_PROTEIN ? "protein" : "nucleotide",
                params->sketch.canonical ? "true" : "false", esc,
                has_seqpt ? "true" : "false", has_seqs ? "true" : "false");
        fclose(f);
    }
    XFREE(path);
}

static void free_hits(Hit *hits, size_t n) {
    for (size_t i = 0; i < n; i++) {
        XFREE(hits[i].id);
        XFREE(hits[i].accession);
        XFREE(hits[i].organism);
        XFREE(hits[i].sketch);
    }
    XFREE(hits);
}

int slush_cmd_index(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->output == NULL) slush_die("index requires -i and -x");
    SlushIndexParams params;
    if (strcmp(cfg->profile, "nucleotide") == 0) {
        params.sketch.k = 12;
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
    if (cfg->shards > 1)
        slush_warn("--shards is not implemented in the C writer; using a single pass");

    size_t floorlen = params.sketch.k > 6 ? (size_t)params.sketch.k : 6;
    size_t minlen = cfg->min_len > floorlen ? cfg->min_len : floorlen;
    size_t nsrc = 0;
    SrcOffset *srcs = scan_offsets(cfg->input, &nsrc);

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->input);
    kseq_t *ks = kseq_init(fp);
    Hit *hits = NULL;
    size_t n = 0, cap = 0;
    size_t skipped_short = 0, skipped_invalid = 0;
    size_t ordinal = 0;
    int rc;

    LOG("sketching %s", cfg->input);
    while ((rc = kseq_read(ks)) >= 0) {
        size_t src_off = 0, src_len = 0;
        if (ordinal < nsrc) { src_off = srcs[ordinal].off; src_len = srcs[ordinal].len; }
        ordinal++;
        size_t epos = 0, nlen = 0;
        uint8_t *norm = slush_normalize((const uint8_t *)ks->seq.s, (size_t)ks->seq.l,
                                        &params.sketch, &nlen, &epos);
        if (norm == NULL) { skipped_invalid++; continue; }
        if (nlen < minlen) { skipped_short++; XFREE(norm); continue; }
        if (cfg->limit && n >= cfg->limit) { XFREE(norm); break; }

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
        if (n == cap) { cap = cap ? cap * 2 : 256; hits = xrealloc(hits, cap * sizeof(Hit)); }
        Hit *h = &hits[n++];
        parse_meta(header, cfg->header_format, &h->id, &h->accession, &h->organism);
        XFREE(header);
        h->len = (uint32_t)nlen;
        h->sketch = xmalloc(slush_sketch_bytes(&params.sketch));
        slush_sketch(norm, nlen, &params.sketch, h->sketch, NULL);
        h->exact_key = slush_exact_key(norm, nlen, &params.sketch);
        h->src_off = src_off;
        h->src_len = src_len;
        XFREE(norm);
    }
    kseq_destroy(ks);
    gzclose(fp);
    XFREE(srcs);
    if (n >= (1ULL << 32)) slush_die("n_hits exceeds u32 ref ids");

    if (cfg->bundle_sequences) {
        char *bpath = index_suffix(cfg->output, ".seqs");
        FILE *bf = fopen(bpath, "wb");
        if (bf == NULL) slush_die("cannot create %s", bpath);
        XFREE(bpath);
        fwrite("SSEQ", 1, 4, bf);
        put32(bf, 1);
        put64(bf, n);
        uint64_t *offs = xmalloc((n + 1) * sizeof(uint64_t));
        uint64_t pos = 16;
        offs[0] = 16;
        /* Re-read with kseq (plain or gzipped) and replicate the first-pass
         * filtering so record i matches hit i. */
        gzFile sfp = gzopen(cfg->input, "rb");
        if (sfp == NULL) slush_die("cannot reopen %s", cfg->input);
        kseq_t *sks = kseq_init(sfp);
        size_t written = 0;
        while (written < n && kseq_read(sks) >= 0) {
            size_t epos = 0, nlen = 0;
            uint8_t *seq = slush_normalize((const uint8_t *)sks->seq.s, (size_t)sks->seq.l,
                                           &params.sketch, &nlen, &epos);
            if (seq == NULL) continue;
            if (nlen < minlen) { XFREE(seq); continue; }
            size_t cap = ZSTD_compressBound(nlen);
            void *packed = xmalloc(cap ? cap : 1);
            size_t clen = ZSTD_compress(packed, cap, seq, nlen, 3);
            if (ZSTD_isError(clen)) slush_die("zstd compression failed: %s", ZSTD_getErrorName(clen));
            fwrite(packed, 1, clen, bf);
            pos += clen;
            offs[++written] = pos;
            XFREE(packed);
            XFREE(seq);
        }
        kseq_destroy(sks);
        gzclose(sfp);
        if (written != n) slush_die("bundle: wrote %zu of %zu refs", written, n);
        for (size_t i = 0; i <= n; i++) put64(bf, offs[i]);
        put64(bf, pos);
        fclose(bf);
        XFREE(offs);
    }

    /* Adaptive bucket count when not specified: size the bucket arrays
     * to the posting volume (~4 entries/bucket on the largest table)
     * instead of a fixed 2^20/2^24. At 20k protein refs this shrinks
     * the index from ~200 MB (mostly empty bucket arrays) to ~13 MB;
     * explicit --bucket-bits always wins (goldens pin 12). */
    if (cfg->bucket_bits < 0) {
        size_t tb = slush_tier_bands(&params.sketch);
        size_t fb = slush_frag_bands(&params.sketch);
        uint64_t entries = (uint64_t)n * (fb > tb ? fb : tb);
        unsigned bits = 12;
        while (bits < 24 && (((uint64_t)1 << bits) * 4) < entries) bits++;
        params.bucket_bits = bits;
    }

    LOG("writing %s", cfg->output);
    FILE *f = fopen(cfg->output, "wb");
    if (f == NULL) slush_die("cannot create %s", cfg->output);

    size_t tier_bands = slush_tier_bands(&params.sketch);
    size_t frag_bands = slush_frag_bands(&params.sketch);
    size_t stride = slush_sketch_bytes(&params.sketch) + 4;
    put32(f, 0x48534C50u); /* "PLSH" little-endian */
    put32(f, PLSH_VERSION);
    put64(f, n);
    put32(f, (uint32_t)stride);
    put32(f, params.bucket_bits);
    put64(f, n * 12);
    put64(f, n * frag_bands * 8);
    put32(f, (uint32_t)params.sketch.k);
    put32(f, (uint32_t)params.sketch.bins);
    put32(f, (uint32_t)params.sketch.alphabet);
    put32(f, (uint32_t)params.sketch.canonical);

    for (size_t i = 0; i < n; i++) {
        fwrite(hits[i].sketch, 1, slush_sketch_bytes(&params.sketch), f);
        put32(f, hits[i].len);
    }
    Post32 *band = xmalloc((n * tier_bands != 0 ? n * tier_bands : 1) * sizeof(Post32));
    Post32 *frag = xmalloc((n * frag_bands != 0 ? n * frag_bands : 1) * sizeof(Post32));
    Post64 *exact = xmalloc((n ? n : 1) * sizeof(Post64));
    size_t nb = 0, nf = 0;
    uint32_t *offs = xmalloc((n + 1) * sizeof(uint32_t));
    offs[0] = 0;
    FILE *cold = tmpfile();
    if (cold == NULL) slush_die("cannot create temp file");
    /* Build postings with per-hit scratch buffers. */
    uint32_t *bk = xmalloc((tier_bands ? tier_bands : 1) * sizeof(uint32_t));
    uint32_t *fk = xmalloc((frag_bands ? frag_bands : 1) * sizeof(uint32_t));
    for (size_t i = 0; i < n; i++) {
        size_t nbk = slush_band_keys(hits[i].sketch, &params.sketch, bk);
        size_t nfk = slush_frag_keys(hits[i].sketch, &params.sketch, fk);
        for (size_t j = 0; j < nbk; j++) { band[nb].key = bk[j]; band[nb].rid = (uint32_t)i; nb++; }
        for (size_t j = 0; j < nfk; j++) { frag[nf].key = fk[j]; frag[nf].rid = (uint32_t)i; nf++; }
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
    XFREE(fk);
    fwrite(offs, sizeof(uint32_t), n + 1, f);
    XFREE(offs);

    radix32(band, nb);
    radix32(frag, nf);
    radix64(exact, n);
    put64(f, (uint64_t)nb * 8);
    for (size_t i = 0; i < nb; i++) { put32(f, band[i].key); put32(f, band[i].rid); }
    write_buckets32(f, band, nb, params.bucket_bits);
    XFREE(band);
    for (size_t i = 0; i < nf; i++) { put32(f, frag[i].key); put32(f, frag[i].rid); }
    write_buckets32(f, frag, nf, params.bucket_bits);
    XFREE(frag);
    for (size_t i = 0; i < n; i++) { put64(f, exact[i].key); put32(f, exact[i].rid); }
    write_buckets64(f, exact, n, params.bucket_bits);
    XFREE(exact);

    rewind(cold);
    unsigned char buf[65536];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), cold)) > 0) fwrite(buf, 1, got, f);
    fclose(cold);
    fclose(f);

    int has_seqpt = 0;
    for (size_t i = 0; i < n; i++) if (hits[i].src_len > 0) { has_seqpt = 1; break; }
    if (has_seqpt) {
        char *sp = index_suffix(cfg->output, ".seqpt");
        FILE *sf = fopen(sp, "wb");
        if (sf == NULL) slush_die("cannot create %s", sp);
        fwrite("SLPT", 1, 4, sf);
        put32(sf, 1);
        put64(sf, n);
        for (size_t i = 0; i < n; i++) { put64(sf, hits[i].src_off); put64(sf, hits[i].src_len); }
        fclose(sf);
        XFREE(sp);
    }
    write_meta(cfg, &params, n, has_seqpt, cfg->bundle_sequences ? 1 : 0);
    LOG("%zu refs indexed (%zu short, %zu invalid)", n, skipped_short, skipped_invalid);
    free_hits(hits, n);
    return 0;
}
