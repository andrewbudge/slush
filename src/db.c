/* .slshdb: positional-seed database (format v4).
 *
 * Layout (all little-endian, 128-byte header):
 *   header   magic "PLSHDB04", version, alphabet, k, w, canonical,
 *            bucket_bits, pack_bits, entry_bytes, key_bits, code_mode,
 *            entry_bits, rid_bits, pos_bits, suffix_bits,
 *            nrefs, nseeds, section offsets (seqs, seeds, buckets, meta, ids)
 *   seqs     per-ref encoded normalized sequences (byte-aligned per
 *            record). Nucleotide: 2 bits/base for ACGT plus a sparse
 *            N-position list, with a per-record 3-bit ACGTN fallback
 *            for dense ambiguity (see pack_seq_nt). Protein: 5
 *            bits/residue.
 *   seeds    nseeds x bitpacked entry (key suffix below the bucket
 *            prefix + rid_bits + pos_bits, LSB-first, byte-aligned per
 *            entry), sorted by (key,rid,pos); stop-seeds capped at
 *            256 sampled occurrences per key
 *   buckets  (2^bucket_bits + 1) x u64 seed-entry offsets by key prefix
 *   meta     nrefs  x {u64 id_off; u64 seq_off; u32 id_len; u32 seq_len}
 *   ids      concatenated reference ids (not NUL-terminated)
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
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>

#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

#define DB_MAGIC "PLSHDB04"
#define DB_VERSION 4u
#define DB_HEADER 128u
#define DB_BUCKET_BITS 20u

typedef struct {
    SlushAlphabet alphabet;
    int k;
    int w;
    int canonical;
} DbParams;

typedef struct {
    uint64_t id_off, seq_off;
    uint32_t id_len, seq_len;
} RefMeta;

typedef struct {
    int fd;
    const uint8_t *map;
    size_t map_len;
    DbParams p;
    uint64_t nrefs, nseeds;
    uint64_t buckets_off, seeds_off, meta_off, ids_off, seqs_off;
    unsigned pack_bits;
    unsigned entry_bytes;
    unsigned bucket_bits;
    unsigned entry_bits, rid_bits, pos_bits, suffix_bits;
    int key_bits;
    int code_mode;
} Db;

static void resolve_db_params(const SlushConfig *cfg, DbParams *p) {
    if (strcmp(cfg->profile, "nucleotide") == 0) {
        p->k = 15;
        /* w40 (density ~0.049/bp) vs the old w10 (~0.18/bp): measured
         * on the internal datasets, contig recall is unchanged and
         * 250 bp amplicon recall drops ~1%, while seed volume (the
         * dominant .slshdb cost at genome scale) drops ~3.7x. */
        p->w = 40;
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

/* Minimizer emissions for one normalized sequence: the minimum-hash
 * k-mer (leftmost on ties) of each window of w consecutive k-mers,
 * emitted once per distinct position, in order. Streaming monotone
 * deque over lazily generated per-position hashes: O(nh) time, O(w)
 * memory (the previous implementation materialized O(nh) hash/key/pos
 * arrays per sequence). Hashes and packed k-mer codes are both kept:
 * selection is by the mixed hash, while the code (nt: canonical 2-bit
 * code; protein: 5-bit-per-residue packing) is what .slshdb v4 stores
 * when it fits in 32 bits. Semantics are identical to the old rescan:
 * leftmost minimum wins ties (back-pops use strict >), windows with
 * only invalid (UINT64_MAX) hashes emit nothing, and invalid hashes
 * participate as ordinary MAX values in the deque. */
typedef struct {
    uint64_t hash;
    uint64_t code;
    uint32_t pos;
} SeedEmit;

typedef struct {
    size_t pos;
    uint64_t hash;
    uint64_t code;
} DequeEnt;

static uint64_t prot_packed_code(const uint8_t *seq, size_t s, int k) {
    uint64_t code = 0;
    for (int j = 0; j < k; j++) {
        uint8_t b = seq[s + (size_t)j];
        uint64_t sym = (b >= 'A' && b <= 'Z') ? (uint64_t)(b - 'A')
                       : b == '*' ? 26 : 0;
        code = (code << 5) | sym;
    }
    return code;
}

static size_t minimizer_emits(const uint8_t *seq, size_t len, const DbParams *p,
                              SeedEmit **out) {
    *out = NULL;
    if (len < (size_t)p->k) return 0;
    const size_t nh = len - (size_t)p->k + 1;
    const size_t w = p->w > 0 ? (size_t)p->w : 1;
    const size_t dqcap = (w < nh ? w : nh) + 1;
    DequeEnt *dq = xmalloc(dqcap * sizeof(DequeEnt));
    size_t dq_head = 0, dq_count = 0;
    SeedEmit *emits = NULL;
    size_t nout = 0, cap = 0;
    /* Rolling nt k-mer state (canonical code + mix64 hash). */
    const int is_nt = p->alphabet == SLUSH_ALPHA_NUCLEOTIDE;
    uint64_t mask = 0, fwd = 0, rc = 0;
    size_t run = 0, scan_i = 0;
    if (is_nt) mask = p->k >= 32 ? UINT64_MAX : ((1ULL << (2 * p->k)) - 1);
    size_t next_add = 0;
    for (size_t ws = 0; ws < nh; ws++) {
        size_t end = ws + w < nh ? ws + w : nh;
        while (next_add < end) {
            uint64_t hash = UINT64_MAX, code = 0;
            if (is_nt) {
                size_t target = next_add + (size_t)p->k;
                while (scan_i < target) {
                    int c = nt_code(seq[scan_i++]);
                    if (c < 0) { fwd = rc = 0; run = 0; continue; }
                    fwd = ((fwd << 2) | (uint64_t)c) & mask;
                    rc = (rc >> 2) | ((uint64_t)(3 - c) << (2 * (p->k - 1)));
                    if (++run >= (size_t)p->k) {
                        code = p->canonical && rc < fwd ? rc : fwd;
                        hash = mix64(code);
                    }
                }
            } else {
                uint64_t h = 1469598103934665603ULL;
                for (int j = 0; j < p->k; j++) {
                    h ^= (uint64_t)seq[next_add + (size_t)j] + 1;
                    h *= 1099511628211ULL;
                }
                hash = h;
                code = prot_packed_code(seq, next_add, p->k);
            }
            while (dq_count > 0) {
                size_t back = (dq_head + dq_count - 1) % dqcap;
                if (dq[back].hash > hash) dq_count--;
                else break;
            }
            dq[(dq_head + dq_count) % dqcap] = (DequeEnt){next_add, hash, code};
            dq_count++;
            next_add++;
        }
        while (dq_count > 0 && dq[dq_head].pos < ws) {
            dq_head = (dq_head + 1) % dqcap;
            dq_count--;
        }
        if (dq_count == 0) continue;
        DequeEnt best = dq[dq_head];
        if (best.hash == UINT64_MAX) continue;
        if (nout > 0 && emits[nout - 1].pos == (uint32_t)best.pos) continue;
        if (nout == cap) {
            cap = cap ? cap * 2 : 256;
            emits = xrealloc(emits, cap * sizeof(SeedEmit));
        }
        emits[nout++] = (SeedEmit){best.hash, best.code, (uint32_t)best.pos};
    }
    XFREE(dq);
    if (nout == 0) { XFREE(emits); return 0; }
    *out = emits;
    return nout;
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

/* ---- v4 seed keys, packed sequences, streaming build ------------------
 * Seed keys are either an exact packed k-mer code (nt k<=16: canonical
 * 2-bit code; protein k<=6: 5-bit/residue packing) or a 64-bit hash.
 * Persisted entries are bit-packed to the widths actually needed
 * (key suffix, rid, pos), so entries shrink as the corpus fits in
 * fewer bits. Temp spool entries are fixed 12 bytes in code mode or 16
 * bytes in hash mode. Stored reference sequences are compressed per
 * record: nt uses 2 bits/base for ACGT plus a sparse delta-encoded list
 * of N positions (other IUPAC symbols are collapsed to N, as before),
 * falling back to 3 bits/base for records where dense ambiguity would
 * make the exception list larger; protein stays 5 bits/residue. This
 * cuts the sequence section 8-16x vs ASCII (most nt records are pure
 * ACGT). The build streams: records are processed in bounded batches,
 * packed seqs write straight to the output, meta/ids spool to temp
 * files, and seeds append to 256 temp partition files by key prefix.
 * Partitions are then radix-sorted one at a time (bounded memory),
 * stop-seeds are capped at 256 sampled occurrences per key, and the
 * sorted entries stream into the final seeds section. Peak RAM is
 * O(batch + largest partition), not O(input). */
static void store32le(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)v; p[1] = (uint8_t)(v >> 8);
    p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
}
static void store64le(uint8_t *p, uint64_t v) {
    for (int i = 0; i < 8; i++) p[i] = (uint8_t)(v >> (8 * i));
}

static unsigned db_pack_bits(SlushAlphabet alpha) {
    /* Nominal symbol width: nt records encode 2-bit ACGT + exceptions. */
    return alpha == SLUSH_ALPHA_NUCLEOTIDE ? 2 : 5;
}

/* Code mode: the seed sort key is the packed k-mer code itself (exact,
 * no collisions beyond identical k-mers). key_bits is the code's bit
 * width (2k nt, 5k protein). */
static int db_code_mode(const DbParams *p, int *key_bits) {
    if (p->alphabet == SLUSH_ALPHA_NUCLEOTIDE) {
        if (p->k <= 16) { *key_bits = 2 * p->k; return 1; }
    } else if (p->k <= 6) {
        *key_bits = 5 * p->k;
        return 1;
    }
    *key_bits = 64;
    return 0;
}

static uint64_t db_seed_sortkey(const SeedEmit *e, int code_mode) {
    return code_mode ? (uint64_t)(uint32_t)e->code : e->hash;
}

static unsigned db_seed_partition(uint64_t key, int code_mode, int key_bits) {
    if (code_mode) {
        if (key_bits <= 8) return (unsigned)key;
        return (unsigned)(key >> (key_bits - 8));
    }
    return (unsigned)(key >> 56);
}

static size_t db_seed_prefix(uint64_t key, int code_mode, int key_bits,
                             unsigned bucket_bits) {
    if (code_mode) {
        if (bucket_bits >= (unsigned)key_bits) return 0;
        return (size_t)(key >> (key_bits - (int)bucket_bits));
    }
    return (size_t)(key >> (64 - bucket_bits));
}

static uint64_t entry_field(uint64_t lo, uint64_t hi, unsigned off,
                            unsigned nbits) {
    if (nbits == 0) return 0;
    uint64_t mask = nbits >= 64 ? UINT64_MAX : ((1ULL << nbits) - 1);
    if (off >= 64) return (hi >> (off - 64)) & mask;
    if (off + nbits <= 64) return (lo >> off) & mask;
    return ((lo >> off) | (hi << (64 - off))) & mask;
}

/* Entry i lives in bucket pref: the key's top bucket_bits are implicit
 * in pref, so the stored entry carries only the suffix below them. */
static RefMeta get_ref_meta(const Db *db, uint32_t rid) {
    const uint8_t *p = db->map + db->meta_off + (size_t)rid * 24;
    RefMeta m;
    m.id_off = get_u64(p);
    m.seq_off = get_u64(p + 8);
    m.id_len = get_u32(p + 16);
    m.seq_len = get_u32(p + 20);
    return m;
}

static uint64_t load_le(const uint8_t *p, unsigned n) {
    uint64_t v = 0;
    for (unsigned i = 0; i < n; i++) v |= (uint64_t)p[i] << (8 * i);
    return v;
}

static void db_seed_entry(const Db *db, size_t i, size_t pref, uint64_t *key,
                          uint32_t *rid, uint32_t *pos) {
    const uint8_t *p = db->map + db->seeds_off + i * db->entry_bytes;
    unsigned lo_n = db->entry_bytes < 8 ? db->entry_bytes : 8;
    uint64_t lo = load_le(p, lo_n);
    uint64_t hi = db->entry_bytes > 8 ? load_le(p + 8, db->entry_bytes - 8) : 0;
    uint64_t suffix = entry_field(lo, hi, 0, db->suffix_bits);
    *rid = (uint32_t)entry_field(lo, hi, db->suffix_bits, db->rid_bits);
    *pos = (uint32_t)entry_field(lo, hi, db->suffix_bits + db->rid_bits,
                                 db->pos_bits);
    *key = ((uint64_t)pref << db->suffix_bits) | suffix;
}

static void put_entry_bits(uint8_t *out, unsigned *off, uint64_t val,
                           unsigned nbits) {
    while (nbits > 0) {
        unsigned bo = *off % 8;
        unsigned take = nbits < 8 - bo ? nbits : 8 - bo;
        uint64_t mask = take >= 64 ? UINT64_MAX : ((1ULL << take) - 1);
        out[*off / 8] |= (uint8_t)((val & mask) << bo);
        val >>= take;
        *off += take;
        nbits -= take;
    }
}

static uint64_t pack_symbol(uint8_t b, SlushAlphabet alpha) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) {
        switch (b) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': case 'U': return 3;
            default: return 4; /* any other IUPAC/ambiguous -> N */
        }
    }
    if (b >= 'A' && b <= 'Z') return (uint64_t)(b - 'A');
    return 26; /* '*' (and anything unexpected) */
}

static unsigned varint_bytes(uint64_t v) {
    unsigned n = 1;
    while (v >= 0x80) { v >>= 7; n++; }
    return n;
}

static uint8_t *put_varint(uint8_t *p, uint64_t v) {
    while (v >= 0x80) {
        *p++ = (uint8_t)((v & 0x7F) | 0x80);
        v >>= 7;
    }
    *p++ = (uint8_t)v;
    return p;
}

static const uint8_t *get_varint(const uint8_t *p, uint64_t *out) {
    uint64_t v = 0;
    unsigned shift = 0;
    for (;;) {
        uint8_t b = *p++;
        v |= (uint64_t)(b & 0x7F) << shift;
        if (!(b & 0x80) || shift >= 63) break;
        shift += 7;
    }
    *out = v;
    return p;
}

static size_t pack_fixed(const uint8_t *norm, size_t len, SlushAlphabet alpha,
                         unsigned bits, uint8_t *out) {
    uint64_t buf = 0;
    int filled = 0;
    size_t o = 0;
    for (size_t i = 0; i < len; i++) {
        buf |= pack_symbol(norm[i], alpha) << filled;
        filled += (int)bits;
        if (filled >= 8) {
            out[o++] = (uint8_t)buf;
            buf >>= 8;
            filled -= 8;
        }
    }
    if (filled) out[o++] = (uint8_t)buf;
    return o;
}

static void unpack_fixed(const uint8_t *packed, size_t len, SlushAlphabet alpha,
                         unsigned bits, uint8_t *out) {
    uint64_t buf = 0;
    int avail = 0;
    size_t pi = 0;
    uint64_t mask = (1ULL << bits) - 1;
    for (size_t i = 0; i < len; i++) {
        while (avail < (int)bits) {
            buf |= (uint64_t)packed[pi++] << avail;
            avail += 8;
        }
        uint64_t sym = buf & mask;
        buf >>= bits;
        avail -= (int)bits;
        if (alpha == SLUSH_ALPHA_NUCLEOTIDE)
            out[i] = sym < 5 ? (uint8_t)"ACGTN"[sym] : (uint8_t)'N';
        else
            out[i] = sym < 26 ? (uint8_t)('A' + sym)
                              : sym == 26 ? (uint8_t)'*' : (uint8_t)'A';
    }
}

/* Nucleotide record encoding: 2 bits/base for ACGT plus a sparse
 * delta-encoded list of ambiguous positions (stored as N). Layout:
 *   byte 0: exception count (0..253), or 254 = count varint follows,
 *           or 255 = dense fallback (3 bits/base ACGTN follows)
 *   body:   ceil(2*len/8) bytes, 2 bits/base LSB-first (A=0 C=1 G=2 T=3)
 *   excs:   varint(delta) per exception, delta = pos - prev_pos - 1
 *           with prev_pos starting at -1; exceptions are strictly
 *           increasing positions that decode as N.
 * Pure-ACGT sequences therefore store at 2 bits/base plus one header
 * byte; dense-N records fall back to 3 bits/base when that is smaller. */
static uint8_t *pack_seq_nt(const uint8_t *norm, size_t len, size_t *out_len) {
    size_t count = 0, exc_bytes = 0;
    int64_t prev = -1;
    for (size_t i = 0; i < len; i++) {
        if (pack_symbol(norm[i], SLUSH_ALPHA_NUCLEOTIDE) > 3) {
            uint64_t delta = (uint64_t)((int64_t)i - prev - 1);
            exc_bytes += varint_bytes(delta);
            prev = (int64_t)i;
            count++;
        }
    }
    const size_t base2 = (len * 2 + 7) / 8;
    const size_t base3 = (len * 3 + 7) / 8;
    const size_t count_var = count < 254 ? 0 : varint_bytes(count);
    const size_t size2 = 1 + count_var + base2 + exc_bytes;
    const size_t size3 = 1 + base3;
    if (size2 > size3) {
        uint8_t *out = xcalloc(size3 ? size3 : 1, 1);
        out[0] = 255;
        size_t got = pack_fixed(norm, len, SLUSH_ALPHA_NUCLEOTIDE, 3, out + 1);
        *out_len = 1 + got;
        return out;
    }
    uint8_t *out = xcalloc(size2 ? size2 : 1, 1);
    uint8_t *p = out;
    *p++ = count < 254 ? (uint8_t)count : 254;
    if (count >= 254) p = put_varint(p, count);
    uint8_t *body = p;
    p = body + base2;
    uint64_t buf = 0;
    int filled = 0;
    size_t o = 0;
    prev = -1;
    for (size_t i = 0; i < len; i++) {
        uint64_t sym = pack_symbol(norm[i], SLUSH_ALPHA_NUCLEOTIDE);
        if (sym > 3) {
            sym = 0;
            uint64_t delta = (uint64_t)((int64_t)i - prev - 1);
            p = put_varint(p, delta);
            prev = (int64_t)i;
        }
        buf |= sym << filled;
        filled += 2;
        if (filled >= 8) {
            body[o++] = (uint8_t)buf;
            buf >>= 8;
            filled -= 8;
        }
    }
    if (filled) body[o++] = (uint8_t)buf;
    *out_len = (size_t)(p - out);
    return out;
}

static uint8_t *pack_seq(const uint8_t *norm, size_t len, SlushAlphabet alpha,
                         unsigned bits, size_t *out_len) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) return pack_seq_nt(norm, len, out_len);
    size_t bytes = (len * (size_t)bits + 7) / 8;
    uint8_t *out = xcalloc(bytes ? bytes : 1, 1);
    *out_len = pack_fixed(norm, len, alpha, bits, out);
    return out;
}

static void unpack_seq_nt(const uint8_t *packed, size_t len, uint8_t *out) {
    uint8_t mode = packed[0];
    const uint8_t *p = packed + 1;
    if (mode == 255) {
        unpack_fixed(p, len, SLUSH_ALPHA_NUCLEOTIDE, 3, out);
        return;
    }
    uint64_t count = mode;
    if (mode == 254) p = get_varint(p, &count);
    const uint8_t *body = p;
    uint64_t buf = 0;
    int avail = 0;
    size_t pi = 0;
    for (size_t i = 0; i < len; i++) {
        while (avail < 2) {
            buf |= (uint64_t)body[pi++] << avail;
            avail += 8;
        }
        out[i] = (uint8_t)"ACGT"[buf & 3];
        buf >>= 2;
        avail -= 2;
    }
    const uint8_t *ep = body + (len * 2 + 7) / 8;
    int64_t prev = -1;
    for (uint64_t e = 0; e < count; e++) {
        uint64_t delta = 0;
        ep = get_varint(ep, &delta);
        int64_t pos = prev + 1 + (int64_t)delta;
        if (pos >= 0 && (size_t)pos < len) out[pos] = (uint8_t)'N';
        prev = pos;
    }
}

static void unpack_seq(const uint8_t *packed, size_t len, SlushAlphabet alpha,
                       unsigned bits, uint8_t *out) {
    if (alpha == SLUSH_ALPHA_NUCLEOTIDE) {
        unpack_seq_nt(packed, len, out);
        return;
    }
    unpack_fixed(packed, len, alpha, bits, out);
}

/* Unlinked temp file on the output filesystem (never /tmp, which may
 * be a small tmpfs), for meta/ids spools and seed partitions. */
static FILE *temp_spool(const char *output, size_t bufsize) {
    const char *suffix = ".createdbXXXXXX";
    size_t n = strlen(output), m = strlen(suffix);
    char *tmpl = xmalloc(n + m + 1);
    memcpy(tmpl, output, n);
    memcpy(tmpl + n, suffix, m + 1);
    int fd = mkstemp(tmpl);
    if (fd < 0) slush_die("cannot create temp spool next to %s", output);
    unlink(tmpl);
    XFREE(tmpl);
    FILE *f = fdopen(fd, "w+b");
    if (f == NULL) slush_die("cannot open temp spool for %s", output);
    if (bufsize) setvbuf(f, NULL, _IOFBF, bufsize);
    return f;
}

typedef struct { uint64_t key; uint32_t rid; uint32_t pos; } SortSeed;

/* Stable LSD radix sort by key. Entries arrive in (rid,pos) order, so
 * stability yields the required (key,rid,pos) total order. */
static void radix_sort_seeds(SortSeed *a, size_t n, int key_bytes) {
    if (n < 2) return;
    SortSeed *tmp = xmalloc(n * sizeof(SortSeed));
    SortSeed *src = a, *dst = tmp;
    for (int pass = 0; pass < key_bytes; pass++) {
        size_t count[256] = {0};
        unsigned shift = (unsigned)pass * 8;
        for (size_t i = 0; i < n; i++) count[(src[i].key >> shift) & 0xFF]++;
        size_t sum = 0;
        for (int b = 0; b < 256; b++) {
            size_t c = count[b];
            count[b] = sum;
            sum += c;
        }
        for (size_t i = 0; i < n; i++) {
            size_t slot = (src[i].key >> shift) & 0xFF;
            dst[count[slot]++] = src[i];
        }
        SortSeed *t = src; src = dst; dst = t;
    }
    if (src != a) memcpy(a, src, n * sizeof(SortSeed));
    XFREE(tmp);
}

static void copy_spool(FILE *in, FILE *out, const char *what) {
    uint8_t *buf = xmalloc(1 << 20);
    size_t got;
    while ((got = fread(buf, 1, 1 << 20, in)) > 0) {
        if (fwrite(buf, 1, got, out) != got)
            slush_die("write failed copying %s spool", what);
    }
    XFREE(buf);
}

#define DB_PARTITIONS 256u
#define DB_PART_BYTES (256u << 10)
#define DB_BATCH_RECORDS 8192u
#define DB_BATCH_BYTES (32u << 20)
#define DB_STOP_CAP 256u

enum { DBREC_INVALID = 0, DBREC_SHORT = 1, DBREC_KEEP = 2 };

typedef struct {
    char *name;
    uint8_t *seq;
    size_t seq_len;
} DbInput;

typedef struct {
    int status;
    char *id;
    size_t id_len;
    uint8_t *packed;
    size_t packed_len;
    uint32_t seq_len;
    SeedEmit *emits;
    size_t nemits;
} DbResult;

typedef struct {
    DbInput *inputs;
    DbResult *results;
    size_t n;
    const DbParams *params;
    const SlushSketchParams *sp;
    SlushHeaderFormat header_format;
    size_t minlen;
    SlushAlphabet alpha;
    unsigned pack_bits;
    size_t chunk_records;
    size_t nchunks;
    atomic_size_t next_chunk;
} DbCreateCtx;

static void *db_create_worker_main(void *arg) {
    DbCreateCtx *ctx = arg;
    for (;;) {
        size_t chunk = atomic_fetch_add_explicit(&ctx->next_chunk, 1,
                                                  memory_order_relaxed);
        if (chunk >= ctx->nchunks) break;
        size_t begin = chunk * ctx->chunk_records;
        if (begin >= ctx->n) break;
        size_t end = begin + ctx->chunk_records;
        if (end > ctx->n) end = ctx->n;
        for (size_t i = begin; i < end; i++) {
            const DbInput *in = &ctx->inputs[i];
            DbResult *r = &ctx->results[i];
            memset(r, 0, sizeof(*r));
            size_t epos = 0, nlen = 0;
            uint8_t *norm = slush_normalize(in->seq, in->seq_len, ctx->sp,
                                            &nlen, &epos);
            if (norm == NULL) { r->status = DBREC_INVALID; continue; }
            if (nlen < ctx->minlen) {
                XFREE(norm);
                r->status = DBREC_SHORT;
                continue;
            }
            if (nlen > UINT32_MAX) { /* u32 len/pos fields in v4 */
                XFREE(norm);
                r->status = DBREC_INVALID;
                continue;
            }
            r->id = db_id(in->name, ctx->header_format);
            r->id_len = strlen(r->id);
            r->packed = pack_seq(norm, nlen, ctx->alpha, ctx->pack_bits,
                                 &r->packed_len);
            r->nemits = minimizer_emits(norm, nlen, ctx->params, &r->emits);
            r->seq_len = (uint32_t)nlen;
            r->status = DBREC_KEEP;
            XFREE(norm);
        }
    }
    return NULL;
}

typedef struct {
    FILE *f;
    uint8_t *buf;
    size_t len;
} SeedPartition;

int slush_cmd_createdb(const SlushConfig *cfg) {
    if (cfg->input == NULL || cfg->output == NULL) slush_die("createdb requires INPUT and OUTPUT");
    DbParams p;
    resolve_db_params(cfg, &p);
    SlushSketchParams sp;
    if (slush_sp_new(&sp, p.k, 256, p.alphabet, p.canonical) != 0)
        slush_die("invalid db sketch parameters");
    int key_bits = 64;
    const int code_mode = db_code_mode(&p, &key_bits);
    const unsigned temp_entry_bytes = code_mode ? 12 : 16;
    const unsigned pack_bits = db_pack_bits(p.alphabet);
    size_t nworkers = (size_t)slush_resolve_threads(cfg);
    if (nworkers == 0) nworkers = 1;

    FILE *out = fopen(cfg->output, "wb+");
    if (out == NULL) slush_die("cannot create %s", cfg->output);
    setvbuf(out, NULL, _IOFBF, 1 << 20);
    {
        uint8_t zerohdr[DB_HEADER] = {0};
        if (fwrite(zerohdr, 1, DB_HEADER, out) != DB_HEADER)
            slush_die("write failed");
    }
    FILE *meta_spool = temp_spool(cfg->output, 1 << 18);
    FILE *ids_spool = temp_spool(cfg->output, 1 << 18);
    SeedPartition *parts = xcalloc(DB_PARTITIONS, sizeof(SeedPartition));
    for (size_t i = 0; i < DB_PARTITIONS; i++)
        parts[i].f = temp_spool(cfg->output, 1 << 16);

    uint64_t seqs_bytes = 0, ids_bytes = 0, nrefs = 0, total_seeds = 0, max_pos = 0;
    uint8_t *meta_buf = xmalloc(1 << 20);
    size_t meta_len = 0;

    gzFile fp = gzopen(cfg->input, "rb");
    if (fp == NULL) slush_die("cannot open %s", cfg->input);
    kseq_t *ks = kseq_init(fp);
    DbInput *inputs = xmalloc(DB_BATCH_RECORDS * sizeof(DbInput));
    DbResult *results = xmalloc(DB_BATCH_RECORDS * sizeof(DbResult));
    pthread_t *tids = xmalloc(nworkers * sizeof(pthread_t));
    DbCreateCtx ctx;
    ctx.inputs = inputs;
    ctx.results = results;
    ctx.params = &p;
    ctx.sp = &sp;
    ctx.header_format = cfg->header_format;
    ctx.minlen = cfg->min_len;
    ctx.alpha = p.alphabet;
    ctx.pack_bits = pack_bits;
    atomic_init(&ctx.next_chunk, 0);

    LOG("createdb: reading %s with %zu threads", cfg->input, nworkers);
    int rc = 0;
    for (;;) {
        size_t nb = 0, batch_bytes = 0;
        while (nb < DB_BATCH_RECORDS && batch_bytes < DB_BATCH_BYTES) {
            int r = kseq_read(ks);
            if (r < -1) { rc = r; break; }
            if (r < 0) break;
            DbInput *in = &inputs[nb];
            memset(in, 0, sizeof(*in));
            in->name = xstrdup(ks->name.s ? ks->name.s : "");
            in->seq_len = (size_t)ks->seq.l;
            in->seq = xmalloc(in->seq_len ? in->seq_len : 1);
            if (in->seq_len) memcpy(in->seq, ks->seq.s, in->seq_len);
            nb++;
            batch_bytes += in->seq_len;
        }
        if (nb == 0) break;

        ctx.n = nb;
        size_t target_chunks = nworkers * 4;
        if (target_chunks == 0) target_chunks = 1;
        ctx.chunk_records = (nb + target_chunks - 1) / target_chunks;
        if (ctx.chunk_records == 0) ctx.chunk_records = 1;
        ctx.nchunks = (nb + ctx.chunk_records - 1) / ctx.chunk_records;
        atomic_store_explicit(&ctx.next_chunk, 0, memory_order_relaxed);
        size_t nt = nworkers;
        if (nt > ctx.nchunks) nt = ctx.nchunks;
        if (nt == 0) nt = 1;
        for (size_t i = 0; i < nt; i++) {
            if (pthread_create(&tids[i], NULL, db_create_worker_main, &ctx) != 0)
                slush_die("pthread_create failed");
        }
        for (size_t i = 0; i < nt; i++) pthread_join(tids[i], NULL);

        for (size_t i = 0; i < nb; i++) {
            DbInput *in = &inputs[i];
            DbResult *r = &results[i];
            if (r->status == DBREC_KEEP) {
                if (nrefs > UINT32_MAX)
                    slush_die("too many references for u32 ref ids");
                uint32_t rid = (uint32_t)nrefs;
                if (r->packed_len &&
                    fwrite(r->packed, 1, r->packed_len, out) != r->packed_len)
                    slush_die("write failed");
                uint64_t seq_off = seqs_bytes;
                seqs_bytes += r->packed_len;
                uint64_t id_off = ids_bytes;
                if (r->id_len &&
                    fwrite(r->id, 1, r->id_len, ids_spool) != r->id_len)
                    slush_die("write failed");
                ids_bytes += r->id_len;
                if (meta_len + 24 > (1 << 20)) {
                    if (fwrite(meta_buf, 1, meta_len, meta_spool) != meta_len)
                        slush_die("write failed");
                    meta_len = 0;
                }
                store64le(meta_buf + meta_len, id_off);
                store64le(meta_buf + meta_len + 8, seq_off);
                store32le(meta_buf + meta_len + 16, (uint32_t)r->id_len);
                store32le(meta_buf + meta_len + 20, r->seq_len);
                meta_len += 24;
                if (r->nemits && r->emits[r->nemits - 1].pos > max_pos)
                    max_pos = r->emits[r->nemits - 1].pos; /* emits are pos-ordered */
                for (size_t e = 0; e < r->nemits; e++) {
                    uint64_t sk = db_seed_sortkey(&r->emits[e], code_mode);
                    unsigned part = db_seed_partition(sk, code_mode, key_bits);
                    SeedPartition *spart = &parts[part];
                    if (spart->buf == NULL)
                        spart->buf = xmalloc(DB_PART_BYTES);
                    if (spart->len + temp_entry_bytes > DB_PART_BYTES) {
                        if (fwrite(spart->buf, 1, spart->len, spart->f) != spart->len)
                            slush_die("write failed");
                        spart->len = 0;
                    }
                    uint8_t *slot = spart->buf + spart->len;
                    if (code_mode) {
                        store32le(slot, (uint32_t)sk);
                        store32le(slot + 4, rid);
                        store32le(slot + 8, r->emits[e].pos);
                    } else {
                        store64le(slot, sk);
                        store32le(slot + 8, rid);
                        store32le(slot + 12, r->emits[e].pos);
                    }
                    spart->len += temp_entry_bytes;
                    total_seeds++;
                }
                nrefs++;
            }
            XFREE(r->id);
            XFREE(r->packed);
            XFREE(r->emits);
            memset(r, 0, sizeof(*r));
            XFREE(in->name);
            XFREE(in->seq);
            memset(in, 0, sizeof(*in));
        }
    }
    kseq_destroy(ks);
    gzclose(fp);
    if (rc < -1) slush_warn("error reading %s", cfg->input);
    XFREE(inputs);
    XFREE(results);
    XFREE(tids);
    for (size_t i = 0; i < DB_PARTITIONS; i++) {
        if (parts[i].len &&
            fwrite(parts[i].buf, 1, parts[i].len, parts[i].f) != parts[i].len)
            slush_die("write failed");
        XFREE(parts[i].buf);
    }
    if (meta_len &&
        fwrite(meta_buf, 1, meta_len, meta_spool) != meta_len)
        slush_die("write failed");
    XFREE(meta_buf);
    if (fflush(meta_spool) != 0 || fflush(ids_spool) != 0)
        slush_die("write failed");

    /* Bucket count from the pre-filter seed volume (~512 entries per
     * bucket, clamped to 24 bits and to the key width in code mode). */
    unsigned bits_cap = 24;
    if (code_mode && (unsigned)key_bits < bits_cap)
        bits_cap = (unsigned)key_bits;
    unsigned db_bits = 12;
    if (db_bits > bits_cap) db_bits = bits_cap;
    while (db_bits < bits_cap &&
           (((uint64_t)1 << db_bits) * 512ULL) < total_seeds)
        db_bits++;
    size_t nbuckets = (size_t)1 << db_bits;
    uint64_t *buckets = xcalloc(nbuckets + 1, sizeof(uint64_t));
    /* Final entry widths: bucket prefix bits are implicit in bucket
     * membership, so entries store only the key suffix plus width-fit
     * rid/pos fields. Byte-aligned per entry (entry_bytes). */
    const unsigned suffix_bits = code_mode
        ? (db_bits < (unsigned)key_bits ? (unsigned)key_bits - db_bits : 0)
        : 64 - db_bits;
    const unsigned rid_bits = nrefs > 1
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)(nrefs - 1))) : 0;
    const unsigned pos_bits = max_pos
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)max_pos)) : 0;
    unsigned entry_bits = suffix_bits + rid_bits + pos_bits;
    if (entry_bits == 0) entry_bits = 1;
    const unsigned entry_bytes = (entry_bits + 7) / 8;

    const uint64_t seqs_off = DB_HEADER;
    const uint64_t seeds_off = seqs_off + seqs_bytes;
    uint64_t final_seeds = 0;
    uint8_t *outbuf = xmalloc(1 << 20);
    size_t outlen = 0;
    uint8_t *rawbuf = xmalloc(65536u * 16u);
    for (size_t pi = 0; pi < DB_PARTITIONS; pi++) {
        FILE *pf = parts[pi].f;
        if (fseek(pf, 0, SEEK_END) != 0) slush_die("seed spool seek failed");
        long fszl = ftell(pf);
        if (fszl < 0) slush_die("seed spool size failed");
        size_t fsize = (size_t)fszl;
        if (fsize % temp_entry_bytes != 0) slush_die("seed spool corrupt");
        size_t nent = fsize / temp_entry_bytes;
        if (nent > 0) {
            SortSeed *a = xmalloc(nent * sizeof(SortSeed));
            rewind(pf);
            size_t done = 0;
            while (done < nent) {
                size_t chunk = nent - done;
                if (chunk > 65536) chunk = 65536;
                if (fread(rawbuf, temp_entry_bytes, chunk, pf) != chunk)
                    slush_die("seed spool read failed");
                for (size_t t = 0; t < chunk; t++) {
                    const uint8_t *q = rawbuf + t * temp_entry_bytes;
                    SortSeed *e = &a[done + t];
                    if (code_mode) {
                        e->key = get_u32(q);
                        e->rid = get_u32(q + 4);
                        e->pos = get_u32(q + 8);
                    } else {
                        e->key = get_u64(q);
                        e->rid = get_u32(q + 8);
                        e->pos = get_u32(q + 12);
                    }
                }
                done += chunk;
            }
            radix_sort_seeds(a, nent, code_mode ? 4 : 8);
            /* Cap stop-seeds at DB_STOP_CAP evenly sampled occurrences
             * per key (dropping the key entirely, as v1 did, loses all
             * signal for conserved k-mers at large scale; sampling
             * keeps the search hit volume bounded). */
            size_t i = 0;
            while (i < nent) {
                size_t j = i + 1;
                while (j < nent && a[j].key == a[i].key) j++;
                size_t run = j - i;
                size_t keepn = run <= DB_STOP_CAP ? run : DB_STOP_CAP;
                for (size_t t = 0; t < keepn; t++) {
                    size_t idx = run <= DB_STOP_CAP
                        ? i + t
                        : i + (size_t)(((uint64_t)t * run) / DB_STOP_CAP);
                    SortSeed *e = &a[idx];
                    if (outlen + entry_bytes > (1 << 20)) {
                        if (fwrite(outbuf, 1, outlen, out) != outlen)
                            slush_die("write failed");
                        outlen = 0;
                    }
                    uint8_t *slot = outbuf + outlen;
                    {
                        uint8_t eb[16] = {0};
                        unsigned eoff = 0;
                        uint64_t suffix = suffix_bits >= 64 ? e->key
                            : e->key & ((1ULL << suffix_bits) - 1);
                        put_entry_bits(eb, &eoff, suffix, suffix_bits);
                        put_entry_bits(eb, &eoff, e->rid, rid_bits);
                        put_entry_bits(eb, &eoff, e->pos, pos_bits);
                        memcpy(slot, eb, entry_bytes);
                    }
                    outlen += entry_bytes;
                    buckets[db_seed_prefix(e->key, code_mode, key_bits, db_bits)]++;
                    final_seeds++;
                }
                i = j;
            }
            XFREE(a);
        }
        fclose(pf);
        parts[pi].f = NULL;
    }
    if (outlen && fwrite(outbuf, 1, outlen, out) != outlen)
        slush_die("write failed");
    XFREE(outbuf);
    XFREE(rawbuf);
    XFREE(parts);
    if (final_seeds != total_seeds)
        LOG("createdb: capped stop-seeds at %u/key (%llu -> %llu seeds)",
            DB_STOP_CAP, (unsigned long long)total_seeds,
            (unsigned long long)final_seeds);

    const uint64_t buckets_off = seeds_off + final_seeds * entry_bytes;
    {
        uint64_t running = 0;
        for (size_t i = 0; i < nbuckets; i++) {
            uint64_t c = buckets[i];
            buckets[i] = running;
            running += c;
        }
        buckets[nbuckets] = running;
    }
    {
        uint8_t *bb = xmalloc(1 << 20);
        size_t bl = 0;
        for (size_t i = 0; i <= nbuckets; i++) {
            if (bl + 8 > (1 << 20)) {
                if (fwrite(bb, 1, bl, out) != bl) slush_die("write failed");
                bl = 0;
            }
            store64le(bb + bl, buckets[i]);
            bl += 8;
        }
        if (bl && fwrite(bb, 1, bl, out) != bl) slush_die("write failed");
        XFREE(bb);
    }
    XFREE(buckets);
    const uint64_t meta_off = buckets_off + (uint64_t)(nbuckets + 1) * 8;
    rewind(meta_spool);
    copy_spool(meta_spool, out, "meta");
    fclose(meta_spool);
    const uint64_t ids_off = meta_off + nrefs * 24;
    rewind(ids_spool);
    copy_spool(ids_spool, out, "ids");
    fclose(ids_spool);
    const uint64_t total = ids_off + ids_bytes;

    {
        uint8_t hdr[DB_HEADER] = {0};
        memcpy(hdr, DB_MAGIC, 8);
        store32le(hdr + 8, DB_VERSION);
        store32le(hdr + 12, (uint32_t)p.alphabet);
        store32le(hdr + 16, (uint32_t)p.k);
        store32le(hdr + 20, (uint32_t)p.w);
        store32le(hdr + 24, (uint32_t)p.canonical);
        store32le(hdr + 28, db_bits);
        store32le(hdr + 32, pack_bits);
        store32le(hdr + 36, entry_bytes);
        store32le(hdr + 40, (uint32_t)key_bits);
        store32le(hdr + 44, code_mode ? 1 : 0);
        store64le(hdr + 48, nrefs);
        store64le(hdr + 56, final_seeds);
        store64le(hdr + 64, seqs_off);
        store64le(hdr + 72, seeds_off);
        store64le(hdr + 80, buckets_off);
        store64le(hdr + 88, meta_off);
        store64le(hdr + 96, ids_off);
        store64le(hdr + 104, total);
        store32le(hdr + 112, entry_bits);
        store32le(hdr + 116, rid_bits);
        store32le(hdr + 120, pos_bits);
        store32le(hdr + 124, suffix_bits);
        if (fseek(out, 0, SEEK_SET) != 0) slush_die("header seek failed");
        if (fwrite(hdr, 1, DB_HEADER, out) != DB_HEADER)
            slush_die("write failed");
    }
    fclose(out);
    LOG("createdb: %llu refs, %llu seeds -> %s",
        (unsigned long long)nrefs, (unsigned long long)final_seeds, cfg->output);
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
        slush_die("%s is not a .slshdb v4 database (re-create it with createdb)", path);
    db->p.alphabet = (SlushAlphabet)get_u32(db->map + 12);
    db->p.k = (int)get_u32(db->map + 16);
    db->p.w = (int)get_u32(db->map + 20);
    db->p.canonical = (int)get_u32(db->map + 24);
    db->bucket_bits = get_u32(db->map + 28);
    db->pack_bits = get_u32(db->map + 32);
    db->entry_bytes = get_u32(db->map + 36);
    db->key_bits = (int)get_u32(db->map + 40);
    db->code_mode = (int)get_u32(db->map + 44);
    db->nrefs = get_u64(db->map + 48);
    db->nseeds = get_u64(db->map + 56);
    db->seqs_off = get_u64(db->map + 64);
    db->seeds_off = get_u64(db->map + 72);
    db->buckets_off = get_u64(db->map + 80);
    db->meta_off = get_u64(db->map + 88);
    db->ids_off = get_u64(db->map + 96);
    db->entry_bits = get_u32(db->map + 112);
    db->rid_bits = get_u32(db->map + 116);
    db->pos_bits = get_u32(db->map + 120);
    db->suffix_bits = get_u32(db->map + 124);
    {
        unsigned expected_suffix = db->code_mode
            ? (db->bucket_bits <= (unsigned)db->key_bits
                   ? (unsigned)db->key_bits - db->bucket_bits : 4294967295u)
            : (db->bucket_bits >= 1 && db->bucket_bits < 64
                   ? 64 - db->bucket_bits : 4294967295u);
        unsigned expected_pack = db->p.alphabet == SLUSH_ALPHA_NUCLEOTIDE ? 2u
                               : db->p.alphabet == SLUSH_ALPHA_PROTEIN ? 5u : 0u;
        if (db->p.alphabet != SLUSH_ALPHA_PROTEIN &&
            db->p.alphabet != SLUSH_ALPHA_NUCLEOTIDE)
            slush_die("%s has invalid alphabet", path);
        if (db->entry_bits == 0 || db->entry_bits > 128 ||
            db->entry_bytes != (db->entry_bits + 7) / 8 ||
            db->suffix_bits != expected_suffix ||
            db->entry_bits != db->suffix_bits + db->rid_bits + db->pos_bits ||
            db->pack_bits != expected_pack)
            slush_die("%s has invalid v4 entry/pack parameters", path);
    }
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
    RefMeta m = get_ref_meta(db, rid);
    /* Stored ids may be "id|accession" (pipe FASTA headers): split for
     * the hit_id/hit_accession columns like the .slsh search path. */
    const char *idp = (const char *)(db->map + db->ids_off + m.id_off);
    const char *bar = memchr(idp, '|', m.id_len);
    int id_part = bar ? (int)(bar - idp) : (int)m.id_len;
    const char *acc_part = bar ? bar + 1 : "";
    int acc_len = bar ? (int)(m.id_len - (size_t)id_part - 1) : 0;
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
    uint8_t *rbuf;       /* decoded packed reference cache (by rid) */
    size_t rbuf_cap;
    uint32_t rrid;
    int rvalid;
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
    SeedEmit *emits = NULL;
    size_t nq = minimizer_emits(norm, qlen, &db->p, &emits);
    size_t nhits_q = 0;
    for (size_t i = 0; i < nq; i++) {
        uint64_t lookup = db->code_mode ? (uint64_t)(uint32_t)emits[i].code
                                        : emits[i].hash;
        size_t pref = db_seed_prefix(lookup, db->code_mode, db->key_bits,
                                     w->bucket_bits);
        size_t lo = (size_t)get_u64(db->map + db->buckets_off + pref * 8);
        size_t hi = (size_t)get_u64(db->map + db->buckets_off + (pref + 1) * 8);
        for (size_t e = lo; e < hi; e++) {
            uint64_t skey;
            uint32_t srid, spos;
            db_seed_entry(db, e, pref, &skey, &srid, &spos);
            if (skey != lookup) continue;
            if (nhits_q == w->hits_cap) {
                w->hits_cap = w->hits_cap ? w->hits_cap * 2 : 4096;
                w->hits = xrealloc(w->hits, w->hits_cap * sizeof(Hit));
            }
            w->hits[nhits_q].rid = srid;
            w->hits[nhits_q].diag = (int32_t)emits[i].pos - (int32_t)spos;
            w->hits[nhits_q].qpos = emits[i].pos;
            w->hits[nhits_q].tpos = spos;
            nhits_q++;
        }
    }
    XFREE(emits);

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
        RefMeta m = get_ref_meta(db, rid);
        if (!w->rvalid || w->rrid != rid) {
            if ((size_t)m.seq_len > w->rbuf_cap) {
                w->rbuf = xrealloc(w->rbuf, m.seq_len ? m.seq_len : 1);
                w->rbuf_cap = m.seq_len;
            }
            unpack_seq(db->map + db->seqs_off + m.seq_off, m.seq_len,
                       db->p.alphabet, db->pack_bits, w->rbuf);
            w->rrid = rid;
            w->rvalid = 1;
        }
        const uint8_t *rseq = w->rbuf;
        size_t rlen = m.seq_len;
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
        XFREE(workers[i].rbuf);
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
