/* .slshdb: positional-seed database (format v5).
 *
 * Layout (all little-endian, 128-byte header):
 *   header   magic "PLSHDB05", version, alphabet, k, w, canonical,
 *            bucket_bits, pack_bits, reserved(0), key_bits, code_mode,
 *            entry_bits, rid_bits, pos_bits, suffix_bits,
 *            nrefs, nseeds, section offsets (seqs, seeds, buckets, meta, ids)
 *   seqs     per-ref encoded normalized sequences (byte-aligned per
 *            record). Nucleotide: 2 bits/base for ACGT plus a sparse
 *            N-position list, with a per-record 3-bit ACGTN fallback
 *            for dense ambiguity (see pack_seq_nt). Protein: 5
 *            bits/residue.
 *   seeds    continuous LSB-first bitstream of nseeds entries (key
 *            suffix below the bucket prefix + rid_bits + pos_bits) with
 *            no per-entry padding: entry i starts at bit i*entry_bits.
 *            Sorted by (key,rid,pos); stop-seeds capped at 256 sampled
 *            occurrences per key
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

#define DB_MAGIC "PLSHDB05"
#define DB_VERSION 5u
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
 * code; protein: 5-bit-per-residue packing) is what .slshdb v5 stores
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
    /* Rolling nt k-mer state (canonical code + slush_mix64 hash). */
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
                        hash = slush_mix64(code);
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

/* Little-endian header/meta accessors are slush_rd32/slush_rd64 and
 * slush_wr32/slush_wr64 from util.h; header ids are slush_header_id. */

int slush_db_is_db_path(const char *path) {
    size_t n = strlen(path);
    return n > 7 && strcmp(path + n - 7, ".slshdb") == 0;
}

/* ---- v5 seed keys, packed sequences, streaming build ------------------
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
    m.id_off = slush_rd64(p);
    m.seq_off = slush_rd64(p + 8);
    m.id_len = slush_rd32(p + 16);
    m.seq_len = slush_rd32(p + 20);
    return m;
}

/* Entries form a continuous LSB-first bitstream (no per-entry
 * padding): entry i starts at bit i*entry_bits. Load the 128-bit
 * window covering the entry from its byte offset and shift it down;
 * words beyond what the entry needs are loaded only when the entry
 * actually spans them. The window read stays in-bounds because the
 * bucket table follows the seeds section (loader validates the
 * section layout against the mapped length). Bits beyond the entry
 * are masked off by entry_field. */
static inline void db_entry_words(const Db *db, size_t i, uint64_t *lo,
                                  uint64_t *hi) {
    size_t bitpos = i * (size_t)db->entry_bits;
    const uint8_t *p = db->map + db->seeds_off + (bitpos >> 3);
    unsigned bitoff = (unsigned)(bitpos & 7);
    uint64_t w0 = slush_rd64(p);
    uint64_t w1 = db->entry_bits + bitoff > 64 ? slush_rd64(p + 8) : 0;
    if (bitoff == 0) {
        *lo = w0;
        *hi = w1;
        return;
    }
    uint64_t w2 = db->entry_bits + bitoff > 128 ? slush_rd64(p + 16) : 0;
    *lo = (w0 >> bitoff) | (w1 << (64 - bitoff));
    *hi = (w1 >> bitoff) | (w2 << (64 - bitoff));
}

static inline uint64_t db_seed_key(const Db *db, size_t i, size_t pref) {
    uint64_t lo, hi;
    db_entry_words(db, i, &lo, &hi);
    uint64_t suffix = entry_field(lo, hi, 0, db->suffix_bits);
    return ((uint64_t)pref << db->suffix_bits) | suffix;
}

static inline void db_seed_entry(const Db *db, size_t i, size_t pref,
                                 uint64_t *key, uint32_t *rid, uint32_t *pos) {
    uint64_t lo, hi;
    db_entry_words(db, i, &lo, &hi);
    uint64_t suffix = entry_field(lo, hi, 0, db->suffix_bits);
    *rid = (uint32_t)entry_field(lo, hi, db->suffix_bits, db->rid_bits);
    *pos = (uint32_t)entry_field(lo, hi, db->suffix_bits + db->rid_bits,
                                 db->pos_bits);
    *key = ((uint64_t)pref << db->suffix_bits) | suffix;
}

/* Streaming writer for the seeds bitstream: appends LSB-first fields
 * across entry boundaries (no per-entry byte alignment) into a 1 MiB
 * buffer flushed straight to the output file, so sorted seeds stream
 * out in bounded memory. `bitbuf` holds <8 pending bits between
 * calls; `bytes` counts every byte emitted (flushed + buffered). */
typedef struct {
    FILE *out;
    uint8_t *buf;
    size_t len;
    uint64_t bitbuf;
    unsigned bitcnt;
    uint64_t bytes;
} SeedBitWriter;

static void seed_writer_flush(SeedBitWriter *w) {
    if (w->len && fwrite(w->buf, 1, w->len, w->out) != w->len)
        slush_die("write failed");
    w->len = 0;
}

static void seed_writer_put(SeedBitWriter *w, uint64_t val, unsigned nbits) {
    while (nbits > 0) {
        unsigned space = 8 - w->bitcnt;
        unsigned take = nbits < space ? nbits : space;
        uint64_t mask = take >= 64 ? UINT64_MAX : ((1ULL << take) - 1);
        w->bitbuf |= (val & mask) << w->bitcnt;
        w->bitcnt += take;
        val >>= take;
        nbits -= take;
        if (w->bitcnt == 8) {
            if (w->len == (1u << 20)) seed_writer_flush(w);
            w->buf[w->len++] = (uint8_t)w->bitbuf;
            w->bytes++;
            w->bitbuf = 0;
            w->bitcnt = 0;
        }
    }
}

static void seed_writer_finish(SeedBitWriter *w) {
    if (w->bitcnt > 0) {
        if (w->len == (1u << 20)) seed_writer_flush(w);
        w->buf[w->len++] = (uint8_t)w->bitbuf;
        w->bytes++;
        w->bitbuf = 0;
        w->bitcnt = 0;
    }
    seed_writer_flush(w);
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

static size_t pack_fixed(const uint8_t *norm, size_t len, SlushAlphabet alpha,
                         unsigned bits, uint8_t *out) {
    uint64_t buf = 0;
    int filled = 0;
    size_t o = 0;
    const uint64_t smask = (1ULL << bits) - 1;
    for (size_t i = 0; i < len; i++) {
        /* Mask to the field width: nt 2-bit packing maps ambiguous
         * symbols (4) to 0, matching the exception-list encoding. */
        buf |= (pack_symbol(norm[i], alpha) & smask) << filled;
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
            exc_bytes += slush_varint_bytes(delta);
            prev = (int64_t)i;
            count++;
        }
    }
    const size_t base2 = (len * 2 + 7) / 8;
    const size_t base3 = (len * 3 + 7) / 8;
    const size_t count_var = count < 254 ? 0 : slush_varint_bytes(count);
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
    if (count >= 254) p = slush_put_varint(p, count);
    uint8_t *body = p;
    /* Body is plain 2-bit packing (ambiguous -> 0 via the field mask
     * in pack_fixed); the exception deltas follow it. */
    (void)pack_fixed(norm, len, SLUSH_ALPHA_NUCLEOTIDE, 2, body);
    p = body + base2;
    prev = -1;
    for (size_t i = 0; i < len; i++) {
        if (pack_symbol(norm[i], SLUSH_ALPHA_NUCLEOTIDE) > 3) {
            uint64_t delta = (uint64_t)((int64_t)i - prev - 1);
            p = slush_put_varint(p, delta);
            prev = (int64_t)i;
        }
    }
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
    if (mode == 254) p = slush_get_varint(p, &count);
    const uint8_t *body = p;
    unpack_fixed(body, len, SLUSH_ALPHA_NUCLEOTIDE, 2, out);
    const uint8_t *ep = body + (len * 2 + 7) / 8;
    int64_t prev = -1;
    for (uint64_t e = 0; e < count; e++) {
        uint64_t delta = 0;
        ep = slush_get_varint(ep, &delta);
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
    char *tmpl = slush_strconcat(output, ".createdbXXXXXX");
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

/* Seed sorting uses slush_radix_sort (util.h): entries arrive in
 * (rid,pos) order, so stability yields (key,rid,pos). */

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
            if (nlen > UINT32_MAX) { /* u32 len/pos fields */
                XFREE(norm);
                r->status = DBREC_INVALID;
                continue;
            }
            r->id = slush_header_id(in->name, ctx->header_format);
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
    slush_status_start("records", "indexed", "rec");
    size_t seen = 0;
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
        for (size_t i = 0; i < nt; i++)
            slush_spawn(&tids[i], db_create_worker_main, &ctx);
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
                slush_wr64(meta_buf + meta_len, id_off);
                slush_wr64(meta_buf + meta_len + 8, seq_off);
                slush_wr32(meta_buf + meta_len + 16, (uint32_t)r->id_len);
                slush_wr32(meta_buf + meta_len + 20, r->seq_len);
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
                        slush_wr32(slot, (uint32_t)sk);
                        slush_wr32(slot + 4, rid);
                        slush_wr32(slot + 8, r->emits[e].pos);
                    } else {
                        slush_wr64(slot, sk);
                        slush_wr32(slot + 8, rid);
                        slush_wr32(slot + 12, r->emits[e].pos);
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
        seen += nb;
        slush_status(seen, nrefs);
    }
    slush_status_done(seen, nrefs);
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
     * rid/pos fields, packed back-to-back into one bitstream. */
    const unsigned suffix_bits = code_mode
        ? (db_bits < (unsigned)key_bits ? (unsigned)key_bits - db_bits : 0)
        : 64 - db_bits;
    const unsigned rid_bits = nrefs > 1
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)(nrefs - 1))) : 0;
    const unsigned pos_bits = max_pos
        ? (unsigned)(64 - __builtin_clzll((unsigned long long)max_pos)) : 0;
    unsigned entry_bits = suffix_bits + rid_bits + pos_bits;
    if (entry_bits == 0) entry_bits = 1;

    const uint64_t seqs_off = DB_HEADER;
    const uint64_t seeds_off = seqs_off + seqs_bytes;
    uint64_t final_seeds = 0;
    SeedBitWriter sw;
    memset(&sw, 0, sizeof(sw));
    sw.out = out;
    sw.buf = xmalloc(1 << 20);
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
                        e->key = slush_rd32(q);
                        e->rid = slush_rd32(q + 4);
                        e->pos = slush_rd32(q + 8);
                    } else {
                        e->key = slush_rd64(q);
                        e->rid = slush_rd32(q + 8);
                        e->pos = slush_rd32(q + 12);
                    }
                }
                done += chunk;
            }
            slush_radix_sort(a, nent, sizeof(SortSeed), code_mode ? 4 : 8);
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
                    {
                        uint64_t suffix = suffix_bits >= 64 ? e->key
                            : e->key & ((1ULL << suffix_bits) - 1);
                        seed_writer_put(&sw, suffix, suffix_bits);
                        seed_writer_put(&sw, e->rid, rid_bits);
                        seed_writer_put(&sw, e->pos, pos_bits);
                    }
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
    seed_writer_finish(&sw);
    XFREE(sw.buf);
    XFREE(rawbuf);
    XFREE(parts);
    if (final_seeds != total_seeds)
        LOG("createdb: capped stop-seeds at %u/key (%llu -> %llu seeds)",
            DB_STOP_CAP, (unsigned long long)total_seeds,
            (unsigned long long)final_seeds);

    const uint64_t seeds_bytes = (final_seeds * (uint64_t)entry_bits + 7) / 8;
    if (sw.bytes != seeds_bytes) slush_die("seed bitstream size mismatch");
    const uint64_t buckets_off = seeds_off + seeds_bytes;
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
            slush_wr64(bb + bl, buckets[i]);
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
        slush_wr32(hdr + 8, DB_VERSION);
        slush_wr32(hdr + 12, (uint32_t)p.alphabet);
        slush_wr32(hdr + 16, (uint32_t)p.k);
        slush_wr32(hdr + 20, (uint32_t)p.w);
        slush_wr32(hdr + 24, (uint32_t)p.canonical);
        slush_wr32(hdr + 28, db_bits);
        slush_wr32(hdr + 32, pack_bits);
        slush_wr32(hdr + 36, 0); /* reserved (was entry_bytes in v4) */
        slush_wr32(hdr + 40, (uint32_t)key_bits);
        slush_wr32(hdr + 44, code_mode ? 1 : 0);
        slush_wr64(hdr + 48, nrefs);
        slush_wr64(hdr + 56, final_seeds);
        slush_wr64(hdr + 64, seqs_off);
        slush_wr64(hdr + 72, seeds_off);
        slush_wr64(hdr + 80, buckets_off);
        slush_wr64(hdr + 88, meta_off);
        slush_wr64(hdr + 96, ids_off);
        slush_wr64(hdr + 104, total);
        slush_wr32(hdr + 112, entry_bits);
        slush_wr32(hdr + 116, rid_bits);
        slush_wr32(hdr + 120, pos_bits);
        slush_wr32(hdr + 124, suffix_bits);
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
        || slush_rd32(db->map + 8) != DB_VERSION)
        slush_die("%s is not a .slshdb v5 database (re-create it with createdb)", path);
    db->p.alphabet = (SlushAlphabet)slush_rd32(db->map + 12);
    db->p.k = (int)slush_rd32(db->map + 16);
    db->p.w = (int)slush_rd32(db->map + 20);
    db->p.canonical = (int)slush_rd32(db->map + 24);
    db->bucket_bits = slush_rd32(db->map + 28);
    db->pack_bits = slush_rd32(db->map + 32);
    /* hdr+36: reserved in v5 (entry_bytes in v4) */
    db->key_bits = (int)slush_rd32(db->map + 40);
    db->code_mode = (int)slush_rd32(db->map + 44);
    db->nrefs = slush_rd64(db->map + 48);
    db->nseeds = slush_rd64(db->map + 56);
    db->seqs_off = slush_rd64(db->map + 64);
    db->seeds_off = slush_rd64(db->map + 72);
    db->buckets_off = slush_rd64(db->map + 80);
    db->meta_off = slush_rd64(db->map + 88);
    db->ids_off = slush_rd64(db->map + 96);
    db->entry_bits = slush_rd32(db->map + 112);
    db->rid_bits = slush_rd32(db->map + 116);
    db->pos_bits = slush_rd32(db->map + 120);
    db->suffix_bits = slush_rd32(db->map + 124);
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
            slush_rd32(db->map + 36) != 0 ||
            db->suffix_bits != expected_suffix ||
            db->entry_bits != db->suffix_bits + db->rid_bits + db->pos_bits ||
            db->pack_bits != expected_pack)
            slush_die("%s has invalid v5 entry/pack parameters", path);
        /* The seed bitstream window reads below assume the sections
         * after seeds are present in the mapping, in order, with the
         * bucket table exactly (2^bucket_bits + 1) x u64 wide. */
        if (db->bucket_bits == 0 || db->bucket_bits > 24 ||
            db->nseeds > (UINT64_MAX - 7) / db->entry_bits)
            slush_die("%s has invalid v5 section layout", path);
        uint64_t seeds_bytes = (db->nseeds * (uint64_t)db->entry_bits + 7) / 8;
        uint64_t bucket_slots = ((uint64_t)1 << db->bucket_bits) + 1;
        if (db->seqs_off != DB_HEADER ||
            db->seeds_off < db->seqs_off ||
            db->buckets_off != db->seeds_off + seeds_bytes ||
            db->meta_off != db->buckets_off + bucket_slots * 8 ||
            db->ids_off != db->meta_off + db->nrefs * 24 ||
            db->ids_off > db->map_len)
            slush_die("%s has invalid v5 section layout", path);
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
static int cmp_hit(const void *a, const void *b) {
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
    double cov;   /* containment: coverage of the shorter sequence */
    double rank;  /* qcov * tcov * pident^2 (balanced coverage/identity) */
} DbHit;

/* Containment coverage: fraction of the shorter sequence aligned.
 * A long query containing a complete reference gene (contig -> CDS)
 * is judged on target coverage; a short query that is a fragment of a
 * longer reference (partial ORF/contig edge -> full CDS) is judged on
 * query coverage. Both are the same rule: cover the shorter side. */
static double db_containment(const SlushAlignment *a, size_t qlen, size_t rlen) {
    return qlen < rlen ? slush_aln_qcov(a, qlen) : slush_aln_tcov(a, rlen);
}

/* Ranking score within a containment tier. qcov*tcov*pident^2 equals
 * (matches / sqrt(qlen*rlen))^2 for ungapped alignments: alignment
 * span normalized by both sequence lengths and weighted by identity.
 * The product prevents a short decoy fully covered by one fragment of
 * a long query from outranking a balanced match, which single-side
 * containment alone does. */
static double db_rank_score(const SlushAlignment *a, size_t qlen, size_t rlen) {
    double pi = slush_aln_pident(a);
    return slush_aln_qcov(a, qlen) * slush_aln_tcov(a, rlen) * pi * pi;
}

static int cmp_dbhit(const void *a, const void *b) {
    /* Near-complete coverage of the shorter sequence (>=95%, whether
     * the query is contained in a longer ref or a full ref gene sits
     * in a contig) forms the top tier; partial local hits follow.
     * Within a tier rank by balanced coverage*identity, then identity
     * and alignment score. */
    const DbHit *x = a, *y = b;
    int fx = x->cov >= 95.0, fy = y->cov >= 95.0;
    if (fx != fy) return fx ? -1 : 1;
    if (x->rank != y->rank) return x->rank > y->rank ? -1 : 1;
    double px = slush_aln_pident(&x->aln), py = slush_aln_pident(&y->aln);
    if (px != py) return px > py ? -1 : 1;
    if (x->aln.score != y->aln.score) return x->aln.score > y->aln.score ? -1 : 1;
    return 0;
}

/* Two-tier hit classification shared by the gg2, extz and scalar
 * confirm paths: 'A' when >=80% of the reference is covered (full
 * gene), 'F' when either the reference >=40% is covered or, for a
 * query shorter than the reference, >=40% of the query is contained
 * (partial gene/ORF fragment). Minimum alignment length and identity
 * gate noise on tiny local overlaps. */
static char db_classify(double pi, double tc, double cov, double aln_len,
                        double gate) {
    if (pi + 1e-12 < gate) return 0;
    if (aln_len < 30.0) return 0;
    if (tc >= 80.0) return 'A';
    if (cov >= 40.0) return 'F';
    return 0;
}

/* Forward-strand remap: slice-local 1-based coords -> full coords. */
static void db_remap_fwd(SlushAlignment *a, size_t qs, size_t ts) {
    a->qstart += qs; a->qend += qs;
    a->sstart += ts; a->send += ts;
}

/* Reverse-strand remap: the query slice was reverse-complemented, so
 * query coords mirror within the slice (slice starts at qs, length
 * slice_len); target coords just shift by ts. */
static void db_remap_rc(SlushAlignment *a, size_t qs, size_t slice_len, size_t ts) {
    size_t q1 = a->qstart, q2 = a->qend;
    a->qstart = qs + (slice_len - q2 + 1);
    a->qend = qs + (slice_len - q1 + 1);
    a->sstart += ts;
    a->send += ts;
}

/* Clamped slice [lo-pad_lo, hi_excl+pad_hi) within [0, len). */
static void db_slice(size_t lo, size_t hi_excl, size_t pad_lo, size_t pad_hi,
                     size_t len, size_t *s, size_t *e) {
    *s = lo > pad_lo ? lo - pad_lo : 0;
    size_t e0 = hi_excl + pad_hi;
    *e = e0 < len ? e0 : len;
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
    char *buf;
    size_t len;
} DbOutChunk;

typedef struct {
    const Db *db;
    const SlushConfig *cfg;
    const DbQuery *batch;
    size_t nb, nchunks, chunk;
    _Atomic size_t next;
    DbOutChunk *out;
} DbBatch;

typedef struct {
    DbBatch *batch;
    int worker, nworkers;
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

static void db_process_query(DbWorker *w, FILE *out, const char *qid,
                             const uint8_t *norm, size_t qlen) {
    const Db *db = w->batch->db;
    const SlushConfig *cfg = w->batch->cfg;
    /* Identity gate default by alphabet: nt species-level hits sit at
     * >=95% identity, protein orthologs at ~90% nominal identity align
     * at ~91% pident — a uniform 90 gate cut half of aa90s (measured).
     * Explicit --min-pident always wins. */
    const double min_pident = cfg->min_pident >= 0 ? cfg->min_pident
        : (db->p.alphabet == SLUSH_ALPHA_PROTEIN ? 70.0 : 90.0);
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
                                     db->bucket_bits);
        size_t lo = (size_t)slush_rd64(db->map + db->buckets_off + pref * 8);
        size_t end = (size_t)slush_rd64(db->map + db->buckets_off + (pref + 1) * 8);
        /* Buckets hold ~500 entries sorted by full key; binary-search to
         * the first matching key instead of decoding the whole bucket for
         * every query minimizer (was ~85% of protein search CPU). */
        size_t bhi = end;
        while (lo < bhi) {
            size_t mid = lo + (bhi - lo) / 2;
            if (db_seed_key(db, mid, pref) < lookup) lo = mid + 1;
            else bhi = mid;
        }
        for (size_t e = lo; e < end; e++) {
            uint64_t skey;
            uint32_t srid, spos;
            db_seed_entry(db, e, pref, &skey, &srid, &spos);
            if (skey != lookup) break;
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
            qsort(w->hits, nhits_q, sizeof(Hit), cmp_hit);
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
    size_t n_pass = 0;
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
            size_t qs0, qe0, ts0, te0;
            db_slice(w->groups[g].q_lo, w->groups[g].q_hi + (size_t)db->p.k,
                     32, 32, qlen, &qs0, &qe0);
            db_slice(w->groups[g].t_lo, w->groups[g].t_hi + (size_t)db->p.k,
                     32, 32, rlen, &ts0, &te0);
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
                            aln.qstart += trim_q; aln.qend += trim_q;
                            db_remap_rc(&aln, qs0, qlen_s, ts0 + trim_t);
                            have = 1;
                        }
                    }
                    if (!have && slush_align_gg2_band(w->rcbuf, qlen_s, rseq + ts0, tlen_s,
                                                 db->p.alphabet, -1, &aln) == 1) {
                        db_remap_rc(&aln, qs0, qlen_s, ts0);
                        have = 1;
                    }
                } else if (slush_align_gg2_band(norm + qs0, qlen_s, rseq + ts0, te0 - ts0,
                                              db->p.alphabet,
                                              (int)(qlen_s > (te0 - ts0) ? qlen_s - (te0 - ts0)
                                                                          : (te0 - ts0) - qlen_s) + 128,
                                              &aln) == 1) {
                    db_remap_fwd(&aln, qs0, ts0);
                    have = 1;
                }
            }
            if (have) {
                double pi = slush_aln_pident(&aln);
                double tc = slush_aln_tcov(&aln, rlen);
                double cov = db_containment(&aln, qlen, rlen);
                /* Two-tier acceptance: the tight-slice global alignment
                 * can overextend into slice flanks (forced end gaps
                 * depress pident and inflate coverage), so it may only
                 * pass outright at high identity; borderline results
                 * go through the anchor-extension confirm below, which
                 * ends at the true alignment boundary. */
                double tight_gate = min_pident > 80.0 ? min_pident : 80.0;
                char status = db_classify(pi, tc, cov, (double)aln.aln_len, tight_gate);
                if (status != 0) {
                    /* Tight-slice underestimate: a passing containment
                     * here is a true pass (slice coverage <= full). */
                    passing[n_pass].status = status;
                    passing[n_pass].rid = rid;
                    passing[n_pass].aln = aln;
                    passing[n_pass].rlen = rlen;
                    passing[n_pass].cov = cov;
                    passing[n_pass].rank = db_rank_score(&aln, qlen, rlen);
                    n_pass++;
                    continue;
                }
                /* Borderline screen: high identity but slice coverage
                 * may underestimate (seed insets, indel-segmented
                 * diagonals) — confirm with the margin LOCAL path
                 * below. Clear failures skip the scalar work. */
                if (!(pi >= min_pident - 30.0 && cov >= 10.0))
                    continue;
            }
        }
        const size_t margin = 128 + (size_t)db->p.k;
        size_t qs, qe, ts, te;
        db_slice(w->groups[g].q_lo, w->groups[g].q_hi + (size_t)db->p.k,
                 margin, margin, qlen, &qs, &qe);
        db_slice(w->groups[g].t_lo, w->groups[g].t_hi + (size_t)db->p.k,
                 margin, margin, rlen, &ts, &te);
        if (qe <= qs || te <= ts) continue;
        /* Anchor-extension confirm (ksw2 extz2, SIMD): extends both
         * directions from the chain's anchor seed over the margin
         * slice. When extz2 produces an alignment its verdict is
         * trusted (pass or fail); the scalar LOCAL path below runs
         * only when extz2 is unavailable (non-SSE2 builds). */
        {
            SlushAlignment xaln;
            int have_ext = 0;
            size_t aq = w->groups[g].a_q - qs;
            size_t at = w->groups[g].a_t - ts;
            if (w->groups[g].anti) {
                size_t L = qe - qs;
                if (L > w->rc_cap) {
                    w->rcbuf = xrealloc(w->rcbuf, L);
                    w->rc_cap = L;
                }
                slush_revcomp(norm + qs, L, w->rcbuf);
                size_t aq_rc = L - aq - (size_t)db->p.k;
                if (slush_align_anchor_extend(w->rcbuf, L, rseq + ts, te - ts,
                                              db->p.alphabet, aq_rc, at,
                                              (size_t)db->p.k, 128, &xaln) == 1) {
                    db_remap_rc(&xaln, qs, L, ts);
                    have_ext = 1;
                }
            } else if (slush_align_anchor_extend(norm + qs, qe - qs,
                                                 rseq + ts, te - ts,
                                                 db->p.alphabet, aq, at,
                                                 (size_t)db->p.k, 128, &xaln) == 1) {
                db_remap_fwd(&xaln, qs, ts);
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
                double cov = db_containment(&xaln, qlen, rlen);
                char status = db_classify(pi, tc, cov, (double)xaln.aln_len, min_pident);
                if (status != 0) {
                    passing[n_pass].status = status;
                    passing[n_pass].rid = rid;
                    passing[n_pass].aln = xaln;
                    passing[n_pass].rlen = rlen;
                    passing[n_pass].cov = cov;
                    passing[n_pass].rank = db_rank_score(&xaln, qlen, rlen);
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
        if (slush_align(norm + qs, qe - qs, rseq + ts, te - ts,
                        db->p.alphabet, SLUSH_ALIGN_LOCAL, &aln) != 1)
            continue;
        db_remap_fwd(&aln, qs, ts);
        double pi = slush_aln_pident(&aln);
        double tc = slush_aln_tcov(&aln, rlen);
        double cov = db_containment(&aln, qlen, rlen);
        char status = db_classify(pi, tc, cov, (double)aln.aln_len, min_pident);
        if (status == 0) continue;
        passing[n_pass].status = status;
        passing[n_pass].rid = rid;
        passing[n_pass].aln = aln;
        passing[n_pass].rlen = rlen;
        passing[n_pass].cov = cov;
        passing[n_pass].rank = db_rank_score(&aln, qlen, rlen);
        n_pass++;
    }
    XFREE(started);
    w->cand_sum += n_started;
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

/* Small chunks pulled from a shared counter keep workers balanced when
 * query lengths vary widely (nucleotide contigs from 0.5 to 300 kb):
 * contiguous per-worker ranges left most threads idle behind one long
 * contig. Results are stored per chunk and concatenated in input order. */
#define DB_WORK_CHUNK 64u

static void *db_worker_main(void *arg) {
    DbWorker *w = arg;
    DbBatch *b = w->batch;
    slush_bind_worker(w->worker, w->nworkers);
    for (;;) {
        size_t c = atomic_fetch_add_explicit(&b->next, 1, memory_order_relaxed);
        if (c >= b->nchunks) break;
        size_t first = c * b->chunk;
        size_t last = first + b->chunk;
        if (last > b->nb) last = b->nb;
        char *buf = NULL;
        size_t len = 0;
        FILE *mem = open_memstream(&buf, &len);
        if (mem == NULL) slush_die("cannot create per-chunk output buffer");
        for (size_t i = first; i < last; i++) {
            const DbQuery *q = &b->batch[i];
            db_process_query(w, mem, q->qid, q->norm, q->qlen);
        }
        fflush(mem);
        fclose(mem);
        b->out[c].buf = buf;
        b->out[c].len = len;
    }
    slush_align_thread_cleanup();
    return NULL;
}

int slush_cmd_search_db(const SlushConfig *cfg) {
    Db db;
    db_load(&db, cfg->index);
    SlushSketchParams sp;
    if (slush_sp_new(&sp, db.p.k, 256, db.p.alphabet, db.p.canonical) != 0)
        slush_die("invalid db parameters in %s", cfg->index);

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
    size_t BATCH = slush_batch_size();
    DbQuery *batch = xmalloc(BATCH * sizeof(DbQuery));
    DbWorker *workers = xcalloc((size_t)nthreads, sizeof(DbWorker));
    pthread_t *tids = xmalloc((size_t)nthreads * sizeof(pthread_t));

    DbOutChunk *chunks = NULL;
    size_t chunks_cap = 0;
    DbBatch bstate;
    bstate.db = &db;
    bstate.cfg = cfg;
    bstate.chunk = DB_WORK_CHUNK;

    uint64_t nqueries = 0, nhits = 0, ncands = 0;
    slush_status_start("queries", "hits", "q");
    int rc;
    while ((rc = kseq_read(ks)) >= 0) {
        size_t nb = 0;
        do {
            size_t err_pos = 0, qlen = 0;
            uint8_t *norm = slush_normalize((const uint8_t *)ks->seq.s, ks->seq.l, &sp, &qlen, &err_pos);
            batch[nb].qid = slush_header_id(ks->name.s ? ks->name.s : "", cfg->header_format);
            batch[nb].norm = norm;
            batch[nb].qlen = qlen;
            nb++;
        } while (nb < BATCH && (rc = kseq_read(ks)) >= 0);
        nqueries += nb;
        size_t nt = (size_t)nthreads < nb ? (size_t)nthreads : nb;
        size_t nchunks = (nb + DB_WORK_CHUNK - 1) / DB_WORK_CHUNK;
        if (nchunks > chunks_cap) {
            chunks_cap = nchunks;
            chunks = xrealloc(chunks, chunks_cap * sizeof(DbOutChunk));
        }
        memset(chunks, 0, nchunks * sizeof(DbOutChunk));
        bstate.batch = batch;
        bstate.nb = nb;
        bstate.nchunks = nchunks;
        bstate.out = chunks;
        atomic_store_explicit(&bstate.next, 0, memory_order_relaxed);
        for (size_t i = 0; i < nt; i++) {
            DbWorker *w = &workers[i];
            w->cand_sum = 0;
            w->hit_sum = 0;
            w->batch = &bstate;
            w->worker = (int)i; w->nworkers = (int)nt;
            slush_spawn(&tids[i], db_worker_main, w);
        }
        for (size_t i = 0; i < nt; i++) pthread_join(tids[i], NULL);
        for (size_t i = 0; i < nt; i++) {
            ncands += workers[i].cand_sum;
            nhits += workers[i].hit_sum;
        }
        for (size_t c = 0; c < nchunks; c++) {
            if (chunks[c].len != 0) fwrite(chunks[c].buf, 1, chunks[c].len, out);
            free(chunks[c].buf);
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
    XFREE(chunks);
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
