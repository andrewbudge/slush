#include "sketch.h"

#include "util.h"

#include <string.h>

#include "xxhash.h"

/* splitmix64 finalizer; frozen format constant. */
static uint64_t mix(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

/* mix(byte + 1) for all 256 byte values. Precomputed (not lazily initialized)
 * so sketching is thread-safe and allocation-free. Generated from the same
 * mix() above and pinned by tests/golden.txt. */
static const uint64_t SLUSH_SEEDS[256] = {
    0x910a2dec89025cc1ULL, 0x975835de1c9756ceULL, 0x1d0b14e4db018fedULL, 0x6e73e372e2338acaULL,
    0x63033b0ca389c35aULL, 0xbd64a5d9adefe000ULL, 0x63cbe1e459320dd7ULL, 0x9e5651b0ef953636ULL,
    0xaeaf52febe706064ULL, 0x088712be8a582fcaULL, 0x50f5647d2380309dULL, 0x943ff9fc99de8f03ULL,
    0xc4ca37b7f8ad8affULL, 0x6aa9d61435dbe63eULL, 0x875b9307abf55005ULL, 0x5de186dcba779207ULL,
    0x808475f02ee37363ULL, 0x1120b3d00955f032ULL, 0xbc4075f2ef431a44ULL, 0x362259904816818cULL,
    0x06ca0a95b7e825c7ULL, 0xc80de0f9d4d60e0aULL, 0xe8d7da001b0181d6ULL, 0xaac8c00000a81e44ULL,
    0xa208c12cf0c7b709ULL, 0xc3b7f4e80f554ddaULL, 0x974e35325981068aULL, 0x905c768ad49f146cULL,
    0xbb7b49ab8801cf70ULL, 0xa8ee577af2720dceULL, 0xd7599677879feaeaULL, 0xeaeb7f27b54e2401ULL,
    0x2c0e0fedbe2218a8ULL, 0x89242d2dd9d4a40dULL, 0x4d5cb825dfaab05bULL, 0xe9b316290724ba1bULL,
    0xc7ab56057c8da907ULL, 0xeb01cfaf16b47eb0ULL, 0xce6a57a6e3ccdeecULL, 0x369eae0b0ca19112ULL,
    0x118e846ea93bc949ULL, 0xbdd732262feb6e95ULL, 0xba69ec90eb4fef88ULL, 0xfb452912299a5453ULL,
    0xf7e9f3f88cc04ad6ULL, 0xbaee56f32e223007ULL, 0x7bb3c45c597cdb85ULL, 0x040a2076f607ff23ULL,
    0x1c4a97a6edc2a958ULL, 0xbb0802c412d354cbULL, 0x5ddad83b4e874068ULL, 0xf9b44ecd07b4404aULL,
    0xc85e84f460206f76ULL, 0xbc46b610e9d3f375ULL, 0x6e1351b2349f331cULL, 0x9d189ecfff7b2147ULL,
    0x36057413850f2a31ULL, 0x7daf7bd7b0085fd2ULL, 0x9691c38b30d2b83cULL, 0xbb0af0f391997767ULL,
    0x417ffd1301eaa631ULL, 0x322f69afa8a70beaULL, 0x8c741196acc47e35ULL, 0xd6967248fbe68cc3ULL,
    0x3706970b052f16b1ULL, 0x2c1c719d2c17b759ULL, 0xe5aeaa7575ad84c4ULL, 0x051c9d6dbc0a79caULL,
    0x5351ebfc8b302867ULL, 0x6707e8333343cb0fULL, 0xd0b1b125e467daafULL, 0x8e64bfa85c308c9aULL,
    0xd08f003850439a4bULL, 0x49f64e7a9b76929bULL, 0x8b425770edf587a4ULL, 0xe5f50758d870dbb2ULL,
    0x6258cbe07c1ff081ULL, 0x5709ba31dfe2649cULL, 0x8795cc503eda4f23ULL, 0xbd9e8145f2fa917bULL,
    0x9192105c8367ccf5ULL, 0x0de7f33488454a0cULL, 0x0981d32ae0dff915ULL, 0xcf64624732260342ULL,
    0x6e159ae8300518f8ULL, 0xd34711b5dbaac9b5ULL, 0xf4c4962e561469c2ULL, 0x3d9b64451af7f223ULL,
    0xd0f8252577628d86ULL, 0xef96e022e649cec6ULL, 0xf85507da4c69f9d2ULL, 0x9d589011dcd0f76fULL,
    0xfb43e48309ca2db7ULL, 0xf5d716b2f98bf127ULL, 0xfb761138e1e0a78cULL, 0x6232969000262121ULL,
    0x4f5da978776a9db1ULL, 0xf0eea8c8a0607d15ULL, 0x42f3a9364c476be3ULL, 0x23259b94f13cf544ULL,
    0xd1024a5fad64d717ULL, 0x11402f2430284f2cULL, 0x19e7518defa0f0b0ULL, 0x47784b983a872ed6ULL,
    0xbba2aa66f998b193ULL, 0x225ac33c6d679b92ULL, 0x230275d791e422ccULL, 0xcd19f198025ce714ULL,
    0xb32f0f46fbfbccdeULL, 0x9089f05fbf88f8e7ULL, 0xf9364c1f89270349ULL, 0x738032f6d1fb2e3aULL,
    0xaea0b05615e97b6cULL, 0x66bbe75c01e83091ULL, 0x4eff0b08f92f0f6cULL, 0xdabe0bd2457bff71ULL,
    0x4b1bbcd2f7f4f4beULL, 0x730543a4c9f46231ULL, 0x2a8e80d0bea7e5b7ULL, 0x02f590758a6d2936ULL,
    0x28bf8a80bc3eab52ULL, 0x1882c195e4347c74ULL, 0xb4dc9bd462de412bULL, 0xd1b89df7e5b467f9ULL,
    0xca87cb278bbed782ULL, 0xb41d1166f0fa7f73ULL, 0x3fadb6bde9285e98ULL, 0xabf42acc138fedbeULL,
    0x96403e918bdbd015ULL, 0x740b401493c72543ULL, 0x8e48a85c3260d9d0ULL, 0xb24ce50ea345fe83ULL,
    0x03ef5b87efea98e8ULL, 0xe85c7afb627bf59eULL, 0x8d9bd6ca69c6b7f2ULL, 0x3d3f9d6d24164931ULL,
    0x6a0c02bb9152575bULL, 0xad4f6e1945b4c6beULL, 0x325c64dbdc5bbde3ULL, 0xe6877908a812dea1ULL,
    0xb6e5f089ef37d1dcULL, 0xaafb638a996df051ULL, 0xaab6e406556a6437ULL, 0x6855ce5643eec108ULL,
    0x596cb256d7ae9dd7ULL, 0x35e76b2eb1a96a71ULL, 0x3d8af2aebb01ee14ULL, 0x23a09496ea34e97fULL,
    0x2ac8b3c337332480ULL, 0xf8c632ff416764a8ULL, 0xb2d51ec8c64e3969ULL, 0xf40299ce8c16ea32ULL,
    0x4d1c44a4856af5a4ULL, 0x90ef8da332b2a7e7ULL, 0xfba1c308dec50480ULL, 0x96a2c66144306401ULL,
    0x746c9d6c2485f666ULL, 0x3c59c8e067cb9788ULL, 0x653c0bfecead92abULL, 0x911b6c48e11c7f00ULL,
    0x98d2848e685e5be6ULL, 0x13fb6953ab52fe41ULL, 0xc565002c28b5b3f4ULL, 0xc09b8405b020a230ULL,
    0xfbe4b4262f00e647ULL, 0xc5c137f9c4107517ULL, 0xb08a3cc9efb60979ULL, 0x5bc7c7d9c168bf6dULL,
    0xeb9f627fe00ea9edULL, 0x4f3c532b3a1decbaULL, 0xca23f2d88d65a602ULL, 0x57c4944fbf781144ULL,
    0x049f1a060b263a12ULL, 0x6847cd16adb241e1ULL, 0xbb095a08560e6dd0ULL, 0x68b4754b9c83e91fULL,
    0x73d34e79ab6661bdULL, 0x97656cc335c029f4ULL, 0x06cb111d65a5c1bfULL, 0xae6f10cfefb4ae24ULL,
    0x28bdf54bc25a42b5ULL, 0x7f8f57525c9d03d5ULL, 0x3b7a1aa8445aa94fULL, 0x219f5093119cdcf6ULL,
    0x3280126b73eee4e6ULL, 0x02dc423fe038d768ULL, 0x8108096be4efdfdbULL, 0x8f86331cd7693666ULL,
    0xd04d1b94b2e33d31ULL, 0x13e6fb952b8ea245ULL, 0xfd87a3030fcf5e15ULL, 0xf7bb2b266558a3d8ULL,
    0x2871f5925412e4cdULL, 0xb6eeecbe4105bbb4ULL, 0x5bd22369c07a0949ULL, 0x01165b69a81b14c7ULL,
    0xc4079edf0591a9f9ULL, 0x92a006731b9a5046ULL, 0x174a42cc14886cb5ULL, 0x3f13f4e3c8c592c9ULL,
    0xa7a6d3b21ecb97ecULL, 0xe699e345278de898ULL, 0xb5145f14d921c666ULL, 0x172b3485e05703adULL,
    0xa92d4e8a72a6344cULL, 0x6bc265fe18354c64ULL, 0x82770a37d755ceebULL, 0x4e04e2c49ec8dad0ULL,
    0xa6b897d8d30eac80ULL, 0xe8cb9afac767b109ULL, 0xed3e2b670029c22bULL, 0x209c26f8211bd185ULL,
    0x96519dd7d49df4aeULL, 0x38e7c4b2e028a229ULL, 0xe65f073cd2135179ULL, 0xc9a246f21baecb68ULL,
    0xd3a8d03c36640b2fULL, 0x36491d4aa365d567ULL, 0xdda4f3b0b9e43fd1ULL, 0x08400fcc2ffa9314ULL,
    0x64b1e39568402827ULL, 0x86e6b7951c608613ULL, 0xeaaf4fbac1d16892ULL, 0x23ad6bad6f5c8c81ULL,
    0x8eaff63463a306f7ULL, 0x9c52a3eb4fcdc34dULL, 0x70ea2dfd1920444cULL, 0x84dcc1c7b6773c56ULL,
    0x45f7d13d91b9c52fULL, 0xaf30118ddcc3ca47ULL, 0x6931b9e1122a75b2ULL, 0x6bb5ba8e4c5a049fULL,
    0x2eb67620ec65912fULL, 0xa3f6365bd15b8991ULL, 0x5fa4f116a892767aULL, 0x0f56e2e9b5aa2e5bULL,
    0xf0afa51599d0c810ULL, 0xbb5fe8e953e15117ULL, 0xb7646777da99a215ULL, 0xbeab1149a28edcdeULL,
    0xe9966f076d4f365cULL, 0x71f1f1d4ce980385ULL, 0x3cd2167a91a41946ULL, 0x679737c796055769ULL,
    0x437d563c56393be5ULL, 0x5564a7f784a78404ULL, 0x6ba8674fe24001fbULL, 0xb6986e3027ef2bf4ULL,
    0xe1efefb5d14f69eaULL, 0xd257429b2b5ffe4cULL, 0x7e5423c80b38522dULL, 0x4997cf2cbecdfc4eULL,
    0x31d6e6002586bf15ULL, 0xda2e5ee5a7779c01ULL, 0x338c507146283fb4ULL, 0x6602d201e324653fULL,
};

#define EXACT_LEN_MULTIPLIER 0x9E3779B97F4A7C15ULL

static unsigned char upper(unsigned char b) {
    return (b >= 'a' && b <= 'z') ? (unsigned char)(b - 32) : b;
}

static int valid_bins(int bins) {
    return bins >= 32 && bins <= 4096 && (bins & (bins - 1)) == 0;
}

void slush_sp_protein_default(SlushSketchParams *p) {
    p->k = 4;
    p->bins = 256;
    p->alphabet = SLUSH_ALPHA_PROTEIN;
    p->canonical = 0;
}

int slush_sp_new(SlushSketchParams *p, int k, int bins, SlushAlphabet alpha, int canonical) {
    if (k < 1 || k > 32 || !valid_bins(bins)) return -1;
    if (canonical && alpha != SLUSH_ALPHA_NUCLEOTIDE) return -1;
    p->k = k;
    p->bins = bins;
    p->alphabet = alpha;
    p->canonical = canonical;
    return 0;
}

size_t slush_sketch_bytes(const SlushSketchParams *p) { return (size_t)p->bins; }
size_t slush_occ_words(const SlushSketchParams *p) { return (size_t)p->bins / 64; }
size_t slush_tier_bands(const SlushSketchParams *p) { return (size_t)p->bins / 4; }

uint8_t *slush_normalize(const uint8_t *seq, size_t len, const SlushSketchParams *p,
                         size_t *out_len, size_t *err_pos) {
    uint8_t *out = xmalloc(len ? len : 1);
    size_t n = 0;
    for (size_t i = 0; i < len; i++) {
        unsigned char b = seq[i];
        unsigned char up = upper(b);
        if (p->alphabet == SLUSH_ALPHA_PROTEIN) {
            if ((up >= 'A' && up <= 'Z') || up == '*') {
                out[n++] = up;
            } else if (b == ' ' || b == '\t' || b == '\r' || b == '\n' || b == '-') {
                continue;
            } else {
                if (err_pos) *err_pos = i;
                XFREE(out);
                return NULL;
            }
        } else {
            switch (up) {
                case 'A': case 'C': case 'G': case 'T': case 'N': case 'R': case 'Y':
                case 'S': case 'W': case 'K': case 'M': case 'B': case 'D': case 'H':
                case 'V':
                    out[n++] = up;
                    break;
                case 'U':
                    out[n++] = 'T';
                    break;
                case ' ': case '\t': case '\r': case '\n': case '-':
                    break;
                default:
                    if (err_pos) *err_pos = i;
                    XFREE(out);
                    return NULL;
            }
        }
    }
    *out_len = n;
    return out;
}

static uint8_t complement_byte(uint8_t b) {
    switch (b) {
        case 'A': return 'T';
        case 'T': case 'U': return 'A';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'R': return 'Y';
        case 'Y': return 'R';
        case 'K': return 'M';
        case 'M': return 'K';
        case 'B': return 'V';
        case 'V': return 'B';
        case 'D': return 'H';
        case 'H': return 'D';
        default: return b; /* S, W, N and anything else */
    }
}

void slush_revcomp(const uint8_t *seq, size_t len, uint8_t *out) {
    for (size_t i = 0; i < len; i++) out[i] = complement_byte(seq[len - 1 - i]);
}

static uint64_t raw_exact_key(const uint8_t *norm, size_t len) {
    return XXH3_64bits(norm, len) ^ ((uint64_t)len * EXACT_LEN_MULTIPLIER);
}

/* Per-thread grow-only scratch: sketching runs on every query from many
 * workers; heap traffic per call dominated profiles (heaptrack: ~9
 * allocations/query). Buffers are retained across calls, never freed. */
static uint64_t *tls_grow_words(uint64_t **p, size_t *cap, size_t n) {
    if (n > *cap) {
        *p = xrealloc(*p, n * sizeof(uint64_t));
        *cap = n;
    }
    return *p;
}

static __thread uint8_t *tls_rc;
static __thread size_t tls_rc_cap;

uint64_t slush_exact_key(const uint8_t *norm, size_t len, const SlushSketchParams *p) {
    uint64_t key = raw_exact_key(norm, len);
    if (p->canonical) {
        if (len > tls_rc_cap) {
            tls_rc = xrealloc(tls_rc, len ? len : 1);
            tls_rc_cap = len;
        }
        slush_revcomp(norm, len, tls_rc);
        uint64_t rkey = raw_exact_key(tls_rc, len);
        return key < rkey ? key : rkey;
    }
    return key;
}

static inline uint64_t rol64(uint64_t x, unsigned n) {
    return n == 0 ? x : (x << n) | (x >> (64 - n));
}
static inline uint64_t ror64(uint64_t x, unsigned n) {
    return n == 0 ? x : (x >> n) | (x << (64 - n));
}

static __thread uint64_t *tls_mins, *tls_snap, *tls_occ;
static __thread size_t tls_mins_cap, tls_snap_cap, tls_occ_cap;

/* Free this thread's retained sketch buffers. Workers must call this
 * before exiting, or valgrind reports the buffers as definite leaks. */
void slush_sketch_thread_cleanup(void) {
    free(tls_mins);
    free(tls_snap);
    free(tls_occ);
    free(tls_rc);
    tls_mins = tls_snap = tls_occ = NULL;
    tls_rc = NULL;
    tls_mins_cap = tls_snap_cap = tls_occ_cap = tls_rc_cap = 0;
}

void slush_sketch(const uint8_t *norm, size_t len, const SlushSketchParams *p,
                  uint8_t *out, uint64_t *occ) {
    const size_t bins = (size_t)p->bins;
    const unsigned k = (unsigned)p->k;
    const unsigned shift = 64u - (unsigned)__builtin_ctz((unsigned)bins);
    uint64_t *mins = tls_grow_words(&tls_mins, &tls_mins_cap, bins);
    uint64_t *occupancy = tls_grow_words(&tls_occ, &tls_occ_cap, slush_occ_words(p));
    memset(occupancy, 0, slush_occ_words(p) * sizeof(uint64_t));
    for (size_t i = 0; i < bins; i++) mins[i] = UINT64_MAX;

    if (len >= k) {
        /* Windows containing ambiguous residues (nt: non-ACGT; prot: '*'
         * or 'X') are skipped rather than hashed: an ambiguous k-mer can
         * never match a reference k-mer, and letting it win a bin only
         * pollutes the sketch (same policy as .slshdb seeds). */
        uint64_t h = 0, hr = 0;
        size_t run = 0;
        for (size_t i = 0; i < len; i++) {
            uint8_t b = norm[i];
            int valid = (p->alphabet == SLUSH_ALPHA_NUCLEOTIDE)
                ? (b == 'A' || b == 'C' || b == 'G' || b == 'T')
                : (b >= 'A' && b <= 'Z' && b != 'X');
            if (!valid) { run = 0; h = 0; hr = 0; continue; }
            if (run < k) {
                h = rol64(h, 1) ^ SLUSH_SEEDS[b];
                if (p->canonical)
                    hr ^= rol64(SLUSH_SEEDS[complement_byte(b)], (unsigned)run);
                if (++run < k) continue;
            } else {
                uint8_t outb = norm[i - k];
                h = rol64(h, 1) ^ rol64(SLUSH_SEEDS[outb], k) ^ SLUSH_SEEDS[b];
                if (p->canonical) {
                    hr = ror64(hr ^ SLUSH_SEEDS[complement_byte(outb)], 1)
                         ^ rol64(SLUSH_SEEDS[complement_byte(b)], k - 1);
                }
            }
            uint64_t wh = p->canonical ? mix(h < hr ? h : hr) : h;
            size_t bin = (size_t)(wh >> shift);
            occupancy[bin / 64] |= 1ULL << (bin % 64);
            if (wh < mins[bin]) mins[bin] = wh;
        }
    }

    /* Probe-copy empty bins from the pre-fill snapshot, exactly as Rust. */
    uint64_t *snapshot = tls_grow_words(&tls_snap, &tls_snap_cap, bins);
    memcpy(snapshot, mins, bins * sizeof(uint64_t));
    for (size_t i = 0; i < bins; i++) {
        if (snapshot[i] != UINT64_MAX) continue;
        for (uint64_t attempt = 0; attempt < 1024; attempt++) {
            size_t j = (size_t)(mix(((uint64_t)i << 32) | attempt) % (uint64_t)bins);
            if (snapshot[j] != UINT64_MAX) {
                mins[i] = snapshot[j];
                break;
            }
        }
    }
    memset(out, 0, slush_sketch_bytes(p));
    for (size_t i = 0; i < bins; i++) out[i] = (uint8_t)(mins[i] & 0xFF);
    if (occ) memcpy(occ, occupancy, slush_occ_words(p) * sizeof(uint64_t));
}

static uint64_t rd64le(const uint8_t *p) {
    return (uint64_t)p[0] | ((uint64_t)p[1] << 8) | ((uint64_t)p[2] << 16)
         | ((uint64_t)p[3] << 24) | ((uint64_t)p[4] << 32) | ((uint64_t)p[5] << 40)
         | ((uint64_t)p[6] << 48) | ((uint64_t)p[7] << 56);
}

static uint32_t rd32le(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16)
         | ((uint32_t)p[3] << 24);
}

/* Count equal bytes (one per bin) between two sketches. SWAR zero-byte
 * counting over 64-bit words; sketches are bins bytes (<= 4096). Exact
 * per-byte detection: a byte is nonzero iff its high bit is set or its
 * low 7 bits are, i.e. ((x & 0x7F..) + 0x7F..) carries into the high bit
 * (per-byte sums stay < 0x100, so no cross-byte carry). */
uint32_t slush_matching_bins(const uint8_t *a, const uint8_t *b, size_t bytes) {
    uint32_t m = 0;
    size_t i = 0;
    for (; i + 8 <= bytes; i += 8) {
        uint64_t x = rd64le(a + i) ^ rd64le(b + i);
        uint64_t nonzero = (x & 0x8080808080808080ULL)
            | (((x & 0x7F7F7F7F7F7F7F7FULL) + 0x7F7F7F7F7F7F7F7FULL)
               & 0x8080808080808080ULL);
        m += (uint32_t)(8 - __builtin_popcountll(nonzero));
    }
    for (; i < bytes; i++)
        if (a[i] == b[i]) m++;
    return m;
}

uint32_t slush_sketch_score(uint32_t bin_distance, int bins) {
    uint32_t nb = bins > 0 ? (uint32_t)bins : 1;
    uint32_t d = bin_distance > nb ? nb : bin_distance;
    return ((nb - d) * 100 + nb / 2) / nb;
}

/* Band keys: 4 consecutive bins (one byte each) = 32-bit key, mixed with
 * the band index so bands do not cross-match. Requiring only 4 surviving
 * bins (vs 8 nibbles in v16) is the near-exact tolerance fix: a band now
 * survives with probability p^4 rather than p^8 under substitution. */
size_t slush_band_keys(const uint8_t *sk, const SlushSketchParams *p, uint32_t *out) {
    size_t bands = slush_tier_bands(p);
    for (size_t j = 0; j < bands; j++)
        out[j] = rd32le(sk + j * 4) ^ ((uint32_t)j * 0x9E3779B1u);
    return bands;
}
