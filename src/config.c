#include "config.h"

const char *slush_alphabet_name(SlushAlphabet alpha) {
    return alpha == SLUSH_ALPHA_PROTEIN ? "protein" : "nucleotide";
}

void slush_config_defaults(SlushConfig *cfg) {
    *cfg = (SlushConfig){
        .cmd = SLUSH_CMD_NONE,
        .profile = "protein",
        .header_format = SLUSH_HEADER_TOKEN,
        .alphabet = SLUSH_ALPHA_PROTEIN,
        .min_len = 50,
        .sketch_score = 25, /* 8-bit bins: random ~0.4%; species-level hits >= ~30 */
        .topk = 1,
        .min_pident = -1.0, /* unset: db search resolves by alphabet (nt 90, prot 70) */
        .frag_occ_gate = 0.3,
        .kmer = -1,
        .bins = -1,
        .bucket_bits = -1,
        .window = -1,
    };
}
