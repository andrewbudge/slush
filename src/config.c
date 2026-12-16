#include "config.h"

#include <stddef.h>

void slush_config_defaults(SlushConfig *cfg) {
    cfg->cmd = SLUSH_CMD_NONE;
    cfg->input = NULL;
    cfg->output = NULL;
    cfg->index = NULL;
    cfg->profile = "protein";
    cfg->header_format = SLUSH_HEADER_TOKEN;
    cfg->alphabet = SLUSH_ALPHA_PROTEIN;
    cfg->min_len = 50;
    cfg->limit = 0;
    cfg->shards = 0;
    cfg->kmer = -1;
    cfg->bins = -1;
    cfg->bucket_bits = -1;
    cfg->canonical = 0;
    cfg->sketch_score = 25; /* 8-bit bins: random ~0.4%; species-level hits >= ~30 */
    cfg->topk = 1;
    cfg->min_pident = -1.0; /* unset: db search resolves by alphabet (nt 90, prot 70) */
    cfg->frag_occ_gate = 0.3;
    cfg->perf_stats = 0;
    cfg->threads = 0;
    cfg->window = -1;
}
