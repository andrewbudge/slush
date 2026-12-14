#include "config.h"

#include <stddef.h>

void slush_config_defaults(SlushConfig *cfg) {
    cfg->cmd = SLUSH_CMD_NONE;
    cfg->input = NULL;
    cfg->output = NULL;
    cfg->index = NULL;
    cfg->refs = NULL;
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
    cfg->bundle_sequences = 0;
    cfg->sketch_score = 61;
    cfg->topk = 1;
    cfg->min_pident = 90.0;
    cfg->frag_occ_gate = 0.3;
    cfg->perf_stats = 0;
    cfg->threads = 0;
    cfg->window = -1;
}
