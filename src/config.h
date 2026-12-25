#ifndef SLUSH_CONFIG_H
#define SLUSH_CONFIG_H

/* One resolved configuration struct is produced by cli.c and passed to every
 * core module. Flag spelling/order lives only in cli.c, so the planned flag
 * redesign touches no kernel code. */

#define SLUSH_VERSION "0.2.0"

typedef enum {
    SLUSH_CMD_NONE = 0,
    SLUSH_CMD_INDEX,
    SLUSH_CMD_INFO,
    SLUSH_CMD_COMPARE,
    SLUSH_CMD_SEARCH,
    SLUSH_CMD_CREATEDB
} SlushCommand;

typedef enum {
    SLUSH_HEADER_TOKEN = 0,
    SLUSH_HEADER_PIPE
} SlushHeaderFormat;

typedef enum {
    SLUSH_ALPHA_PROTEIN = 0,
    SLUSH_ALPHA_NUCLEOTIDE,
    SLUSH_ALPHA_UNSET /* CLI default: fall back to the profile alphabet */
} SlushAlphabet;

typedef struct {
    SlushCommand cmd;
    const char *input;    /* index: input FASTA; compare/search: query file */
    const char *output;   /* index: output .slsh; compare/search: output TSV (NULL = stdout) */
    const char *index;    /* info/search/compare: the .slsh index */
    const char *profile;  /* index: amino-acid profile name */
    SlushHeaderFormat header_format;
    SlushAlphabet alphabet;
    unsigned min_len;
    unsigned long limit;
    unsigned shards;   /* index: internal chunks per batch (0 = auto) */
    int kmer;          /* -1 = use profile default */
    int bins;          /* -1 = use profile default */
    int bucket_bits;   /* -1 = use profile default */
    int canonical;
    unsigned sketch_score;
    int topk;
    double min_pident;   /* <0 = unset (alphabet default in db search) */
    int perf_stats;
    int threads;         /* 0 = unset: SLUSH_THREADS env, else min(cpus, 8) */
    int window;          /* createdb: minimizer window W (-1 = profile default) */
} SlushConfig;

void slush_config_defaults(SlushConfig *cfg);

/* "protein" or "nucleotide" (any non-protein value reads as nucleotide). */
const char *slush_alphabet_name(SlushAlphabet alpha);

#endif /* SLUSH_CONFIG_H */
