/* Flag parsing. Positional inputs + declarative ketopt option tables.
 *
 * Interface (mmseqs2 style):
 *   slush index   INPUT.fasta  OUTPUT.slsh  [flags]
 *   slush info    INDEX.slsh
 *   slush createdb INPUT.fasta OUTPUT.slshdb  [flags]
 *   slush compare QUERIES.faa  INDEX.slsh  [OUT.tsv]  [flags]
 *   slush search  QUERIES.faa  DB.slshdb  [OUT.tsv]  [flags]
 */
#include "cli.h"

#include "index.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ketopt.h"

static void usage(FILE *out) {
    fputs(
        "usage: slush <command> [options]\n"
        "       slush -h | --help | -V | --version\n"
        "\n"
        "commands:\n"
        "  index    INPUT.fasta OUTPUT.slsh          build a sketch index\n"
        "  createdb INPUT.fasta OUTPUT.slshdb        build positional-seed database\n"
        "  info     INDEX.slsh                       print index metadata and parameters\n"
        "  compare  QUERIES.faa INDEX.slsh [OUT]    sketch-only search\n"
        "  search   QUERIES.faa DB.slshdb [OUT]     alignment search\n"
        "\n"
        "Options may appear before, between, or after positional arguments.\n"
        "Run 'slush <command> -h' for command-specific options.\n",
        out);
}

static void usage_index(FILE *out) {
    fputs(
        "usage: slush index [options] INPUT.fasta OUTPUT.slsh\n"
        "\n"
        "  -H, --header-format <fmt>  FASTA header parsing: token (default),\n"
        "                             or pipe (id|accession)\n"
        "  -m, --min-len <n>          skip sequences shorter than n\n"
        "                             (default: 50; at least max(k, 6) applies)\n"
        "  -L, --limit <n>            index at most n sequences (default: 0 = all)\n"
        "  -S, --shards <n>           work chunks per batch (default: 0 = 4 per\n"
        "                             thread; 1 forces one worker per batch)\n"
        "  -P, --profile <name>       protein (default: k=4, bins=256) or\n"
        "                             nucleotide (k=8, bins=256, canonical on)\n"
        "  -k, --kmer <n>             k-mer length (default: profile-dependent)\n"
        "  -b, --bins <n>             hash bins, a power of two in [32, 4096]\n"
        "                             (default: profile-dependent)\n"
        "  -a, --alphabet <name>      protein or nucleotide (default: the\n"
        "                             profile's; an explicit value overrides it)\n"
        "  -C, --canonical            canonical k-mers (default: on for the\n"
        "                             nucleotide profile; nucleotide only)\n"
        "  -B, --bucket-bits <n>      bucket prefix bits, 2^n buckets (default:\n"
        "                             adaptive by ref count, clamped to 12..24)\n"
        "  -t, --threads <n>          worker threads (default: min(cpus, 8) or\n"
        "                             $SLUSH_THREADS; capped at 64)\n"
        "  -h, --help                 show this help\n",
        out);
}

static void usage_createdb(FILE *out) {
    fputs(
        "usage: slush createdb [options] INPUT.fasta OUTPUT.slshdb\n"
        "\n"
        "  -H, --header-format <fmt>  FASTA header parsing: token (default),\n"
        "                             or pipe (id|accession)\n"
        "  -m, --min-len <n>          skip sequences shorter than n (default: 50)\n"
        "  -P, --profile <name>       protein (default: k=5, w=8) or\n"
        "                             nucleotide (k=15, w=40, canonical on)\n"
        "  -k, --kmer <n>             seed k-mer length (default: profile-dependent)\n"
        "  -w, --window <n>           minimizer window in k-mers\n"
        "                             (default: profile-dependent)\n"
        "  -a, --alphabet <name>      protein or nucleotide (default: the\n"
        "                             profile's; an explicit value overrides it)\n"
        "  -C, --canonical            canonical k-mers (default: on for the\n"
        "                             nucleotide profile; nucleotide only)\n"
        "  -t, --threads <n>          worker threads (default: min(cpus, 8) or\n"
        "                             $SLUSH_THREADS; capped at 64)\n"
        "  -h, --help                 show this help\n",
        out);
}

static void usage_info(FILE *out) {
    fputs(
        "usage: slush info [options] INDEX.slsh\n"
        "\n"
        "Print index metadata and parameters.\n"
        "\n"
        "  -h, --help                 show this help\n",
        out);
}

static void usage_compare(FILE *out) {
    fputs(
        "usage: slush compare [options] QUERIES.faa INDEX.slsh [OUT.tsv]\n"
        "\n"
        "  -H, --header-format <fmt>  FASTA header parsing: token (default),\n"
        "                             or pipe (id|accession)\n"
        "  -s, --sketch-score <n>     minimum sketch score, 0-100 (default: 25)\n"
        "  -m, --min-len <n>          queries shorter than n are unmatched\n"
        "                             (default: 50; at least max(k, 6) applies)\n"
        "  -p, --perf-stats           print performance statistics to stderr\n"
        "  -K, --topk <n>             maximum hits reported per query (default: 1)\n"
        "  -t, --threads <n>          worker threads (default: min(cpus, 8) or\n"
        "                             $SLUSH_THREADS; capped at 64)\n"
        "  -h, --help                 show this help\n",
        out);
}

static void usage_search(FILE *out) {
    fputs(
        "usage: slush search [options] QUERIES.faa DB.slshdb [OUT.tsv]\n"
        "\n"
        "  -H, --header-format <fmt>  FASTA header parsing: token (default),\n"
        "                             or pipe (id|accession)\n"
        "  -p, --perf-stats           print performance statistics to stderr\n"
        "  -K, --topk <n>             candidate references verified per query\n"
        "                             (default: 1)\n"
        "  -d, --min-pident <f>       minimum percent identity, 0.0-100.0\n"
        "                             (default: 90 nucleotide / 70 protein)\n"
        "  -t, --threads <n>          worker threads (default: min(cpus, 8) or\n"
        "                             $SLUSH_THREADS; capped at 64)\n"
        "  -h, --help                 show this help\n",
        out);
}

static void usage_for(SlushCommand cmd, FILE *out) {
    switch (cmd) {
        case SLUSH_CMD_INDEX:    usage_index(out); break;
        case SLUSH_CMD_CREATEDB: usage_createdb(out); break;
        case SLUSH_CMD_INFO:     usage_info(out); break;
        case SLUSH_CMD_COMPARE:  usage_compare(out); break;
        case SLUSH_CMD_SEARCH:   usage_search(out); break;
        default:                 usage(out); break;
    }
}

static SlushCommand command_from(const char *s) {
    if (strcmp(s, "index") == 0) return SLUSH_CMD_INDEX;
    if (strcmp(s, "createdb") == 0) return SLUSH_CMD_CREATEDB;
    if (strcmp(s, "info") == 0) return SLUSH_CMD_INFO;
    if (strcmp(s, "compare") == 0) return SLUSH_CMD_COMPARE;
    if (strcmp(s, "search") == 0) return SLUSH_CMD_SEARCH;
    return SLUSH_CMD_NONE;
}

static unsigned parse_uint(const char *opt, const char *val) {
    if (val == NULL) slush_die("missing argument for --%s", opt);
    char *end = NULL;
    unsigned long n = strtoul(val, &end, 10);
    if (end == val || *end != '\0' || n > 0xFFFFFFFFUL)
        slush_die("invalid value for %s: '%s'", opt, val);
    return (unsigned)n;
}

static double parse_double(const char *opt, const char *val) {
    if (val == NULL) slush_die("missing argument for --%s", opt);
    char *end = NULL;
    double d = strtod(val, &end);
    if (end == val || *end != '\0') slush_die("invalid value for %s: '%s'", opt, val);
    return d;
}

/* Option tables per command. */
static const ko_longopt_t index_opts[] = {
    {"header-format", ko_required_argument, 'H'},
    {"min-len", ko_required_argument, 'm'},
    {"limit", ko_required_argument, 'L'},
    {"shards", ko_required_argument, 'S'},
    {"profile", ko_required_argument, 'P'},
    {"kmer", ko_required_argument, 'k'},
    {"bins", ko_required_argument, 'b'},
    {"alphabet", ko_required_argument, 'a'},
    {"canonical", ko_no_argument, 'C'},
    {"bucket-bits", ko_required_argument, 'B'},
    {"threads", ko_required_argument, 't'},
    {"help", ko_no_argument, 'h'},
    {NULL, 0, 0},
};

static const ko_longopt_t compare_opts[] = {
    {"header-format", ko_required_argument, 'H'},
    {"sketch-score", ko_required_argument, 's'},
    {"min-len", ko_required_argument, 'm'},
    {"perf-stats", ko_no_argument, 'p'},
    {"topk", ko_required_argument, 'K'},
    {"threads", ko_required_argument, 't'},
    {"help", ko_no_argument, 'h'},
    {NULL, 0, 0},
};

static const ko_longopt_t search_opts[] = {
    {"header-format", ko_required_argument, 'H'},
    {"perf-stats", ko_no_argument, 'p'},
    {"topk", ko_required_argument, 'K'},
    {"min-pident", ko_required_argument, 'd'},
    {"threads", ko_required_argument, 't'},
    {"help", ko_no_argument, 'h'},
    {NULL, 0, 0},
};

static const ko_longopt_t createdb_opts[] = {
    {"header-format", ko_required_argument, 'H'},
    {"min-len", ko_required_argument, 'm'},
    {"profile", ko_required_argument, 'P'},
    {"kmer", ko_required_argument, 'k'},
    {"window", ko_required_argument, 'w'},
    {"alphabet", ko_required_argument, 'a'},
    {"canonical", ko_no_argument, 'C'},
    {"threads", ko_required_argument, 't'},
    {"help", ko_no_argument, 'h'},
    {NULL, 0, 0},
};

static const ko_longopt_t info_opts[] = {
    {"help", ko_no_argument, 'h'},
    {NULL, 0, 0},
};

int slush_cli_parse(int argc, char **argv, SlushConfig *cfg) {
    slush_config_defaults(cfg);
    if (argc < 2) {
        usage(stderr);
        return 1;
    }
    if (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        usage(stdout);
        return 1;
    }
    if (strcmp(argv[1], "-V") == 0 || strcmp(argv[1], "--version") == 0) {
        printf("slush %s (format v%u)\n", SLUSH_VERSION, PLSH_VERSION);
        return 1;
    }

    cfg->cmd = command_from(argv[1]);
    if (cfg->cmd == SLUSH_CMD_NONE) slush_die("unknown command '%s'", argv[1]);

    /* Per-command help: slush <cmd> --help or slush <cmd> -h */
    if (argc >= 3 && (strcmp(argv[2], "-h") == 0 || strcmp(argv[2], "--help") == 0)) {
        usage_for(cfg->cmd, stdout);
        return 1;
    }

    const char *short_opts;
    const ko_longopt_t *long_opts;
    int n_positionals = 0; /* expected: required + optional positional args */
    switch (cfg->cmd) {
        case SLUSH_CMD_INDEX:
            long_opts = index_opts;
            short_opts = "H:m:L:S:P:k:b:a:CB:t:h";
            n_positionals = 2; /* INPUT OUTPUT */
            break;
        case SLUSH_CMD_CREATEDB:
            long_opts = createdb_opts;
            short_opts = "H:m:P:k:w:a:Ct:h";
            n_positionals = 2; /* INPUT OUTPUT */
            break;
        case SLUSH_CMD_SEARCH:
            long_opts = search_opts;
            short_opts = "H:pK:d:t:h";
            n_positionals = 3; /* QUERIES INDEX [OUTPUT] */
            break;
        case SLUSH_CMD_COMPARE:
            long_opts = compare_opts;
            short_opts = "H:s:m:pK:t:h";
            n_positionals = 3; /* QUERIES INDEX [OUTPUT] */
            break;
        case SLUSH_CMD_INFO:
            long_opts = info_opts;
            short_opts = "h";
            n_positionals = 1; /* INDEX */
            break;
        default:
            usage(stderr);
            return 1;
    }

    /* Parse flags (ketopt permutes: options may be intermixed with
     * positionals; non-options are gathered at the end). */
    ketopt_t s = KETOPT_INIT;
    s.i = 2;
    s.ind = 2;
    int c;
    while ((c = ketopt(&s, argc, argv, 1, short_opts, long_opts)) >= 0) {
        switch (c) {
            case 'H':
                if (s.arg != NULL && strcmp(s.arg, "pipe") == 0) cfg->header_format = SLUSH_HEADER_PIPE;
                else if (s.arg != NULL && strcmp(s.arg, "token") == 0) cfg->header_format = SLUSH_HEADER_TOKEN;
                else slush_die("invalid --header-format '%s'", s.arg ? s.arg : "");
                break;
            case 'm': cfg->min_len = parse_uint("min-len", s.arg); break;
            case 'L': cfg->limit = parse_uint("limit", s.arg); break;
            case 'S': cfg->shards = parse_uint("shards", s.arg); break;
            case 'P':
                if (s.arg == NULL) slush_die("missing argument for --profile");
                cfg->profile = s.arg;
                break;
            case 'k': cfg->kmer = (int)parse_uint("kmer", s.arg); break;
            case 'b': cfg->bins = (int)parse_uint("bins", s.arg); break;
            case 'a':
                if (s.arg != NULL && strcmp(s.arg, "nucleotide") == 0) cfg->alphabet = SLUSH_ALPHA_NUCLEOTIDE;
                else if (s.arg != NULL && strcmp(s.arg, "protein") == 0) cfg->alphabet = SLUSH_ALPHA_PROTEIN;
                else slush_die("invalid --alphabet '%s'", s.arg ? s.arg : "");
                break;
            case 'C': cfg->canonical = 1; break;
            case 'B': cfg->bucket_bits = (int)parse_uint("bucket-bits", s.arg); break;
            case 's': cfg->sketch_score = parse_uint("sketch-score", s.arg); break;
            case 'K': cfg->topk = (int)parse_uint("topk", s.arg); break;
            case 'd': cfg->min_pident = parse_double("min-pident", s.arg); break;
            case 'p': cfg->perf_stats = 1; break;
            case 't':
                cfg->threads = (int)parse_uint("threads", s.arg);
                if (cfg->threads < 1) slush_die("--threads must be >= 1");
                break;
            case 'w': cfg->window = (int)parse_uint("window", s.arg); break;
            case 'h': usage_for(cfg->cmd, stdout); return 1;
            case '?':
                usage_for(cfg->cmd, stderr);
                slush_die("invalid option");
            case ':':
                usage_for(cfg->cmd, stderr);
                slush_die("option requires an argument");
            default:
                usage_for(cfg->cmd, stderr);
                slush_die("invalid option");
        }
    }

    /* Consume positional arguments after flags. */
    int pos = 0;
    while (s.ind < argc && pos < n_positionals) {
        const char *arg = argv[s.ind];
        s.ind++;
        switch (cfg->cmd) {
            case SLUSH_CMD_INDEX:
            case SLUSH_CMD_CREATEDB:
                if (pos == 0) { cfg->input = arg; }
                else if (pos == 1) { cfg->output = arg; }
                pos++;
                break;
            case SLUSH_CMD_COMPARE:
            case SLUSH_CMD_SEARCH:
                if (pos == 0) { cfg->input = arg; }
                else if (pos == 1) { cfg->index = arg; }
                else if (pos == 2) { cfg->output = arg; }
                pos++;
                break;
            case SLUSH_CMD_INFO:
                cfg->index = arg;
                pos++;
                break;
            default:
                break;
        }
    }

    /* Validate required positionals. */
    switch (cfg->cmd) {
        case SLUSH_CMD_INDEX:
            if (cfg->input == NULL || cfg->output == NULL) {
                usage_for(cfg->cmd, stderr);
                slush_die("index requires INPUT.fasta and OUTPUT.slsh");
            }
            break;
        case SLUSH_CMD_CREATEDB:
            if (cfg->input == NULL || cfg->output == NULL) {
                usage_for(cfg->cmd, stderr);
                slush_die("createdb requires INPUT.fasta and OUTPUT.slshdb");
            }
            break;
        case SLUSH_CMD_COMPARE:
        case SLUSH_CMD_SEARCH:
            if (cfg->input == NULL || cfg->index == NULL) {
                usage_for(cfg->cmd, stderr);
                slush_die("%s requires QUERIES and INDEX",
                          cfg->cmd == SLUSH_CMD_COMPARE ? "compare" : "search");
            }
            break;
        case SLUSH_CMD_INFO:
            if (cfg->index == NULL) {
                usage_for(cfg->cmd, stderr);
                slush_die("info requires INDEX.slsh");
            }
            break;
        default:
            break;
    }

    return 0;
}
