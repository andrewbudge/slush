#include "info.h"

#include "index.h"
#include "sketch.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

static char *suffix_path(const char *path, const char *suffix) {
    size_t n = strlen(path), m = strlen(suffix);
    char *out = xmalloc(n + m + 1);
    memcpy(out, path, n);
    memcpy(out + n, suffix, m + 1);
    return out;
}

int slush_cmd_info(const SlushConfig *cfg) {
    SlushIndex idx;
    char err[256];
    if (slush_index_load(&idx, cfg->index, err, sizeof(err)) != 0) slush_die("%s", err);

    struct stat st;
    if (stat(cfg->index, &st) != 0) slush_die("cannot stat %s", cfg->index);
    const SlushSketchParams *sk = &idx.params.sketch;
    size_t sketch_bytes = slush_sketch_bytes(sk);
    size_t tier_width = 8, frag_width = 5;

    printf("index:\t%s\n", cfg->index);
    printf("format:\tv15\n");
    printf("refs:\t%llu\n", (unsigned long long)idx.n_hits);
    printf("file_size:\t%lld\n", (long long)st.st_size);
    printf("kmer:\t%d\n", sk->k);
    printf("alphabet:\t%s\n", sk->alphabet == SLUSH_ALPHA_PROTEIN ? "protein" : "nucleotide");
    printf("canonical:\t%s\n", sk->canonical ? "true" : "false");
    printf("bins:\t%d (%zu bytes/ref)\n", sk->bins, sketch_bytes);
    printf("bands:\t%zux%zu\n", slush_tier_bands(sk), tier_width);
    printf("fragment_bands:\t%zux%zu\n", slush_frag_bands(sk), frag_width);
    printf("bucket_bits:\t%u\n", idx.params.bucket_bits);
    printf("bucket_slots_per_table:\t%zu\n", ((size_t)1 << idx.params.bucket_bits) + 1);
    printf("hot_stride:\t%zu\n", idx.stride);

    char *seqs = suffix_path(cfg->index, ".seqs");
    char *sidecar = suffix_path(cfg->index, ".seqpt");
    if (access(seqs, F_OK) == 0) {
        printf("sequences:\tBUNDLED (%s)\n", seqs);
    } else if (access(sidecar, F_OK) == 0) {
        printf("sequences:\tEXTERNAL via seqpt (%s); not bundled\n", sidecar);
    } else {
        printf("sequences:\tABSENT (hash + metadata only)\n");
    }
    XFREE(seqs);
    XFREE(sidecar);
    slush_index_close(&idx);
    return 0;
}
