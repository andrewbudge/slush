#include "profile.h"

#include "util.h"

#include <string.h>
#include <zlib.h>

#define DETECT_SAMPLE_RECORDS 100u
#define DETECT_SAMPLE_LETTERS 100000u
#define DETECT_MIN_LETTERS 50u
#define DETECT_NT_PERCENT 90u

static SlushAlphabet detect_alphabet(const char *path) {
    gzFile fp = gzopen(path, "rb");
    if (fp == NULL) return SLUSH_ALPHA_UNSET;

    unsigned char buf[65536];
    size_t records = 0, letters = 0, nt_letters = 0;
    int in_header = 0, line_start = 1, stop = 0;
    int n;
    while (!stop && (n = gzread(fp, buf, (unsigned)sizeof(buf))) > 0) {
        for (int i = 0; i < n; i++) {
            unsigned char c = buf[i];
            if (c == '\r') continue;
            if (c == '\n') {
                in_header = 0;
                line_start = 1;
                continue;
            }
            if (line_start && c == '>') {
                records++;
                if (records > DETECT_SAMPLE_RECORDS) {
                    stop = 1;
                    break;
                }
                in_header = 1;
                line_start = 0;
                continue;
            }
            line_start = 0;
            if (in_header) continue;
            if ((c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')) {
                unsigned char up = c >= 'a' ? (unsigned char)(c - 'a' + 'A') : c;
                letters++;
                if (up == 'A' || up == 'C' || up == 'G' || up == 'T' ||
                    up == 'U' || up == 'N')
                    nt_letters++;
                if (letters >= DETECT_SAMPLE_LETTERS) {
                    stop = 1;
                    break;
                }
            }
        }
    }
    gzclose(fp);

    if (records == 0 || letters < DETECT_MIN_LETTERS)
        return SLUSH_ALPHA_UNSET;
    if ((uint64_t)nt_letters * 100u >= (uint64_t)letters * DETECT_NT_PERCENT)
        return SLUSH_ALPHA_NUCLEOTIDE;
    return SLUSH_ALPHA_PROTEIN;
}

SlushAlphabet slush_resolve_profile(const char *profile, const char *input) {
    if (profile != NULL) {
        if (strcmp(profile, "nucleotide") == 0) return SLUSH_ALPHA_NUCLEOTIDE;
        if (strcmp(profile, "protein") == 0) return SLUSH_ALPHA_PROTEIN;
        slush_die("invalid --profile '%s' (expected protein or nucleotide)", profile);
    }

    SlushAlphabet detected = detect_alphabet(input);
    if (detected == SLUSH_ALPHA_UNSET) {
        LOG("could not auto-detect sequence type from %s; using protein profile", input);
        return SLUSH_ALPHA_PROTEIN;
    }
    LOG("auto-detected %s profile from %s", slush_alphabet_name(detected), input);
    return detected;
}

void slush_profile_sketch_defaults(SlushAlphabet alphabet, int *k, int *bins,
                                   int *canonical) {
    if (alphabet == SLUSH_ALPHA_NUCLEOTIDE) {
        *k = 8;
        *bins = 1024;
        *canonical = 1;
    } else {
        *k = 4;
        *bins = 256;
        *canonical = 0;
    }
}

void slush_profile_db_defaults(SlushAlphabet alphabet, int *k, int *w,
                               int *canonical) {
    if (alphabet == SLUSH_ALPHA_NUCLEOTIDE) {
        /* w=40 (density ~0.049/bp) vs old w=10 (~0.18/bp): internal datasets
         * show unchanged contig recall and ~1% lower 250 bp amplicon recall,
         * while seed volume (the dominant .slshdb cost at scale) drops ~3.7x. */
        *k = 15;
        *w = 40;
        *canonical = 1;
    } else {
        /* Higher k/w cuts candidate volume and search time substantially
         * with slightly better mock-community precision; Tier-1 exact/99/97%
         * AA recall is unchanged. Use --kmer/--window to trade that back
         * for sensitivity on more divergent proteins. */
        *k = 6;
        *w = 16;
        *canonical = 0;
    }
}
