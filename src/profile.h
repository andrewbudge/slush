#ifndef SLUSH_PROFILE_H
#define SLUSH_PROFILE_H

#include "config.h"

/* Resolve the sequence-type profile for index/createdb. An explicit
 * "protein"/"nucleotide" profile always wins; NULL auto-detects from input
 * (falling back to protein when the sample is missing or ambiguous). */
SlushAlphabet slush_resolve_profile(const char *profile, const char *input);

/* Per-command defaults for a resolved alphabet. Explicit CLI overrides
 * (--kmer/--bins/--window/--canonical) are applied by the caller. */
void slush_profile_sketch_defaults(SlushAlphabet alphabet, int *k, int *bins,
                                   int *canonical);
void slush_profile_db_defaults(SlushAlphabet alphabet, int *k, int *w,
                               int *canonical);

#endif /* SLUSH_PROFILE_H */
