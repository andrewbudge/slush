#ifndef SLUSH_DB_H
#define SLUSH_DB_H

#include "config.h"

/* Positional-seed database (.slshdb): minimizer postings with positions
 * plus bundled normalized sequences. Prototype format v1 — see db.c. */
int slush_cmd_createdb(const SlushConfig *cfg);
int slush_cmd_search_db(const SlushConfig *cfg);

/* Nonzero when path names a .slshdb file (by extension). */
int slush_db_is_db_path(const char *path);

#endif /* SLUSH_DB_H */
