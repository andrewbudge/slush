#ifndef SLUSH_CLI_H
#define SLUSH_CLI_H

#include "config.h"

/* Returns 0 on success, 1 when usage/version was printed and main should exit
 * without running a command. Invalid input calls slush_die. */
int slush_cli_parse(int argc, char **argv, SlushConfig *cfg);

#endif /* SLUSH_CLI_H */
