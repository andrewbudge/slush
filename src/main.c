#include "align.h"
#include "build.h"
#include "cli.h"
#include "db.h"
#include "config.h"
#include "info.h"
#include "search.h"
#include "util.h"

#include <stdio.h>

int main(int argc, char **argv) {
    SlushConfig cfg;
    if (slush_cli_parse(argc, argv, &cfg) != 0) return 0;

    int rc;
    switch (cfg.cmd) {
        case SLUSH_CMD_INDEX:
            rc = slush_cmd_index(&cfg);
            break;
        case SLUSH_CMD_INFO:
            if (cfg.index == NULL) slush_die("info requires an index path");
            rc = slush_cmd_info(&cfg);
            break;
        case SLUSH_CMD_CREATEDB:
            rc = slush_cmd_createdb(&cfg);
            break;
        case SLUSH_CMD_SEARCH:
            rc = slush_cmd_search(&cfg);
            break;
        case SLUSH_CMD_COMPARE:
            rc = slush_cmd_compare(&cfg);
            break;
        default:
            rc = 2;
            break;
    }
    slush_align_thread_cleanup();
    return rc;
}
