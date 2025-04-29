/* flop_counter.c --------------------------------------------------------- */
#include "flop_counter.h"

uint64_t flop_count = 0ULL;   /* the one and only counter */
int       flop_enabled = 1;   /* start with counting on */
