/* flop_counter.h -------------------------------------------------- */
#ifndef FLOP_COUNTER_H
#define FLOP_COUNTER_H

#include <stdint.h>

/* single global counter (instantiated in flop_counter.c) */
extern uint64_t flop_count;

/* ----------  the missing macro  ---------------------- */
#define FLOP(N)   (flop_count += (uint64_t)(N))

/* inline helper routines */
static inline void     flop_reset(void)          { flop_count = 0ULL; }
static inline uint64_t flop_read (void)          { return flop_count; }
static inline uint64_t flop_take (void)          { uint64_t t = flop_count; flop_count = 0ULL; return t; }

#endif /* FLOP_COUNTER_H */
