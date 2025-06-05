/* byte_counter.h -------------------------------------------------- */
#ifndef BYTE_COUNTER_H
#define BYTE_COUNTER_H

#include <stdint.h>

/* single global counter (instantiated in byte_counter.c) */
extern uint64_t byte_count;

#ifdef ENABLE_FLOP_COUNT
    /* always accumulate N flops into the counter */
    #define BYTE(N)    do { byte_count += (uint64_t)(N); } while (0)

#else
    /* completely no-op when disabled at compile time */
    #define BYTE(N)    do { (void)(N); } while (0)

#endif  /* ENABLE_FLOP_COUNT */

/* inline helper routines */
static inline void     byte_reset(void)     { byte_count = 0ULL; }
static inline uint64_t byte_read (void)     { return byte_count; }
static inline uint64_t byte_take (void)     { uint64_t t = byte_count; byte_count = 0ULL; return t; }

#endif /* BYTE_COUNTER_H */
