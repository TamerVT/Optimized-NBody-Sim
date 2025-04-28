#include <string.h>
#ifndef WIN32
#include <sys/time.h>
#endif
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#ifdef __x86_64__
#include "tsc_x86.h"
#endif

#ifdef __aarch64__
#include "vct_arm.h"
#define PMU

#ifdef PMU
#include "kperf.h"
#endif

#endif

#define NUM_RUNS 2
#define CYCLES_REQUIRED 1e8
// change depending on the system
#define FREQUENCY 4.51e9
#define CALIBRATE

#include "body.h"
#include "bh.h"



void run_cycles(int num_cycles) {
    volatile int counter = 0;

    for (int i = 0; i < num_cycles; i++) {
        counter++; // This won't be optimized away
    }
}

void comp(Body *bodies, int num_bodies) {
    run_cycles(num_bodies);
}

/*
 * Test function
 */

void test(void (*func_a)(Body *bodies, int n), void (*func_b)(Body *bodies, int n), Body *bodies, int n) {



    run_cycles(n);

  // if (oracle[0] - x[0] > 1e-6 || oracle[0] - x[0] < -1e-6) {
  //   printf("Error at %d %d: %lf != %lf\n", 0, 0, oracle[0], y[0]);
  //   return;
  // }

  // free(oracle);
}

/*
 * Timing function based on the TimeStep Counter of the CPU.
 */
#ifdef __x86_64__
double rdtsc(Body *bodies, int num_bodies) {
  int i, num_runs;
  myInt64 cycles;
  myInt64 start;
  num_runs = NUM_RUNS;

  /*
   * The CPUID instruction serializes the pipeline.
   * Using it, we can create execution barriers around the code we want to time.
   * The calibrate section is used to make the computation large enough so as to
   * avoid measurements bias due to the timing overhead.
   */
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = start_tsc();
    for (i = 0; i < num_runs; ++i) {
      compute(A, B, C, n);
    }
    cycles = stop_tsc(start);

    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  start = start_tsc();
  for (i = 0; i < num_runs; ++i) {
    compute(A, B, C, n);
  }

  cycles = stop_tsc(start) / num_runs;
  return (double)cycles;
}
#endif

#ifdef __aarch64__
double rdvct(Body *bodies, int num_bodies) {
  int i, num_runs;
  TIMESTAMP cycles;
  TIMESTAMP start;
  num_runs = NUM_RUNS;

  /*
   * The CPUID instruction serializes the pipeline.
   * Using it, we can create execution barriers around the code we want to time.
   * The calibrate section is used to make the computation large enough so as to
   * avoid measurements bias due to the timing overhead.
   */
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = start_vct();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    cycles = stop_vct(start);

    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  start = start_vct();
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies);
  }

  cycles = stop_vct(start) / num_runs;
  return (double)cycles;
}

#ifdef PMU
double rdpmu(Body *bodies, int num_bodies) {
  kperf_init();
  int i, num_runs;
  struct performance_counters startperf, endperf;
  num_runs = NUM_RUNS;

  /*
   * The CPUID instruction serializes the pipeline.
   * Using it, we can create execution barriers around the code we want to time.
   * The calibrate section is used to make the computation large enough so as to
   * avoid measurements bias due to the timing overhead.
   */
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    startperf = kperf_get_counters();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    endperf = kperf_get_counters();
    double cycles = endperf.cycles - startperf.cycles;
    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  startperf = kperf_get_counters();
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies);
  }

  endperf = kperf_get_counters();
  double cycles = (endperf.cycles - startperf.cycles) / num_runs;
  return (double)cycles;
}
#endif

#endif

double c_clock(Body *bodies, int num_bodies) {
  int i, num_runs;
  double cycles;
  clock_t start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = clock();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    end = clock();

    cycles = (double)(end - start);

    // Same as in c_clock: CYCLES_REQUIRED should be expressed accordingly to
    // the order of magnitude of CLOCKS_PER_SEC
    if (cycles >= CYCLES_REQUIRED / (FREQUENCY / CLOCKS_PER_SEC))
      break;

    num_runs *= 2;
  }
#endif

  start = clock();
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies);
  }
  end = clock();

  return (double)(end - start) / num_runs;
}

#ifndef WIN32
double timeofday(Body *bodies, int num_bodies) {
  int i, num_runs;
  double cycles;
  struct timeval start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    gettimeofday(&start, NULL);
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    gettimeofday(&end, NULL);

    cycles = (double)((end.tv_sec - start.tv_sec) +
                      (end.tv_usec - start.tv_usec) / 1e6) *
             FREQUENCY;

    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  gettimeofday(&start, NULL);
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies);
  }
  gettimeofday(&end, NULL);

  return (double)((end.tv_sec - start.tv_sec) +
                  (end.tv_usec - start.tv_usec) / 1e6) /
         num_runs;
}

#else

double gettickcount(Body *bodies, int num_bodies) {
  int i, num_runs;
  double cycles, start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = (double)GetTickCount();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    end = (double)GetTickCount();

    cycles =
        (end - start) * FREQUENCY /
        1e3; // end-start provides a measurement in the order of milliseconds

    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  start = (double)GetTickCount();
  for (i = 0; i < num_runs; ++i) {
    comp(A, B, n);
  }
  end = (double)GetTickCount();

  return (end - start) / num_runs;
}

double queryperfcounter(Body *bodies, int num_bodies, LARGE_INTEGER f) {
  int i, num_runs;
  double cycles;
  LARGE_INTEGER start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    QueryPerformanceCounter(&start);
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies);
    }
    QueryPerformanceCounter(&end);

    cycles = (double)(end.QuadPart - start.QuadPart);

    // Same as in c_clock: CYCLES_REQUIRED should be expressed accordingly to
    // the order of magnitude of f
    if (cycles >= CYCLES_REQUIRED / (FREQUENCY / f.QuadPart))
      break;

    num_runs *= 2;
  }
#endif

  QueryPerformanceCounter(&start);
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies);
  }
  QueryPerformanceCounter(&end);

  return (double)(end.QuadPart - start.QuadPart) / num_runs;
}

#endif

int main(int argc, char **argv) {
  if (argc != 2) {
    printf("usage: FW <n>\n");
    return -1;
  }
  int n = atoi(argv[1]);
  printf("n=%d \n", n);
  srand(0);
  Body *bodies = (Body *)malloc(n * sizeof(Body));

  fill_space(bodies, n);

  test(&comp, &comp, bodies, n);

  long long cycles = 0;

#ifdef __x86_64__
  double r = rdtsc(bodies, n);
  printf("RDTSC instruction:\n %lf cycles measured => %lf seconds, assuming "
         "frequency is %lf MHz. (change in source file if different)\n\n",
         r, r / (FREQUENCY), (FREQUENCY) / 1e6);
  cycles = ceil(r);
#endif

#ifdef __aarch64__
#ifndef PMU
  double v = rdvct(bodies, n);
  printf("VCT instruction:\n %lf cycles measured => %lf seconds, assuming "
         "frequency of the VCT clock is %lf MHz. \n\n",
         v, v / (FREQUENCY), (FREQUENCY) / 1e6);
  cycles = ceil(v);
#endif

#ifdef PMU
  // This requires sudo on macOS
  double p = rdpmu(bodies, n);
  printf("PMU instruction:\n %lf cycles measured => %lf seconds, assuming "
         "frequency is %lf MHz. (change in source file if different)\n\n",
         p, p / (FREQUENCY), (FREQUENCY) / 1e6);
  cycles = ceil(p);
#endif

#endif

  // double c = c_clock(bodies, n);
  // printf("C clock() function:\n %lf cycles measured. On some systems, this "
  //        "number seems to be actually computed from a timer in seconds then "
  //        "transformed into clock ticks using the variable CLOCKS_PER_SEC. "
  //        "Unfortunately, it appears that CLOCKS_PER_SEC is sometimes set "
  //        "improperly. (According to this variable, your computer should be "
  //        "running at %lf MHz). In any case, dividing by this value should give "
  //        "a correct timing: %lf seconds. \n\n",
  //        c, (double)CLOCKS_PER_SEC / 1e6, c / CLOCKS_PER_SEC);

#ifndef WIN32
  double t = timeofday(bodies, n);
  printf("C gettimeofday() function:\n %lf seconds measured\n\n", t);
#else
  LARGE_INTEGER f;
  double t = gettickcount(bodies, n);
  printf("Windows getTickCount() function:\n %lf milliseconds measured\n\n", t);

  QueryPerformanceFrequency((LARGE_INTEGER *)&f);

  double p = queryperfcounter(bodies, n, f);
  printf("Windows QueryPerformanceCounter() function:\n %lf cycles measured => "
         "%lf seconds, with reported CPU frequency %lf MHz\n\n",
         p, p / f.QuadPart, (double)f.QuadPart / 1000);
#endif

printf("cycles: %llu\n", cycles);

  return 0;
}
