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

void comp(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
    calculate_forces(bodies, num_bodies, fx, fy, fz);
}

/*
 * Test function
 */

void test(void (*func_a)(Body_cartesian *bodies, int n, double *fx, double *fy, double *fz), void (*func_b)(Body_cartesian *bodies, int n, double *fx, double *fy, double *fz), Body_cartesian *bodies, int n) {

    double *fx_a = malloc(n * sizeof(double));
    double *fy_a = malloc(n * sizeof(double));
    double *fz_a = malloc(n * sizeof(double));
    double *fx_b = malloc(n * sizeof(double));
    double *fy_b = malloc(n * sizeof(double));
    double *fz_b = malloc(n * sizeof(double));

    func_a(bodies, n, fx_a, fy_a, fz_a);
    func_b(bodies, n, fx_b, fy_b, fz_b);

    // calculate differences
    for (int i = 0; i < n; i++) {
        double diff_x = fx_a[i] - fx_b[i];
        double diff_y = fy_a[i] - fy_b[i];
        double diff_z = fz_a[i] - fz_b[i];

        if (diff_x > 1e-6 || diff_x < -1e-6) {
            printf("Error at %d %d: %lf != %lf\n", i, 0, fx_a[i], fx_b[i]);
            return;
        }
        if (diff_y > 1e-6 || diff_y < -1e-6) {
            printf("Error at %d %d: %lf != %lf\n", i, 1, fy_a[i], fy_b[i]);
            return;
        }
        if (diff_z > 1e-6 || diff_z < -1e-6) {
            printf("Error at %d %d: %lf != %lf\n", i, 2, fz_a[i], fz_b[i]);
            return;
        }
    }

    free(fx_a);
    free(fy_a);
    free(fz_a);
    free(fx_b);
    free(fy_b);
    free(fz_b);
}

/*
 * Timing function based on the TimeStep Counter of the CPU.
 */
#ifdef __x86_64__
double rdtsc(Body_cartesian *bodies, int num_bodies) {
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
double rdvct(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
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
      comp(bodies, num_bodies, fx, fy, fz);
    }
    cycles = stop_vct(start);

    if (cycles >= CYCLES_REQUIRED)
      break;

    num_runs *= 2;
  }
#endif

  start = start_vct();
  for (i = 0; i < num_runs; ++i) {
    comp(bodies, num_bodies, fx, fy, fz);
  }

  cycles = stop_vct(start) / num_runs;
  return (double)cycles;
}

#ifdef PMU
double rdpmu(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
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
      comp(bodies, num_bodies, fx, fy, fz);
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
    comp(bodies, num_bodies, fx, fy, fz);
  }

  endperf = kperf_get_counters();
  double cycles = (endperf.cycles - startperf.cycles) / num_runs;
  return (double)cycles;
}
#endif

#endif

double c_clock(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
  int i, num_runs;
  double cycles;
  clock_t start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = clock();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies, fx, fy, fz);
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
    comp(bodies, num_bodies, fx, fy, fz);
  }
  end = clock();

  return (double)(end - start) / num_runs;
}

#ifndef WIN32
double timeofday(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
  int i, num_runs;
  double cycles;
  struct timeval start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    gettimeofday(&start, NULL);
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies, fx, fy, fz);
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
    comp(bodies, num_bodies, fx, fy, fz);
  }
  gettimeofday(&end, NULL);

  return (double)((end.tv_sec - start.tv_sec) +
                  (end.tv_usec - start.tv_usec) / 1e6) /
         num_runs;
}

#else

double gettickcount(Body_cartesian *bodies, int num_bodies, double *fx, double *fy, double *fz) {
  int i, num_runs;
  double cycles, start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    start = (double)GetTickCount();
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies, fx, fy, fz);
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
    comp(bodies, num_bodies, fx, fy, fz);
  }
  end = (double)GetTickCount();

  return (end - start) / num_runs;
}

double queryperfcounter(Body_cartesian *bodies, int num_bodies, LARGE_INTEGER f, double *fx, double *fy, double *fz) {
  int i, num_runs;
  double cycles;
  LARGE_INTEGER start, end;

  num_runs = NUM_RUNS;
#ifdef CALIBRATE
  while (num_runs < (1 << 14)) {
    QueryPerformanceCounter(&start);
    for (i = 0; i < num_runs; ++i) {
      comp(bodies, num_bodies, fx, fy, fz);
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
    comp(bodies, num_bodies, fx, fy, fz);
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
  Body_cartesian *bodies = (Body_cartesian *)malloc(n * sizeof(Body_cartesian));

  fill_space_cartesian(bodies, n);

  test(&comp, &comp, bodies, n);

  double *fx = (double *)malloc(n * sizeof(double));
  double *fy = (double *)malloc(n * sizeof(double));
  double *fz = (double *)malloc(n * sizeof(double));

  long long cycles = 0;

#ifdef __x86_64__
  double r = rdtsc(bodies, n, fx, fy, fz);
  printf("RDTSC instruction:\n %lf cycles measured => %lf seconds, assuming "
         "frequency is %lf MHz. (change in source file if different)\n\n",
         r, r / (FREQUENCY), (FREQUENCY) / 1e6);
  cycles = ceil(r);
#endif

#ifdef __aarch64__
#ifndef PMU
  double v = rdvct(bodies, n, fx, fy, fz);
  printf("VCT instruction:\n %lf cycles measured => %lf seconds, assuming "
         "frequency of the VCT clock is %lf MHz. \n\n",
         v, v / (FREQUENCY), (FREQUENCY) / 1e6);
  cycles = ceil(v);
#endif

#ifdef PMU
  // This requires sudo on macOS
  double p = rdpmu(bodies, n, fx, fy, fz);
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
  double t = timeofday(bodies, n, fx, fy, fz);
  printf("C gettimeofday() function:\n %lf seconds measured\n\n", t);
#else
  LARGE_INTEGER f;
  double t = gettickcount(bodies, n, fx, fy, fz);
  printf("Windows getTickCount() function:\n %lf milliseconds measured\n\n", t);

  QueryPerformanceFrequency((LARGE_INTEGER *)&f);

  double p = queryperfcounter(bodies, n, f, fx, fy, fz);
  printf("Windows QueryPerformanceCounter() function:\n %lf cycles measured => "
         "%lf seconds, with reported CPU frequency %lf MHz\n\n",
         p, p / f.QuadPart, (double)f.QuadPart / 1000);
#endif

    free(fx);
    free(fy);
    free(fz);

    printf("cycles: %llu\n", cycles);

  return 0;
}
