# Making a gravity simulation 24 times faster

Simulating how thousands of bodies attract each other is slow: done directly, every body needs the force from every other body.
The Barnes-Hut method groups distant bodies in a tree. We took a working C version of it and rewrote it in twelve steps, measuring each one.
The best version runs **up to 24x faster on x86 (AVX2)** and **up to 12x faster on ARM (NEON)**, in double precision.

![Speed-up of each version on x86 and ARM](docs/speedup.png)

Team project for Advanced Systems Lab, ETH Zurich, spring 2025. [Report (8 pages)](docs/report.pdf) · [Slides](docs/slides.pdf)

## What made it faster

| Version | Change |
|---|---|
| v1 | Many bodies walk through the tree together, using SIMD |
| v2 to v4 | Algebra instead of sines and cosines, one block of memory for the whole tree, repeated terms computed once |
| v5, v6 | Larger groups of bodies, bounding boxes computed in advance |
| v7, v8 | Data arranged to fit cache lines, prefetching, the tree stored as one array. **v8 is the best double-precision version** |
| v9 | v8 without SIMD, to see what SIMD adds: still up to 8.5x on x86 and 8x on ARM |
| v10 | v8 with a vectorized tree build |
| v11, v12 | Single precision. Faster still, but less exact, so not counted in the numbers above |

Speed-ups are CPU cycles for one million bodies compared with our own starting version, same compiler settings, one run each, on an Intel Core i5-10500T and an Apple M4 Pro. The measurements are in [`results/`](results).

## Build and run

```bash
git clone --recursive https://github.com/TamerVT/Optimized-NBody-Sim.git
cd Optimized-NBody-Sim/BH && mkdir -p build && cd build && cmake .. && make
./PolarBarnesHut_max --random -n 8192 -i v8        # run one version
./PolarBarnesHut_max --random -t -n 8192 -i v8     # check its forces against the starting version
```

Cycle counts on Linux need `sudo sysctl kernel.perf_event_paranoid=1`. `scripts/cli_benchmark.py` compares several versions, `scripts/nbody_initgen.py` creates input files and `scripts/plot_speedup.py` draws the chart above.

## Team

Cédric Laubacher, Joël Birrer, Richard Braun and Tamer van Teeffelen.

Tamer's part: the move from trigonometry to algebra (v2), the largest single step on x86 (1.6x to 7.2x), the memory and precomputation changes (v3, v4) and the single-precision version (v11).
