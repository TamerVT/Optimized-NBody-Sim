# Optimized Barnes-Hut N-body simulation

A C/C++ Barnes-Hut simulation in spherical coordinates, up to **24x faster on x86 (AVX2)** and **12x on ARM (NEON)** than our baseline.
Team project for the Advanced Systems Lab at ETH Zurich, spring 2025. Full report: [39_report.pdf](39_report.pdf).

![Speed-up of each optimization step on x86 and ARM](docs/speedup.png)

## What made it faster

| Version | Change |
|---|---|
| v1 | Many bodies traverse the tree together (blocked traversal) with SIMD |
| v2 to v4 | Trigonometric functions replaced by algebra, arena allocator, precomputed terms |
| v5, v6 | Larger blocks, precomputed bounding boxes |
| v7, v8 | Leaf flags on one cache line, prefetching, tree stored as one array |
| v9 | v8 without SIMD: the best scalar version, up to 8.5x on x86 and 8x on ARM |
| v10 | v8 with vectorized tree insertion |
| v11, v12 | Iterative traversal in single precision with approximate reciprocal square roots. Faster still, but not comparable with the double-precision baseline, so not in the numbers above |

## Build and run

```bash
git clone --recursive https://github.com/TamerVT/Optimized-NBody-Sim.git
cd Optimized-NBody-Sim/BH && mkdir -p build && cd build && cmake .. && make
./PolarBarnesHut_max --random -n 8192 -i v8        # run one version
./PolarBarnesHut_max --random -t -n 8192 -i v8     # compare its forces with the baseline
```

Cycle counts need access to performance counters on Linux: `sudo sysctl kernel.perf_event_paranoid=1`.
Create input files with `scripts/nbody_initgen.py`.

`python3 scripts/cli_benchmark.py --help` (run from the repository root) benchmarks several versions. `uv run scripts/plot_speedup.py` redraws the chart from `plots/out_*.csv`.

Measured in CPU cycles on an Intel Core i5-10500T and an Apple M4 Pro.

## Team

Cédric Laubacher, Joël Birrer, Richard Braun and Tamer van Teeffelen wrote the report; the contributor list shows everyone with commits here.

Tamer's part: the switch from trigonometry to algebra (v2), which took the x86 speed-up from 1.6x to 7.2x, the arena allocator and
precomputed terms (v3, v4), and the single-precision SIMD version (v11).
