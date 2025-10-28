# Optimized Spherical Barnes-Hut N-Body Simulation

This project is a high-performance C++ implementation of the Barnes-Hut algorithm for N-body simulations, specifically adapted for spherical coordinates.

The Barnes-Hut algorithm approximates the $O(n^2)$ all-pairs N-body problem with a more tractable $O(n \log n)$ hierarchical method. This implementation focuses on overcoming the performance bottlenecks of canonical pointer-based octrees, such as poor data locality, memory stalls from pointer-chasing, and difficulty with SIMD vectorization.

## Key Optimizations

This implementation includes a series of sequential optimizations to maximize performance on modern CPU architectures.

1) **FLOP Reduction:** Expensive trigonometric functions (e.g., `arccos`, `sin`, `cos`) are replaced with faster algebraic and geometric equivalents. Loop-invariant values, like node bounding boxes and trigonometric components for force projection, are precomputed.
2) **Memory Layout Optimization:** The standard `PolarNode` struct fields are reordered to group frequently accessed data (like `is_leaf` flags) onto a single cache line, reducing memory latency.
3) **Tree Linearization:** The conventional pointer-based octree is "flattened" into a contiguous, array-based representation before the force calculation phase. This eliminates pointer-chasing in favor of predictable array indexing, dramatically improving data locality and cache utilization.
4) **Blocked Tree Traversal:** A blocked traversal strategy is used to process multiple bodies against a single tree node simultaneously, further improving cache use.
5) **SIMD Vectorization:** The core force calculation logic is explicitly vectorized using the **SIMDe (SIMD Everywhere)** library. This allows a single set of intrinsics-based code to compile efficiently for both x86 (AVX2) and ARM (NEON) instruction sets, handling control-flow divergence with mask-based execution.

## How to Build

The project is built using CMake.

```bash
# 1. Create a build directory
mkdir -p BH/build

# 2. Navigate into it
cd BH/build

# 3. Configure the build with CMake
cmake ..

# 4. Compile the project
make
```

This will create the main executable, `PolarBarnesHut_max`, in the `BH/build` directory.

## How to Run

After building, you can run the simulation from the `BH/build` directory.

### Run Tests
Runs the program in test mode (`-t`) for a specific implementation (`-i`).

```bash
./PolarBarnesHut_max --random -t -n 8192 -i v12
```

## Run a Simulation

Runs the "base" implementation with 8192 bodies.

```bash
./PolarBarnesHut_max --random -n 8192 -i base
```

## Run Benchmarks

Uses the provided Python script to benchmark multiple implementations and body counts.

```bash
python3 ../../scripts/cli_benchmark.py ./PolarBarnesHut_max \
  --implementations base v1 v2 v3 v4 v5 v6 v7 v8 v9 v10 v11 v12 flops_opt \
  --bodies 1000 5000 10000 25000 50000 \
  --iterations 2 --no-sudo
```

## Performance Results

Benchmarks were conducted on two primary platforms, showing significant speedup over the unoptimized baseline implementation. The full details can be viewed in the report: "39-report.pdf".

* **x86 (Intel Core i5-10500T @ 3.8 GHz - AVX2)**
    * **Best Scalar:** Up to **8.5x** speedup (from FLOP reduction and memory optimizations).
    * **Best Vectorized:** Up to **24x** total speedup (scalar + SIMD optimizations).

* **ARM (Apple M4 Pro - NEON)**
    * **Best Scalar:** Up to **8x** speedup.
    * **Best Vectorized:** Up to **12x** total speedup.

The speedup increases with the problem size (number of bodies), as more time is spent in the highly-optimized force calculation loops. The x86 platform sees a larger gain from vectorization due to its wider 256-bit AVX2 vectors compared to ARM's 128-bit NEON.
