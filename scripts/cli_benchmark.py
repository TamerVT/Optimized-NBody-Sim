#!/usr/bin/env python3
"""
Benchmark script for PolarBarnesHut binary.
Runs the binary with different parameters and implementations,
comparing performance between implementations.
"""

import subprocess
import re
import argparse
import sys
import csv
import os
from typing import List, Optional
from dataclasses import dataclass
import statistics
from collections import defaultdict

@dataclass
class BenchmarkResult:
    """Container for benchmark results"""
    n_bodies: int
    iterations: int
    implementation: str
    cycles: List[int]
    instructions: List[int]
    avg_cycles: float
    avg_instructions: float
    std_cycles: float
    std_instructions: float
    avg_flops: Optional[float] = None
    avg_bytes: Optional[float] = None

class BenchmarkRunner:
    def __init__(self, binary_path: str, use_sudo: bool = True):
        self.binary_path = binary_path
        self.use_sudo = use_sudo

    def run_single_benchmark(self, n_bodies: int, iterations: int,
                           implementation: str = "base",
                           file_path: Optional[str] = None,
                           extra_args: Optional[List[str]] = None) -> Optional[BenchmarkResult]:
        """Run a single benchmark configuration"""
        cmd = []
        if self.use_sudo:
            cmd.append('sudo')

        cmd.extend([
            self.binary_path,
            '-n', str(n_bodies),
            '--iterations', str(iterations)
        ])

        # Add file or random flag
        if file_path:
            cmd.extend(['-f', file_path])
        else:
            cmd.append('-r')

        # Add implementation flag if not default
        if implementation != "base":
            cmd.extend(['-i', implementation])

        if extra_args:
            cmd.extend(extra_args)

        try:
            print(f"Running: {' '.join(cmd)}")
            result = subprocess.run(cmd, capture_output=True, text=True, timeout=6000)

            if result.returncode != 0:
                print(f"Error running benchmark: {result.stderr}")
                return None

            return self._parse_output(result.stdout, n_bodies, iterations, implementation)

        except subprocess.TimeoutExpired:
            print(f"Benchmark timed out for n={n_bodies}, impl={implementation}")
            return None
        except Exception as e:
            print(f"Error running benchmark: {e}")
            return None

    def _parse_output(self, output: str, n_bodies: int, iterations: int,
                     implementation: str) -> Optional[BenchmarkResult]:
        """Parse the output from the binary"""
        lines = output.strip().split('\n')

        # Find the line with ===== and start parsing from there
        start_parsing = False
        relevant_lines = []

        for line in lines:
            if '=====' in line:
                start_parsing = True
                continue
            if start_parsing:
                relevant_lines.append(line)

        # If no ===== found, use all lines (backward compatibility)
        if not relevant_lines:
            relevant_lines = lines

        cycles = []
        instructions = []
        avg_flops = None
        avg_bytes = None

        # Parse individual cycle/instruction lines
        cycle_pattern = re.compile(r'Cycles:\s*(\d+),\s*Instructions:\s*(\d+)')

        for line in relevant_lines:
            match = cycle_pattern.search(line)
            if match:
                cycles.append(int(match.group(1)))
                instructions.append(int(match.group(2)))

        # Parse average flops line
        flops_pattern = re.compile(r'Average flops over \d+ iterations:\s*([\d.]+)')
        for line in relevant_lines:
            match = flops_pattern.search(line)
            if match:
                avg_flops = float(match.group(1))
                break

        # Parse average bytes line
        bytes_pattern = re.compile(r'Average bytes over \d+ iterations:\s*([\d.]+)')
        for line in relevant_lines:
            match = bytes_pattern.search(line)
            if match:
                avg_bytes = float(match.group(1))
                break

        if not cycles or len(cycles) != iterations:
            print(f"Warning: Expected {iterations} measurements, got {len(cycles)}")
            if not cycles:
                return None

        return BenchmarkResult(
            n_bodies=n_bodies,
            iterations=iterations,
            implementation=implementation,
            cycles=cycles,
            instructions=instructions,
            avg_cycles=statistics.mean(cycles),
            avg_instructions=statistics.mean(instructions),
            std_cycles=statistics.stdev(cycles) if len(cycles) > 1 else 0.0,
            std_instructions=statistics.stdev(instructions) if len(instructions) > 1 else 0.0,
            avg_flops=avg_flops,
            avg_bytes=avg_bytes
        )

def format_number(num: float) -> str:
    """Format large numbers with appropriate suffixes"""
    if num >= 1e12:
        return f"{num/1e12:.2f}T"
    elif num >= 1e9:
        return f"{num/1e9:.2f}G"
    elif num >= 1e6:
        return f"{num/1e6:.2f}M"
    elif num >= 1e3:
        return f"{num/1e3:.2f}K"
    else:
        return f"{num:.0f}"

def natural_sort_key(text: str):
    """Generate a key for natural sorting that handles numbers properly"""
    def convert(part):
        return int(part) if part.isdigit() else part.lower()
    return [convert(c) for c in re.split(r'(\d+)', text)]

def format_percentage(value: float, reference: float) -> str:
    """Format percentage change"""
    if reference == 0:
        return "N/A"
    change = ((value - reference) / reference) * 100
    sign = "+" if change > 0 else ""
    return f"{sign}{change:.1f}%"

def print_results_table(results: List[BenchmarkResult]):
    """Print results in a formatted table with implementation comparison"""
    if not results:
        print("No results to display")
        return

    # Group results by body count
    results_by_bodies = defaultdict(list)
    for result in results:
        results_by_bodies[result.n_bodies].append(result)

    # Sort each group by implementation name for consistent ordering (natural sort)
    for body_count in results_by_bodies:
        results_by_bodies[body_count].sort(key=lambda x: natural_sort_key(x.implementation))

    print("\n" + "="*130)
    print("BENCHMARK RESULTS BY IMPLEMENTATION")
    print("="*130)

    for n_bodies in sorted(results_by_bodies.keys()):
        body_results = results_by_bodies[n_bodies]

        print(f"\n{n_bodies:,} BODIES:")
        print("-" * 110)

        # Table headers - added Speedup column
        headers = ['Implementation', 'Avg Cycles', 'Cycle Δ%', 'Speedup', 'Avg Instructions', 'Instr Δ%', 'IPC', 'Avg FLOPs', 'Avg Bytes', 'Std Dev']
        col_widths = [max(len(h), 12) for h in headers]

        # Calculate column widths
        for result in body_results:
            ipc = result.avg_instructions / result.avg_cycles if result.avg_cycles > 0 else 0
            cv_cycles = (result.std_cycles / result.avg_cycles * 100) if result.avg_cycles > 0 else 0

            row_data = [
                result.implementation,
                format_number(result.avg_cycles),
                "baseline",  # Will be calculated below
                "1.00x",     # Will be calculated below
                format_number(result.avg_instructions),
                "baseline",  # Will be calculated below
                f"{ipc:.3f}",
                format_number(result.avg_flops) if result.avg_flops else "N/A",
                format_number(result.avg_bytes) if result.avg_bytes else "N/A",
                f"{cv_cycles:.1f}%"
            ]

            for i, data in enumerate(row_data):
                col_widths[i] = max(col_widths[i], len(str(data)))

        # Print header
        header_row = " | ".join(h.ljust(w) for h, w in zip(headers, col_widths))
        print(header_row)
        print("-" * len(header_row))

        # Use first implementation as baseline (typically "base")
        baseline = body_results[0]

        # Print data rows
        for i, result in enumerate(body_results):
            ipc = result.avg_instructions / result.avg_cycles if result.avg_cycles > 0 else 0
            cv_cycles = (result.std_cycles / result.avg_cycles * 100) if result.avg_cycles > 0 else 0

            # Calculate percentage changes and speedup from baseline
            if i == 0:  # Baseline row
                cycle_change = "baseline"
                instr_change = "baseline"
                speedup = "1.00x"
            else:
                cycle_change = format_percentage(result.avg_cycles, baseline.avg_cycles)
                instr_change = format_percentage(result.avg_instructions, baseline.avg_instructions)
                # Speedup = baseline_cycles / current_cycles
                speedup_value = baseline.avg_cycles / result.avg_cycles if result.avg_cycles > 0 else 0
                speedup = f"{speedup_value:.2f}x"

            row_data = [
                result.implementation.ljust(col_widths[0]),
                format_number(result.avg_cycles).ljust(col_widths[1]),
                cycle_change.ljust(col_widths[2]),
                speedup.ljust(col_widths[3]),
                format_number(result.avg_instructions).ljust(col_widths[4]),
                instr_change.ljust(col_widths[5]),
                f"{ipc:.3f}".ljust(col_widths[6]),
                (format_number(result.avg_flops) if result.avg_flops else "N/A").ljust(col_widths[7]),
                (format_number(result.avg_bytes) if result.avg_bytes else "N/A").ljust(col_widths[8]),
                f"{cv_cycles:.1f}%".ljust(col_widths[9])
            ]
            print(" | ".join(row_data))

    print("="*130)

def print_implementation_summary(results: List[BenchmarkResult]):
    """Print a summary comparing implementations across all body counts"""
    if len(results) < 2:
        return

    # Group by implementation
    impl_results = defaultdict(list)
    for result in results:
        impl_results[result.implementation].append(result)

    implementations = list(impl_results.keys())
    if "base" in implementations:
        # Make default the baseline
        baseline_impl = "base"
    else:
        baseline_impl = implementations[0]

    other_impls = [impl for impl in implementations if impl != baseline_impl]

    if not other_impls:
        return

    print("\nIMPLEMENTATION COMPARISON SUMMARY:")
    print("="*80)
    print(f"Baseline: {baseline_impl}")
    print()

    for impl in other_impls:
        baseline_results = impl_results[baseline_impl]
        impl_results_list = impl_results[impl]

        # Match results by body count
        cycle_improvements = []
        instr_improvements = []
        speedups = []

        for base_result in baseline_results:
            matching_result = next((r for r in impl_results_list if r.n_bodies == base_result.n_bodies), None)
            if matching_result:
                cycle_change = (matching_result.avg_cycles - base_result.avg_cycles) / base_result.avg_cycles * 100
                instr_change = (matching_result.avg_instructions - base_result.avg_instructions) / base_result.avg_instructions * 100
                speedup = base_result.avg_cycles / matching_result.avg_cycles if matching_result.avg_cycles > 0 else 0

                cycle_improvements.append(cycle_change)
                instr_improvements.append(instr_change)
                speedups.append(speedup)

        if cycle_improvements:
            avg_cycle_change = statistics.mean(cycle_improvements)
            # avg_instr_change = statistics.mean(instr_improvements)
            avg_speedup = statistics.mean(speedups)

            print(f"{impl}:")
            print(f"  Average cycle change: {avg_cycle_change:+.1f}%")
            # print(f"  Average instruction change: {avg_instr_change:+.1f}%")
            print(f"  Average speedup: {avg_speedup:.2f}x")

            if avg_speedup > 1.0:
                print(f"  → {avg_speedup:.2f}x faster on average")
            elif avg_speedup < 1.0:
                print(f"  → {1/avg_speedup:.2f}x slower on average")
            else:
                print("  → Same performance on average")
            print()

def extract_binary_suffix(binary_path: str) -> str:
    """Extract suffix from binary filename (e.g., 'PolarBarnesHut_opt' -> 'opt')"""
    filename = os.path.basename(binary_path)
    # Remove extension if present
    filename = os.path.splitext(filename)[0]
    # Split by underscore and take the last part, or use 'base' if no underscore
    parts = filename.split('_')
    if len(parts) > 1:
        suffix = parts[-1]
        # If suffix is 'flop', include the second to last suffix as well
        if suffix == 'flop' and len(parts) > 2:
            return f"{parts[-2]}_{suffix}"
        return suffix
    else:
        return 'base'

def write_single_result_to_csv(result: BenchmarkResult, binary_path: str, csv_path: str, write_header: bool = False):
    """Write a single benchmark result to CSV file"""
    binary_suffix = extract_binary_suffix(binary_path)

    with open(csv_path, 'a', newline='') as csvfile:
        fieldnames = [
            'binary_suffix', 'n_bodies', 'iterations', 'implementation',
            'avg_cycles', 'std_cycles', 'avg_instructions', 'std_instructions',
            'ipc', 'avg_flops', 'avg_bytes'
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        # Write header if requested
        if write_header:
            writer.writeheader()

        ipc = result.avg_instructions / result.avg_cycles if result.avg_cycles > 0 else 0
        writer.writerow({
            'binary_suffix': binary_suffix,
            'n_bodies': result.n_bodies,
            'iterations': result.iterations,
            'implementation': result.implementation,
            'avg_cycles': result.avg_cycles,
            'std_cycles': result.std_cycles,
            'avg_instructions': result.avg_instructions,
            'std_instructions': result.std_instructions,
            'ipc': ipc,
            'avg_flops': result.avg_flops if result.avg_flops is not None else '',
            'avg_bytes': result.avg_bytes if result.avg_bytes is not None else ''
        })

def write_results_to_csv(results: List[BenchmarkResult], binary_path: str, csv_path: str, overwrite: bool = False):
    """Write benchmark results to CSV file"""
    if not results:
        print("No results to write to CSV")
        return

    binary_suffix = extract_binary_suffix(binary_path)

    # Check if file exists to determine if we need to write header
    file_exists = os.path.exists(csv_path)
    mode = 'w' if overwrite else 'a'

    with open(csv_path, mode, newline='') as csvfile:
        fieldnames = [
            'binary_suffix', 'n_bodies', 'iterations', 'implementation',
            'avg_cycles', 'std_cycles', 'avg_instructions', 'std_instructions',
            'ipc', 'avg_flops', 'avg_bytes'
        ]
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)

        # Write header if overwriting or if file didn't exist
        if overwrite or not file_exists:
            writer.writeheader()
        for result in results:
            ipc = result.avg_instructions / result.avg_cycles if result.avg_cycles > 0 else 0
            writer.writerow({
                'binary_suffix': binary_suffix,
                'n_bodies': result.n_bodies,
                'iterations': result.iterations,
                'implementation': result.implementation,
                'avg_cycles': result.avg_cycles,
                'std_cycles': result.std_cycles,
                'avg_instructions': result.avg_instructions,
                'std_instructions': result.std_instructions,
                'ipc': ipc,
                'avg_flops': result.avg_flops if result.avg_flops is not None else '',
                'avg_bytes': result.avg_bytes if result.avg_bytes is not None else ''
            })

    print(f"Results written to {csv_path}")

def main():
    parser = argparse.ArgumentParser(description='Benchmark PolarBarnesHut binary with implementation comparison')
    parser.add_argument('binary', help='Path to the binary to benchmark')
    parser.add_argument('--file', help='Path to file containing bodies')
    parser.add_argument('--no-sudo', action='store_true', help='Don\'t use sudo')
    parser.add_argument('--iterations', type=int, default=1, help='Number of iterations per test')
    parser.add_argument('--bodies', type=int, nargs='+',
                       default=[100, 5000],
                       help='List of body counts to test')
    parser.add_argument('--implementations', nargs='+',
                       default=["base", "blocked_traversal"],
                       help='List of implementations to test (use "base" for no -i flag)')
    parser.add_argument('--extra-args', nargs='*', help='Extra arguments to pass to binary')
    parser.add_argument('--csv', help='Write results to CSV file (provide filename)')
    parser.add_argument('--csv-overwrite', action='store_true', help='Overwrite CSV file instead of appending')

    args = parser.parse_args()

    runner = BenchmarkRunner(args.binary, use_sudo=not args.no_sudo)
    results = []

    print("Running benchmarks:")
    print(f"  Binary: {args.binary}")
    print(f"  Iterations: {args.iterations}")
    print(f"  Body counts: {args.bodies}")
    print(f"  Implementations: {args.implementations}")
    if args.file:
        print(f"  Input file: {args.file}")
    else:
        print("  Using random bodies")
    if args.extra_args:
        print(f"  Extra arguments: {' '.join(args.extra_args)}")
    print()

    # Handle CSV file initialization
    csv_needs_header = False
    if args.csv:
        if args.csv_overwrite or not os.path.exists(args.csv):
            csv_needs_header = True
            if args.csv_overwrite and os.path.exists(args.csv):
                # Clear the file if overwriting
                open(args.csv, 'w').close()
        print(f"  Results will be written to: {args.csv}")

    total_runs = len(args.bodies) * len(args.implementations)
    current_run = 0

    for n_bodies in args.bodies:
        for impl in args.implementations:
            current_run += 1
            print(f"\n[{current_run}/{total_runs}] Benchmarking {n_bodies:,} bodies with {impl}...")

            result = runner.run_single_benchmark(n_bodies, args.iterations, impl,
                                               args.file, args.extra_args)
            if result:
                results.append(result)
                print(f"  Avg cycles: {format_number(result.avg_cycles)} (±{result.std_cycles/result.avg_cycles*100:.1f}%)")
                print(f"  Avg instructions: {format_number(result.avg_instructions)}")
                if result.avg_flops:
                    print(f"  Avg FLOPs: {format_number(result.avg_flops)}")

                # Write result to CSV immediately if requested
                if args.csv:
                    write_single_result_to_csv(result, args.binary, args.csv, csv_needs_header)
                    if csv_needs_header:
                        csv_needs_header = False  # Only write header once
                    print(f"  Result written to {args.csv}")
            else:
                print(f"  Failed to get results for {n_bodies} bodies with {impl}")

    if results:
        print_results_table(results)
        print_implementation_summary(results)

        # Final summary message for CSV
        if args.csv:
            print(f"\nAll results have been written to {args.csv}")
    else:
        print("No successful benchmark runs!")
        sys.exit(1)

if __name__ == '__main__':
    main()
