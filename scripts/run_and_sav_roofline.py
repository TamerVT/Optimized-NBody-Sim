#!/usr/bin/env python3
import subprocess
import re
import csv

# Configuration
EXECUTABLE = "./PolarBarnesHut_max"
EXECUTABLE_FLOP = EXECUTABLE + "_flop"
COMMON_ARGS = ["-f", "../data/datasets_01/clusters_5000000_01.ic"]
OUTPUT_CSV = "results_base.csv"

# Regex patterns to extract numbers
RE_FLOPS = re.compile(r"Average flops over \d+ iterations:\s*([\d.]+)")
RE_BYTES = re.compile(r"Average bytes over \d+ iterations:\s*([\d.]+)")
RE_CYCLES = re.compile(r"Cycles:\s*(\d+)")
RE_INSTR = re.compile(r"Instructions:\s*(\d+)")

def run_test(n, implementation):
    cmd = ["sudo", EXECUTABLE_FLOP] + COMMON_ARGS + ["-n", str(n)] + ["-i", implementation]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout + proc.stderr

    flops = bytes_count = cycles = instr = None

    m = RE_FLOPS.search(out)
    if m:
        flops = float(m.group(1))

    m = RE_BYTES.search(out)
    if m:
        bytes_count = float(m.group(1))

    if flops is None or bytes_count is None:  # Fixed: was "bytes is None"
        raise RuntimeError(f"Failed to parse output for n={n}\nOutput was:\n{out}")

    cmd = ["sudo", EXECUTABLE] + COMMON_ARGS + ["-n", str(n)] + ["-i", implementation]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout + proc.stderr

    m = RE_CYCLES.search(out)
    if m:
        cycles = int(m.group(1))
    m = RE_INSTR.search(out)
    if m:
        instr = int(m.group(1))

    if cycles is None or instr is None:
        raise RuntimeError(f"Failed to parse output for n={n}\nOutput was:\n{out}")

    return flops, bytes_count, cycles, instr


def main():
    # Prepare CSV
    with open(OUTPUT_CSV, "w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(["implementation", "n_bodies", "flops_avg", "bytes_avg", "cycles", "instructions"])

        # Sweep n from 100k to 1m
        for implementation in ['base', 'v8']:
            # for i in range(10, 21, 1):
            for i in range(10, 19, 1):
                n = 2 ** i
                print(f"Running implementation {implementation} for n = {n}...", end="", flush=True)
                flops, bytes_count, cycles, instr = run_test(n, implementation)
                writer.writerow([implementation, n, flops, bytes_count, cycles, instr])
                print(" done.")

    print(f"\nAll results written to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
