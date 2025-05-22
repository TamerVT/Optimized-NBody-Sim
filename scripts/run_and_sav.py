#!/usr/bin/env python3
import subprocess
import re
import csv

# Configuration
EXECUTABLE = "./../BH/build/PolarBarnesHut_flop"
COMMON_ARGS = ["-c", "-f", "../BH/data/datasets_01/sphere_5000000_01.ic", "-i", "calculate_forces"]
OUTPUT_CSV = "results_base.csv"

# Regex patterns to extract numbers
RE_FLOPS = re.compile(r"Average flops over \d+ iterations:\s*([\d.]+)")
RE_CYCLES = re.compile(r"Cycles:\s*(\d+)")
RE_INSTR = re.compile(r"Instructions:\s*(\d+)")

def run_test(n):
    """Run the executable with given n_bodies, return (flops, cycles, instr)."""
    cmd = [EXECUTABLE] + COMMON_ARGS + ["-n", str(n)]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout + proc.stderr

    flops = cycles = instr = None

    m = RE_FLOPS.search(out)
    if m:
        flops = float(m.group(1))
    m = RE_CYCLES.search(out)
    if m:
        cycles = int(m.group(1))
    m = RE_INSTR.search(out)
    if m:
        instr = int(m.group(1))

    if flops is None or cycles is None or instr is None:
        raise RuntimeError(f"Failed to parse output for n={n}\nOutput was:\n{out}")

    return flops, cycles, instr

def main():
    # Prepare CSV
    with open(OUTPUT_CSV, "w", newline="") as csvfile:
        writer = csv.writer(csvfile)
        writer.writerow(["n_bodies", "flops_avg", "cycles", "instructions"])
        
        # Sweep n from 100k to 1m
        for n in range(100_000, 1_000_001, 100_000):
        #for n in range(10):
            print(f"Running for n = {n}...", end="", flush=True)
            flops, cycles, instr = run_test(n)
            writer.writerow([n, flops, cycles, instr])
            print(" done.")

    print(f"\nAll results written to {OUTPUT_CSV}")

if __name__ == "__main__":
    main()
