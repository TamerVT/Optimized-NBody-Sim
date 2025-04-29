#!/usr/bin/env python3

import matplotlib.pyplot as plt
import subprocess
import os
import csv
from statistics import median
import numpy as np


def run_binary(binary_path, num_bodies) -> str:
    result = subprocess.run(['sudo', binary_path, num_bodies], check=False, capture_output=True)

    return result.stdout.decode('utf-8')


def parse_output(text):
    functions_data = {}
    current_function = None

    for line in text.strip().split("\n"):
        line = line.strip()
        if line.startswith("Function "):
            current_function = line.split(" ")[1].strip()[:-1]
            functions_data[current_function] = {}
        elif line.startswith("Avg FLOPs per comp()"):
            functions_data[current_function]["Avg FLOPs per comp()"] = float(line.split(":")[1].strip())
        elif line.startswith("flops/cycle"):
            functions_data[current_function]["flops/cycle"] = float(line.split(":")[1].strip())
        elif line.startswith("cycles"):
            functions_data[current_function]["cycles"] = int(line.split(":")[1].strip())


    return functions_data


def run_benchmarks(binary_path, list_n):
    data_dict: dict = {}

    for num_bodies in list_n:

        result = run_binary(binary_path, str(num_bodies))
        data = parse_output(result)
        data_dict[num_bodies] = data

    return data_dict



def store_results(data, filename='results.csv'):
    with open(filename, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Version', 'N', 'Avg FLOPs per comp()', 'flops/cycle', 'cycles'])
        for n, results in data.items():
            for version, result in results.items():
                writer.writerow([version, n, result['Avg FLOPs per comp()'], result['flops/cycle'], result['cycles']])


def load_results():
    if not os.path.exists('results.csv'):
        return None
    with open('results.csv', 'r') as f:
        reader = csv.reader(f)
        next(reader)
        data = {}
        for row in reader:
            version, n, avg_flops, flops_cycle, cycles = row
            if version not in data:
                data[version] = {}
            data[version][int(n)] = {
                'Avg FLOPs per comp()': float(avg_flops),
                'flops/cycle': float(flops_cycle),
                'cycles': int(cycles)
            }

    return data


# a certain system has different performance characteristics:
# Max flops
# Max FLOPS SIMD
# memory bandwidth
# Name
# L1 cache size
# L2 cache size
# L3 cache size
class System:
    def __init__(self, max_flops, max_flops_simd, memory_bandwidth, name, l1_cache_size, l2_cache_size, l3_cache_size):
        self.max_flops: int = max_flops
        self.max_flops_simd: int = max_flops_simd
        self.memory_bandwidth: float = memory_bandwidth
        self.name: str = name
        self.l1_cache_size: int = l1_cache_size
        self.l2_cache_size: int = l2_cache_size
        self.l3_cache_size: int = l3_cache_size

    def __str__(self):
        return f"System: {self.name}\n\tMax FLOPS: {self.max_flops}\n\tMax FLOPS SIMD: {self.max_flops_simd}\n\tMemory Bandwidth: {self.memory_bandwidth} B/cycle\n\tL1 Cache Size: {self.l1_cache_size} bytes\n\tL2 Cache Size: {self.l2_cache_size} bytes\n\tL3 Cache Size: {self.l3_cache_size} bytes"

def input_size(n, cartesian=True) -> int:
    if cartesian:
        # n bodies with 3 dimensions and a mass (all doubles)
        return n*(3 + 1) * 8
    else:
        return n*(3 + 1) * 8


def max_n_size(system):
    # Calculate the maximum number of bodies that can fit in the L3 cache
    max_n_l3 = system.l3_cache_size // input_size(1) if system.l3_cache_size is not None else None
    max_n_l2 = system.l2_cache_size // input_size(1) if system.l2_cache_size is not None else None
    max_n_l1 = system.l1_cache_size // input_size(1) if system.l1_cache_size is not None else None

    return max_n_l1, max_n_l2, max_n_l3


nice_colors = [
    "skyblue",
    "mediumseagreen",
    "coral",
    "gold",
    "orchid",
    "saddlebrown",
    "plum",
    "steelblue",
    "tomato",
    "mediumorchid"
]


def plot_performance(data, system, function_name="Barnes-Hut"):
    from matplotlib.ticker import FuncFormatter

    # Create the plot
    plt.figure(figsize=(10, 6))

    present_n = []

    for i, function in enumerate(data):
        for n in data[function].keys():
            if n not in present_n:
                present_n.append(n)
        input_sizes = data[function].keys()
        input_sizes = [int(size) for size in input_sizes]

        performance = [data[function][size]['flops/cycle'] for size in input_sizes]

        plt.plot(input_sizes, performance, marker='o', label=f'{function}', color=nice_colors[i], linewidth=2)

    plt.axhline(y=system.max_flops, color='r', linestyle='--', label='Max Performance', linewidth=1.5)

    plt.axhline(y=system.max_flops_simd, color='r', linestyle='-.', label='Max Performance (SIMD)', linewidth=1.5)

    # add vertical lines for cache
    n_l1, n_l2, n_l3 = max_n_size(system)
    if n_l1 is not None:
        plt.axvline(x=n_l1, color='g', linestyle=':', label='L1 Cache', linewidth=1.5)
        if n_l1 not in present_n:
            present_n.append(n_l1)
    if n_l2 is not None:
        plt.axvline(x=n_l2, color='y', linestyle=':', label='L2 Cache', linewidth=1.5)
        if n_l2 not in present_n:
            present_n.append(n_l2)
    if n_l3 is not None:
        plt.axvline(x=n_l3, color='c', linestyle=':', label='L3 Cache', linewidth=1.5)
        if n_l3 not in present_n:
            present_n.append(n_l3)

    def base2_formatter(value, tick_number):
        if value == 0:
            return '0'
        log2_value = np.log2(value)
        if log2_value.is_integer():
            return f'2^{int(log2_value)}'
        return f'{int(value)}'

    plt.xticks(present_n)
    plt.gca().xaxis.set_major_formatter(FuncFormatter(base2_formatter))


    # Add labels and title
    plt.xlabel('Input size')
    plt.ylabel('Performance [FLOPs/cycle]')
    plt.title(f'{function_name} on {system.name}')
    plt.legend()
    plt.xscale('log')
    plt.grid(True)

    # Show the plot
    plt.ylim(-1, system.max_flops_simd+2)

    plt.show()

def plot_roofline(data, system: System):
    import numpy as np
    from matplotlib.ticker import ScalarFormatter
    max_oi = 100

    oi = np.linspace(0, max_oi, 2000)

    scalar_perf = np.minimum(system.max_flops, system.memory_bandwidth * oi)
    vector_perf = np.minimum(system.max_flops_simd, system.memory_bandwidth * oi)

    plt.figure(figsize=(10, 6))
    plt.plot(oi, scalar_perf, label='Scalar', color='blue')
    plt.plot(oi, vector_perf, label='Vector Instructions', color='red')
    plt.xscale('log')
    plt.yscale('log')
    plt.vlines(x=1.25, ymin=0, ymax=system.max_flops, linestyles='dashed', colors='gray')
    plt.vlines(x=5, ymin=0, ymax=system.max_flops_simd, linestyles='dashed', colors='gray')

    plt.text(10, system.max_flops + 0.5, f'Scalar: $\\pi_s={system.max_flops}$ FLOPs/cycle',
             ha='left', va='bottom', color='blue', fontsize=10, bbox=dict(facecolor='white', alpha=0.8))

    plt.text(10, system.max_flops_simd + 2, f'SIMD: $\\pi_v={system.max_flops_simd}$ FLOPs/cycle',
             ha='left', va='bottom', color='red', fontsize=10, bbox=dict(facecolor='white', alpha=0.8))

    slope_angle = 40
    plt.text(0.35, system.memory_bandwidth * 0.35 + 0.3, f'Memory Bandwidth: $\\beta={system.memory_bandwidth:.2}$ bytes/cycle',
        ha='left', va='bottom', rotation=slope_angle, color='black')


    for function in data:

        for n in data[function].keys():
            operational_intensity = n
            performance = operational_intensity * system.memory_bandwidth
            plt.scatter(operational_intensity, performance, label=function)


    plt.title('Roofline Plot (double precision FP)')
    plt.xlabel('Operational Intensity (FLOPs/byte)')
    plt.ylabel('Performance (FLOPs/cycle)')

    plt.gca().xaxis.set_major_formatter(ScalarFormatter())
    plt.gca().yaxis.set_major_formatter(ScalarFormatter())
    plt.gca().set_xticks([0.1, 0.2, 0.5, 1.25, 2, 5, 10,max_oi])
    plt.gca().set_yticks([1, 5, 10, 20, 50])
    plt.legend(loc='upper left')
    plt.grid(True)
    plt.xlim(0, max_oi)
    plt.ylim(0, 100)

    plt.show()



if __name__ == '__main__':
    # script is in team39/BH/benchmark.py
    # get path of script
    script_path = os.path.dirname(os.path.abspath(__file__))
    binary_path = os.path.join(script_path, 'build', 'PolarBarnesHut')

    n_list = [30, 100, 300, 1024, 8192]

    data = load_results()

    if data is None:
        data = run_benchmarks(binary_path, n_list)
        store_results(data)
    else:
        print("Results loaded from file.")

    print(data)

    my_system = System(
        max_flops=8,
        max_flops_simd=32,
        memory_bandwidth=2.0,
        name="Apple M4 Pro",
        l1_cache_size=128*1024,
        l2_cache_size=32*1024*1024,  # all L2 clusters
        l3_cache_size=None
    )
    print(my_system)

    plot_performance(data, my_system)
