#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.ticker as mticker
import csv
from collections import defaultdict
import math
from pathlib import Path

# Roofline-Parameter
peak_performance = 2  # FLOPS per cycle
peak_performance_vector = 2 * 4  # FLOPS per cycle (vectorized)
peak_bandwidth = 3.2  # B/cycle

# Operational intensity range
intensity = np.logspace(-1, 10, 100)

# Roofline-Kurven
performance = np.minimum(peak_performance, peak_bandwidth * intensity)
performance_vectorized = np.minimum(peak_performance_vector, peak_bandwidth * intensity)

# CSV einlesen
csv_file = Path(__file__).parent.parent / "results" / "out_m4pro.csv"
data = defaultdict(list)
implementations = set()

if not csv_file.exists():
    print(f"Error: CSV file {csv_file} not found")
    exit(1)

try:
    with open(csv_file, newline='') as f:
        reader = csv.DictReader(f)
        for row in reader:
            impl = row["implementation"]
            implementations.add(impl)
            flop_count = float(row["avg_flops"] if row["avg_flops"] else 0)
            cycle_count = float(row["avg_cycles"])
            n_bodies = int(row["n_bodies"])

            # Estimate bytes accessed for n-body simulation
            # Rough estimate: each body reads all other bodies (position data)
            # 3 coordinates per body * 8 bytes per double * n_bodies^2 operations
            estimated_bytes = 3 * 8 * n_bodies * n_bodies

            # Berechne operational intensity und performance
            op_intensity = flop_count / estimated_bytes if estimated_bytes > 0 else 0
            perf = flop_count / cycle_count if cycle_count > 0 else 0

            # Only add valid data points
            if op_intensity > 0 and perf > 0:
                data[impl].append((op_intensity, perf, n_bodies))
except Exception as e:
    print(f"Error reading CSV file: {e}")
    exit(1)

# Colors and markers for implementations (matching plot_implementations.py style)
COLORS = ['#b22222', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf']
MARKERS = ['o', 's', '^', 'D', 'v', 'P', 'H', 'X', 'd', 'p']
impl_styles = {}

for i, impl in enumerate(sorted(implementations)):
    impl_styles[impl] = {"color": COLORS[i % len(COLORS)], "marker": MARKERS[i % len(MARKERS)]}

# Configure matplotlib style
mpl.rcParams.update({
    'font.family': 'sans-serif',
    'font.size': 12,
    'axes.spines.right': False,
    'axes.spines.left': False,
    'axes.spines.top': False,
})

# Plot
fig, ax = plt.subplots(figsize=(10, 6))
ax.plot(intensity, performance, label="Roofline", color="#1f77b4", linewidth=2.2, zorder=1)
ax.plot(intensity, performance_vectorized, label="Vectorized Roofline", color="#ff7f0e", linewidth=2.2, zorder=1)
ax.axhline(y=peak_performance, color='#d62728', linestyle='--', alpha=0.7, label="Peak Performance", zorder=1)
ax.axhline(y=peak_performance_vector, color='#8b0000', linestyle='--', alpha=0.7, label="Peak Performance Vectorized", zorder=1)
ax.plot(intensity, peak_bandwidth * intensity, color='#2ca02c', linestyle="--", alpha=0.7, label="Bandwidth Limit", zorder=1)

# Datenpunkte plotten
for impl, points in data.items():
    points = np.array(points)
    ax.scatter(points[:, 0], points[:, 1],
                color=impl_styles[impl]["color"],
                marker=impl_styles[impl]["marker"],
                label=impl,
                s=60,
                zorder=3,
                edgecolors='white',
                linewidth=0.5)
    # Labels für die Punkte
    for op_int, perf, n in points:
        if op_int > 0 and perf > 0:  # Only label valid points
            ax.text(op_int, perf, f"{int(math.log2(n))}", fontsize=8, ha='right', va='bottom')

# Achsen und Formatierung
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_ylim(1e-1, 1e1)
ax.set_xlim(1e-1, 1e4)
ax.set_xlabel("Operational Intensity (FLOP/Byte)")
ax.set_ylabel("Performance (FLOP/cycle)")
ax.set_title("Roofline Model (Apple M4 Pro)", loc='left', fontweight='bold', pad=12)

# Grid and ticks
ax.tick_params(axis='y', length=0)
ax.grid(axis='both', color='lightgray', linewidth=0.5, alpha=0.7, which="both")
ax.set_axisbelow(True)

# Format axes to avoid scientific notation and show decimals only when necessary
def format_number(x, p):
    if x == int(x):
        return f'{int(x)}'
    else:
        return f'{x:.1f}'.rstrip('0').rstrip('.')

ax.xaxis.set_major_formatter(mticker.FuncFormatter(format_number))
ax.yaxis.set_major_formatter(mticker.FuncFormatter(format_number))

# Legend
ax.legend(loc='best', frameon=True)

plt.subplots_adjust(left=0.1, right=0.95, top=0.9, bottom=0.1)

# Save plots
plot_dir = Path(__file__).parent / "plots"
plot_dir.mkdir(exist_ok=True)
plt.savefig(plot_dir / "roofline.pdf")
plt.savefig(plot_dir / "roofline.png", dpi=300, bbox_inches='tight')
print(f"Plots saved to {plot_dir}")
plt.show()  # Comment out to prevent hanging in headless environments
