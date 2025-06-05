#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import csv
from collections import defaultdict
import math

# Roofline-Parameter
peak_performance = 2  # FLOPS per cycle
peak_performance_vector = 2 * 4  # FLOPS per cycle (vectorized)
peak_bandwidth = 3.2  # B/cycle

# Operational intensity range
intensity = np.logspace(-1, 10, 10000)

# Roofline-Kurven
performance = np.minimum(peak_performance, peak_bandwidth * intensity)
performance_vectorized = np.minimum(peak_performance_vector, peak_bandwidth * intensity)

# CSV einlesen
csv_file = "results_base.csv"
data = defaultdict(list)
implementations = set()

with open(csv_file, newline='') as f:
    reader = csv.DictReader(f)
    for row in reader:
        impl = row["implementation"]
        implementations.add(impl)
        flop_count = float(row["flops_avg"])
        bytes_count = float(row["bytes_avg"])
        cycle_count = float(row["cycles"])
        # Berechne operational intensity und performance
        op_intensity = flop_count / bytes_count if bytes_count > 0 else 0
        perf = flop_count / cycle_count if cycle_count > 0 else 0
        data[impl].append((op_intensity, perf, int(row["n_bodies"])))

# Farben und Marker für Implementationen
colors = ["purple", "orange", "green", "red", "blue", "magenta"]
markers = ["x", "+", "o", "s", "d", "^"]
impl_styles = {}

for i, impl in enumerate(sorted(implementations)):
    impl_styles[impl] = {"color": colors[i % len(colors)], "marker": markers[i % len(markers)]}

# Plot
plt.figure(figsize=(16, 6))
plt.plot(intensity, performance, label="Roofline", color="blue", linewidth=2)
plt.plot(intensity, performance_vectorized, label="Vectorized Roofline", color="orange", linewidth=2)
plt.axhline(y=peak_performance, color='r', linestyle='dotted', label="Peak Performance")
plt.axhline(y=peak_performance_vector, color='darkred', linestyle='dotted', label="Peak Performance Vectorized")
plt.plot(intensity, peak_bandwidth * intensity, color = 'g', linestyle="dotted", label="Bandwidth Limit")

# Datenpunkte plotten
for impl, points in data.items():
    points = np.array(points)
    plt.scatter(points[:, 0], points[:, 1],
                color=impl_styles[impl]["color"],
                marker=impl_styles[impl]["marker"],
                label=impl)
    # Labels für die Punkte
    for op_int, perf, n in points:
        plt.text(op_int, perf, f"{int(math.log2(n))}", fontsize=8, ha='right', va='bottom')

# Achsen und Formatierung
plt.xscale("log")
plt.yscale("log")
plt.ylim(1e-1, 1e1)
plt.xlim(1e-1, 1e4)
plt.xlabel("Operational Intensity (FLOP/Byte)")
plt.ylabel("Performance (FLOP/cycle)")
plt.title("Roofline Model")
plt.legend()
plt.grid(True, which="both", linestyle="--", linewidth=0.5)

ax = plt.gca()
ax.xaxis.set_major_formatter(mticker.FormatStrFormatter("%.2f"))
ax.yaxis.set_major_formatter(mticker.FormatStrFormatter("%.2f"))

# plt.tight_layout()
# plt.show()
plt.savefig("roofline.pdf")
plt.savefig("roofline.png", dpi=300, bbox_inches='tight')