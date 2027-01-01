# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib>=3.8"]
# ///
"""Speed-up chart for the README, drawn from the team's own benchmark files.
  uv run scripts/plot_speedup.py            reads results/out_*.csv, writes docs/speedup.png
Speed-up = cycles of the baseline / cycles of the version, same machine, same compiler flags ("max"), 1,000,000 bodies."""
import csv, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
out = Path(sys.argv[2]) if len(sys.argv) > 2 else root / "docs/speedup.png"
STEPS = [("base", "Baseline"), ("v1", "+ blocked traversal with SIMD"), ("v2", "+ algebra instead of trigonometry"), ("v6", "+ precomputed bounding boxes"),
         ("v7", "+ leaf flags and prefetching"), ("v8", "+ linearized tree")]          # order taken from the comments in BH/main.cpp
CPUS = [("out_i5-10500t.csv", "x86: Intel Core i5-10500T, AVX2"), ("out_m4pro.csv", "ARM: Apple M4 Pro, NEON")]
INK, MUTED, GRAY, BLUE = "#191919", "#666666", "#c4c8cc", "#257de0"

plt.rcParams.update({"font.family": ["DejaVu Sans"], "font.size": 10})
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.2), sharex=True, sharey=True, dpi=200)
for ax, (name, title) in zip(axes, CPUS):
    cycles = {r["implementation"]: float(r["avg_cycles"]) for r in csv.DictReader((root / "results" / name).open()) if r["binary_suffix"] == "max" and r["n_bodies"] == "1000000"}
    speed = [cycles["base"] / cycles[k] for k, _ in STEPS]
    y = range(len(STEPS) - 1, -1, -1)
    ax.barh(y, speed, height=0.62, color=[GRAY] * (len(STEPS) - 1) + [BLUE])
    for yi, s in zip(y, speed):
        last = yi == 0
        ax.text(s + 0.4, yi, f"{s:.0f}x" if s >= 10 else f"{s:.1f}x", va="center", color=INK, fontweight="bold" if last else "normal")
    ax.set_title(title, loc="left", fontsize=10.5, color=INK, fontweight="bold")
    ax.set_yticks(list(y), [l for _, l in STEPS], color=INK); ax.set_xlim(0, 27); ax.set_xticks([])
    ax.tick_params(length=0)
    for side in ("top", "right", "bottom"): ax.spines[side].set_visible(False)
    ax.spines["left"].set_color(GRAY)
    print(title, [round(s, 1) for s in speed])
fig.text(0.01, 0.01, "Speed-up over the baseline in CPU cycles, 1,000,000 bodies, one run each. Each bar includes the steps above it. Double precision.", color=MUTED, fontsize=8.5)
fig.tight_layout(rect=(0, 0.06, 1, 1)); out.parent.mkdir(parents=True, exist_ok=True); fig.savefig(out, facecolor="white"); print(out)
