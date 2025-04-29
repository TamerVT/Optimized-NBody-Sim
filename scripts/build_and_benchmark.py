#!/usr/bin/env python3
"""
build_and_benchmark.py
Run a Barnes-Hut build + benchmark sweep and plot flops/cycle.

usage:
    python3 build_and_benchmark.py [size1 size2 …]

You need sudo rights for the benchmark itself; the build is done as $USER.
"""

import subprocess
import sys
import re
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np

# ───────────────────────────── configuration ──────────────────────────────
from pathlib import Path
SCRIPT_DIR = Path(__file__).resolve().parent     # …/team39/scripts
BH_ROOT    = (SCRIPT_DIR.parent / "BH").resolve()  # …/team39/BH
build_dir  = BH_ROOT / "build"
PLOT_DIR   = (SCRIPT_DIR.parent / "plots").resolve()  # …/team39/plots
PLOT_DIR.mkdir(exist_ok=True)
SIZES     = [100_000*x for x in range(1, 10)]   # default sweep
CMAKE_OPTS = []                     # e.g. ["-DCMAKE_BUILD_TYPE=Release"]
# ───────────────────────────────────────────────────────────────────────────

def run(cmd, **kw):
    """subprocess.run wrapper that prints the command and aborts on error"""
    print("  $", " ".join(cmd), flush=True)
    return subprocess.run(cmd, check=True, **kw)

def main():
    sizes = [int(s) for s in sys.argv[1:]] or SIZES

    build_dir = BH_ROOT / "build"
    build_dir.mkdir(parents=True, exist_ok=True)

    # ---- configure and build ------------------------------------------------
    run(["cmake", str(BH_ROOT), *CMAKE_OPTS], cwd=build_dir)
    run(["make", "-j"],              cwd=build_dir)

    # ---- run benchmarks -----------------------------------------------------
    flops = []
    for n in sizes:
        # capture output as text
        res = run(["sudo", "./PolarBarnesHut", str(n)],
                  cwd=build_dir, capture_output=True, text=True)

        # pick the *first* "flops/cycle :" field
        m = re.search(r"flops/cycle\s*:\s*([0-9.]+)", res.stdout)
        if not m:
            sys.exit(f"[error] could not find flops/cycle in output for n={n}")
        fpc = float(m.group(1))
        flops.append(fpc)
        print(f"n={n}  flops/cycle={fpc}")


    import matplotlib as mpl
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.size":   12,
            "axes.spines.right": False,
            "axes.spines.left":  False,
            "axes.spines.top":   False,
        }
    )

    fig, ax = plt.subplots(figsize=(7.5, 4.5))

    # background stripes (alternating grey bands)
        

    y_min, y_max = 0, max(flops) * 1.05  
    y_step = 0.1                         
    band_color = "#f5f5f5"         

    for i in np.arange(y_min, y_max, y_step * 2):
        ax.axhspan(i, i + y_step, facecolor=band_color, zorder=0)
    
    ax.set_ylim(y_min, y_max)  

    
    ax.plot(
        sizes,
        flops,
        marker="o",
        linewidth=2.8,
        color="#b22222",                
        zorder=2,
    )

    
    ax.set_title(
        "Performance of Barnes–Hut force kernel",
        loc="left",
        fontweight="bold",
        pad=12,
    )


    ax.set_ylabel("[flops/cycle]", rotation=0, labelpad=55, ha="left", va="center")
    ax.yaxis.set_label_coords(0, 1.02)

 
    ax.set_xlabel("input size n")

   
    ax.tick_params(axis="y", length=0)          
    ax.grid(axis="y", color="white", linewidth=1)
    ax.set_axisbelow(True)                     

    
    ax.text(
        sizes[-1] * 1.01,
        flops[-1],
        "flops/cycle",
        color="#b22222",
        va="center",
    )

    plt.tight_layout()

    # filename that never overwrites previous plots
    idx = 0
    while True:
        out_png = PLOT_DIR / f"flops_vs_size_{idx:02d}.png"
        if not out_png.exists():
            break
        idx += 1

    plt.savefig(out_png, dpi=300)
    print(f"\nplot saved to {out_png}")
    plt.show()


if __name__ == "__main__":
    main()
