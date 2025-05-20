#!/usr/bin/env python3
"""
nbody_plot3d.py
===============

Visualise an N-body initial-condition file produced by *nbody_initgen.py*.

The file format is assumed to be:

    ┌─ 5 header lines you do not care about
    │
    ├─ one line per body, whitespace-separated:
    │      mass  x  y  z  vx  vy  vz
    └────────────────────────────────

Everything after `z` is ignored by default; velocities can be used for
colour-coding if you ask for it.

Usage
-----

    python nbody_plot3d.py path/to/file.ic
    python nbody_plot3d.py file.ic --colour mass     # colour by mass
    python nbody_plot3d.py file.ic -n 10000          # down-sample
    python nbody_plot3d.py file.ic --save fig.png    # save instead of show

Options
-------

  -n/--sample N            Display only N random bodies (speed!)
  --colour {none,mass,radial,speed}
                           What quantity drives the point colours
  --marker-size S          Matplotlib marker size (default 3)
  --save FILE              Save figure to FILE instead of opening a window
  --dpi D                  Dots-per-inch when saving (default 150)
  --seed SEED              RNG seed for reproducible sampling

Dependencies
------------

  * numpy
  * matplotlib  (provides the 3-D projection)

"""
import argparse
import random
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D   # noqa: F401  (registers 3-D proj.)

HEADER_LINES = 5        # skip this many leading lines


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def load_ic(path: Path) -> np.ndarray:
    """
    Read the .ic file, return an (N, 7) float array:  mass, x, y, z, vx, vy, vz
    """
    data = np.loadtxt(path, skiprows=HEADER_LINES)
    if data.ndim == 1:           # single body edge-case
        data = data.reshape(1, -1)
    if data.shape[1] != 7:
        raise ValueError("Expected 7 columns per body (mass, x, y, z, vx, vy, vz)")
    return data


def pick_sample(arr: np.ndarray, n: int, seed: int | None = None) -> np.ndarray:
    """
    Random down-sampling without replacement.
    """
    if n >= len(arr):
        return arr
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(arr), size=n, replace=False)
    return arr[idx]


def choose_colours(arr: np.ndarray, mode: str) -> np.ndarray | None:
    """
    Return an array of values to feed to the scatter `c=` parameter,
    or None for uniform colour.
    """
    if mode == "none":
        return None
    if mode == "mass":
        return arr[:, 0]                 # masses
    if mode == "radial":
        return np.linalg.norm(arr[:, 1:4], axis=1)    # |r|
    if mode == "speed":
        return np.linalg.norm(arr[:, 4:7], axis=1)    # |v|
    raise ValueError(f"Unknown colour mode '{mode}'")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="3-D visualiser for n-body IC files.")
    p.add_argument("file", type=Path, help=".ic file to open")
    p.add_argument("-n", "--sample", type=int, default=None,
                   help="randomly display only N bodies")
    p.add_argument("--seed", type=int, default=None, help="RNG seed")

    p.add_argument("--colour", choices=["none", "mass", "radial", "speed"],
                   default="none", help="what drives the scatter colour")
    p.add_argument("--marker-size", type=float, default=3.0,
                   help="matplotlib marker size")

    p.add_argument("--save", type=Path, default=None,
                   help="save figure to file instead of showing")
    p.add_argument("--dpi", type=int, default=150, help="DPI when saving")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    data = load_ic(args.file)

    if args.sample:
        data = pick_sample(data, args.sample, args.seed)

    masses = data[:, 0]
    xyz = data[:, 1:4]

    colours = choose_colours(data, args.colour)

    # -------------- plotting -----------------
    fig = plt.figure(figsize=(8, 7))
    ax: Axes3D = fig.add_subplot(111, projection="3d")
    sc = ax.scatter(
        xyz[:, 0], xyz[:, 1], xyz[:, 2],
        s=args.marker_size,
        c=colours,
        cmap="viridis",
        rasterized=True,
    )
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.set_title(f"{len(xyz)} bodies")

    # colour-bar only when needed
    if colours is not None:
        cb = fig.colorbar(sc, pad=0.02, shrink=0.8)
        label_map = {"mass": "mass", "radial": "r", "speed": "|v|"}
        cb.set_label(label_map[args.colour])

    plt.tight_layout()

    if args.save:
        plt.savefig(args.save, dpi=args.dpi, bbox_inches="tight")
        print(f"Saved figure → {args.save}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
