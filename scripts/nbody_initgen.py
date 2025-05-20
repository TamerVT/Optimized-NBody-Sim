#!/usr/bin/env python3
"""
nbody_initgen.py
================
Generate initial-condition files for an N-body code.

Each body is written on one line in the format
    mass  x  y  z  vx  vy  vz

Five optional “header” lines (to match the example you gave) are also written
before the particle list.  Adapt or remove them as your solver requires.

Supported spatial layouts
-------------------------
  * cube           — uniform in a cube
  * sphere         — uniform inside a sphere
  * shell          — uniform on the surface of a sphere
  * gaussian       — one 3-D Gaussian
  * clusters       — mixture of several Gaussians (k>1)
  * grid           — Cartesian grid (almost perfectly uniform)
  * random         — completely unconstrained

Supported mass options
----------------------
  * equal          — every body has the same mass (--mass-value)
  * uniform        — U(m_min, m_max)
  * loguniform     — 10**U(log10(m_min), log10(m_max))
  * bimodal        — “tiny” and “huge” populations (give two masses)

Velocity initialisation
-----------------------
At the moment velocities are sampled independently from
U(-vmax, vmax); set vmax→0 for static starts.

Example
-------
Create 10 000 bodies in three tight clusters plus a light sprinkling of
singletons, masses drawn log-uniformly between 1e-6 and 1e-2 M☉:

    python nbody_initgen.py 10000 clusters --k 3 --radius 0.05 \
           --mass loguniform --m-min 1e-6 --m-max 1e-2 \
           --vmax 0.001 --out clusters.ic

"""

import argparse
import math
import random
from pathlib import Path
from typing import Iterable, List, Tuple

import numpy as np


# ---------------------------------------------------------------------------
# position generators
# ---------------------------------------------------------------------------

def cube(n: int, half_size: float) -> np.ndarray:
    """Uniform within a cube centred on the origin."""
    return np.random.uniform(-half_size, half_size, size=(n, 3))


def sphere(n: int, r: float) -> np.ndarray:
    """Uniform within a solid sphere of radius *r*."""
    u = np.random.uniform(0.0, 1.0, n)
    costheta = np.random.uniform(-1.0, 1.0, n)
    phi = np.random.uniform(0.0, 2 * math.pi, n)

    rr = r * u ** (1 / 3)
    sintheta = np.sqrt(1 - costheta ** 2)

    x = rr * sintheta * np.cos(phi)
    y = rr * sintheta * np.sin(phi)
    z = rr * costheta
    return np.column_stack((x, y, z))


def shell(n: int, r: float) -> np.ndarray:
    """Uniform on the surface of a sphere (radius *r*)."""
    costheta = np.random.uniform(-1.0, 1.0, n)
    phi = np.random.uniform(0.0, 2 * math.pi, n)
    sintheta = np.sqrt(1 - costheta ** 2)

    x = r * sintheta * np.cos(phi)
    y = r * sintheta * np.sin(phi)
    z = r * costheta
    return np.column_stack((x, y, z))


def gaussian(n: int, mean: Iterable[float], sigma: float) -> np.ndarray:
    """Single 3-D Gaussian cloud."""
    return np.random.normal(loc=mean, scale=sigma, size=(n, 3))


def clusters(n: int, k: int, radius: float, spread: float) -> np.ndarray:
    """
    k Gaussian clusters in a bounding sphere of *radius*.
    Each cluster width ~*spread*·radius.
    """
    centres = sphere(k, radius * 0.8)       # distribute centres
    per_cluster = np.random.multinomial(n, [1 / k] * k)
    clouds: List[np.ndarray] = []
    for i in range(k):
        clouds.append(
            gaussian(per_cluster[i], centres[i], spread * radius)
        )
    return np.concatenate(clouds, axis=0)


def grid(n: int, half_size: float) -> np.ndarray:
    """
    Positions on a Cartesian grid, almost perfectly uniform.
    n is rounded to the next cube number (l**3) for simplicity.
    """
    l = math.ceil(n ** (1 / 3))
    xs = np.linspace(-half_size, half_size, l, dtype=float)
    g = np.stack(np.meshgrid(xs, xs, xs, indexing="ij"), -1).reshape(-1, 3)
    np.random.shuffle(g)
    return g[:n]


def random_any(n: int, half_size: float) -> np.ndarray:
    """Completely unconstrained random positions in a cube."""
    return cube(n, half_size)


LAYOUTS = {
    "cube": cube,
    "sphere": sphere,
    "shell": shell,
    "gaussian": gaussian,      # exposed mainly for completeness
    "clusters": clusters,
    "grid": grid,
    "random": random_any,
}


# ---------------------------------------------------------------------------
# mass generators
# ---------------------------------------------------------------------------

def masses_equal(n: int, value: float) -> np.ndarray:
    return np.full(n, value)


def masses_uniform(n: int, m_min: float, m_max: float) -> np.ndarray:
    return np.random.uniform(m_min, m_max, n)


def masses_loguniform(n: int, m_min: float, m_max: float) -> np.ndarray:
    log_min, log_max = math.log10(m_min), math.log10(m_max)
    return 10 ** np.random.uniform(log_min, log_max, n)


def masses_bimodal(n: int, m1: float, m2: float, frac_big: float) -> np.ndarray:
    """Two ‘tiny’ and ‘huge’ discrete masses."""
    big = np.random.choice([m1, m2], size=n, p=[frac_big, 1 - frac_big])
    return big


MASSES = {
    "equal": masses_equal,
    "uniform": masses_uniform,
    "loguniform": masses_loguniform,
    "bimodal": masses_bimodal,
}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def random_velocities(n: int, vmax: float) -> np.ndarray:
    """Independent velocities in U(-vmax, vmax)."""
    return np.random.uniform(-vmax, vmax, size=(n, 3))


def write_file(
    fname: Path,
    bodies: np.ndarray,
    masses: np.ndarray,
    velocities: np.ndarray,
    header: List[str],
) -> None:
    n = len(bodies)
    with fname.open("w") as f:
        for line in header:
            f.write(f"{line}\n")

        for i in range(n):
            m = masses[i]
            x, y, z = bodies[i]
            vx, vy, vz = velocities[i]
            f.write(f"{m:.6E} {x:.6E} {y:.6E} {z:.6E} {vx:.6E} {vy:.6E} {vz:.6E}\n")


# ---------------------------------------------------------------------------
# command-line interface
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Generate initial-condition files for an N-body simulation."
    )
    p.add_argument("N", type=int, help="number of bodies")
    p.add_argument(
        "layout",
        type=str.lower,
        choices=LAYOUTS,
        help="spatial distribution type",
    )

    # layout-specific knobs
    p.add_argument("--half-size", type=float, default=1.0,
                   help="cube half-size (cube, grid, random)")
    p.add_argument("--radius", type=float, default=1.0,
                   help="sphere radius (sphere/shell/clusters)")
    p.add_argument("--spread", type=float, default=0.1,
                   help="cluster stddev relative to radius (clusters)")
    p.add_argument("--k", type=int, default=3,
                   help="number of clusters (clusters)")

    # mass options
    p.add_argument("--mass", type=str.lower, choices=MASSES, default="equal")
    p.add_argument("--mass-value", type=float, default=1.0e-4,
                   help="mass for ‘equal’")
    p.add_argument("--m-min", type=float, default=1.0e-4,
                   help="lower bound for uniform/loguniform")
    p.add_argument("--m-max", type=float, default=1.0e-3,
                   help="upper bound for uniform/loguniform")
    p.add_argument("--m1", type=float, default=1.0e-4,
                   help="first mass for bimodal")
    p.add_argument("--m2", type=float, default=1.0,
                   help="second mass for bimodal")
    p.add_argument("--frac-big", type=float, default=0.5,
                   help="probability of picking m1 in bimodal")

    # velocity
    p.add_argument("--vmax", type=float, default=0.0,
                   help="max |v| for uniform velocity distribution")

    # misc
    p.add_argument("--seed", type=int, default=None, help="RNG seed")
    p.add_argument("--out", type=Path, default=Path("nbody.ic"),
                   help="output file name")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    if args.seed is not None:
        np.random.seed(args.seed)
        random.seed(args.seed)

    N = args.N

    # ----------------- positions -----------------
    if args.layout == "cube":
        pos = cube(N, args.half_size)
    elif args.layout == "sphere":
        pos = sphere(N, args.radius)
    elif args.layout == "shell":
        pos = shell(N, args.radius)
    elif args.layout == "gaussian":
        pos = gaussian(N, [0, 0, 0], args.spread * args.radius)
    elif args.layout == "clusters":
        pos = clusters(N, args.k, args.radius, args.spread)
    elif args.layout == "grid":
        pos = grid(N, args.half_size)
    elif args.layout == "random":
        pos = random_any(N, args.half_size)
    else:  # should never occur thanks to argparse choices
        raise ValueError(f"Unknown layout {args.layout}")

    # ----------------- masses --------------------
    if args.mass == "equal":
        masses = masses_equal(N, args.mass_value)
    elif args.mass == "uniform":
        masses = masses_uniform(N, args.m_min, args.m_max)
    elif args.mass == "loguniform":
        masses = masses_loguniform(N, args.m_min, args.m_max)
    elif args.mass == "bimodal":
        masses = masses_bimodal(N, args.m1, args.m2, args.frac_big)
    else:  # argparse already restricts this
        raise ValueError(f"Unknown mass option {args.mass}")

    # ----------------- velocities ---------------
    vels = random_velocities(N, args.vmax)

    # ----------------- header -------------------
    header = [
        str(N),
        "2",          # (placeholder - adapt to your solver)
        "0.025",      # timestep?
        "0.05",       # softening?
        "0.5",        # whatever else
    ]

    # ----------------- write --------------------
    write_file(args.out, pos, masses, vels, header)
    print(f"Wrote {N} bodies to {args.out}")


if __name__ == "__main__":
    main()
