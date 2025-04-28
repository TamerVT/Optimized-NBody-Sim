"""
Minimal Barnes–Hut demo in Python 3
Matches the two-body example hard-coded in the C snippet.
"""

import math

G      = 6.67408e-11       # gravitational constant
THETA  = 0.5               # opening-angle criterion


# --------------------------- quadtree node --------------------------- #
class Node:                                   # inner / leaf cell
    __slots__ = ("mass", "com", "bbox", "child")

    def __init__(self) -> None:
        self.mass  : float       = 0.0        # aggregate mass
        self.com   : list[float] = [0.0, 0.0] # center of mass (x, y)
        self.bbox  : list[float] = None       # [xmin, xmax, ymin, ymax]
        self.child : list        = [None] * 4 # NW, NE, SE, SW


# --------------------------- math helpers --------------------------- #
def distance(x1, y1, x2, y2):
    dx, dy = x2 - x1, y2 - y1
    return math.hypot(dx, dy)


def pair_force(m1, x1, y1, m2, x2, y2):
    """Point-mass Newtonian force on body 1 due to body 2."""
    r2 = (dx := x2 - x1) ** 2 + (dy := y2 - y1) ** 2 + 1e-9  # softening
    f  = G * m1 * m2 / r2
    r  = math.sqrt(r2)
    return f * dx / r, f * dy / r


# ---------------------- tree geometry helpers ----------------------- #
def quadrant(b, x, y):
    """0-NW  1-NE  2-SE  3-SW"""
    xm, ym = 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])
    if y >= ym:
        return 0 if x <= xm else 1
    return 2 if x >= xm else 3


def quad_bbox(b, q):
    """Bounding box for child quadrant q of box b."""
    xm, ym = 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])
    return [
        b[0], xm, ym, b[3],     # NW
        xm, b[1], ym, b[3],     # NE
        xm, b[1], b[2], ym,     # SE
        b[0], xm, b[2], ym      # SW
    ][4 * q : 4 * q + 4]


# -------------------------- tree insertion -------------------------- #
def quad_insert(root, x, y, m):
    """Depth-first insertion of one body."""
    if root.mass == 0.0:                       # empty → store here
        root.mass, root.com = m, [x, y]
        return

    # leaf becomes internal: move existing body to a child
    if root.child[0] is None:
        idx_old = quadrant(root.bbox, *root.com)
        root.child[idx_old] = Node()
        root.child[idx_old].bbox = quad_bbox(root.bbox, idx_old)
        quad_insert(root.child[idx_old], *root.com, root.mass)

    # always insert new body into its quadrant
    idx = quadrant(root.bbox, x, y)
    if root.child[idx] is None:
        root.child[idx] = Node()
        root.child[idx].bbox = quad_bbox(root.bbox, idx)
    quad_insert(root.child[idx], x, y, m)

    # update aggregate mass and COM
    root.com[0] = (root.com[0] * root.mass + x * m) / (root.mass + m)
    root.com[1] = (root.com[1] * root.mass + y * m) / (root.mass + m)
    root.mass  += m


# --------------------------- force walk ----------------------------- #
def compute_force(root, x, y, m):
    """Net force on a single body via depth-first walk."""
    if root.mass == 0.0:
        return 0.0, 0.0
    if root.mass == m and root.com == [x, y]:
        return 0.0, 0.0

    size = root.bbox[1] - root.bbox[0]
    dist = distance(x, y, *root.com)

    if all(child is None for child in root.child) or size / dist < THETA:
        return pair_force(m, x, y, root.mass, *root.com)

    fx = fy = 0.0
    for c in root.child:
        if c:
            dfx, dfy = compute_force(c, x, y, m)
            fx += dfx
            fy += dfy
    return fx, fy


# ------------------------------ demo ------------------------------- #
if __name__ == "__main__":

    # --- Test 1: Square-corner quartet -------------------------
    bodies1 = [
        {"m": 1.0, "x": 0.0, "y": 0.0},
        {"m": 1.0, "x": 1.0, "y": 0.0},
        {"m": 1.0, "x": 1.0, "y": 1.0},
        {"m": 1.0, "x": 0.0, "y": 1.0},
    ]

    # --- Test 2: Cluster + Outlier -----------------------------
    bodies2 = [
        {"m": 5.0,  "x": 0.05, "y": 0.06},
        {"m": 4.0,  "x": 0.09, "y": 0.02},
        {"m": 6.0,  "x": 0.08, "y": 0.11},
        {"m": 5.0,  "x": 0.03, "y": 0.09},
        {"m": 4.0,  "x": 0.07, "y": 0.05},
        {"m": 40.0, "x": 0.90, "y": 0.80},
    ]

    # --- Test 3: Random 20 (seed = 42) -------------------------
    bodies3 = [
        {"m": 3.3, "x": 0.639, "y": 0.025},
        {"m": 6.9, "x": 0.275, "y": 0.224},
        {"m": 2.7, "x": 0.736, "y": 0.676},
        {"m": 4.4, "x": 0.892, "y": 0.086},
        {"m": 9.9, "x": 0.422, "y": 0.029},
        {"m": 8.0, "x": 0.028, "y": 0.218},
        {"m": 5.5, "x": 0.367, "y": 0.505},
        {"m": 9.0, "x": 0.416, "y": 0.026},
        {"m": 1.3, "x": 0.045, "y": 0.198},
        {"m": 7.2, "x": 0.590, "y": 0.602},
        {"m": 2.1, "x": 0.607, "y": 0.575},
        {"m": 8.5, "x": 0.716, "y": 0.513},
        {"m": 7.9, "x": 0.005, "y": 0.325},
        {"m": 1.6, "x": 0.992, "y": 0.093},
        {"m": 6.6, "x": 0.828, "y": 0.419},
        {"m": 2.0, "x": 0.771, "y": 0.437},
        {"m": 9.4, "x": 0.633, "y": 0.432},
        {"m": 4.8, "x": 0.230, "y": 0.437},
        {"m": 2.8, "x": 0.368, "y": 0.858},
        {"m": 1.1, "x": 0.957, "y": 0.094},
    ]

    for bodies, label in [
        (bodies1, "Test 1: Square-Corner Quartet"),
        (bodies2, "Test 2: Cluster + Outlier"),
        (bodies3, "Test 3: Random 20")
    ]:
        print(f"\n=== {label} ===")
        root = Node()
        root.bbox = [0.0, 1.0, 0.0, 1.0]

        for b in bodies:
            quad_insert(root, b["x"], b["y"], b["m"])

        for i, b in enumerate(bodies):
            fx, fy = compute_force(root, b["x"], b["y"], b["m"])
            print(f"Body {i}: fx = {fx:.3e} N, fy = {fy:.3e} N")
