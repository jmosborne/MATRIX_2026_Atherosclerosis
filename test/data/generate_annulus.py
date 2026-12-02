#!/usr/bin/env python3
"""Generate a quality Delaunay mesh of a circular annulus in Triangle format
(.node/.ele/.edge) for use with Chaste's TrianglesMeshReader.

The annulus geometry (by default inner radius 4.0, outer radius 10.0) is defined as a
PSLG (.poly file): points and segments on the two boundary circles plus a hole
marker at the origin. Shewchuk's Triangle (Ubuntu package: triangle-bin) is
then invoked to produce a conforming constrained Delaunay triangulation with
quality (minimum angle 30 degrees) and maximum-area constraints.

The outputs are post-processed into the convention used by Chaste's
mesh/test/data/annuli meshes: zero-based indices, no attribute/marker columns,
and an .edge file containing only the boundary edges.

Usage: python3 generate_annulus.py [--inner R] [--outer R] [--n-inner N]
                                   [--n-outer N] [--max-area A]
  e.g. python3 generate_annulus.py --inner 30 --outer 50 --n-inner 94 --n-outer 157 --max-area 2.0
Requires: the `triangle` executable on PATH (apt install triangle-bin)
"""
import argparse
import math
import os
import subprocess

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("--inner", type=float, default=4.0, help="inner radius")
parser.add_argument("--outer", type=float, default=10.0, help="outer radius")
parser.add_argument("--n-inner", type=int, default=40, help="boundary points on the inner circle")
parser.add_argument("--n-outer", type=int, default=100, help="boundary points on the outer circle")
parser.add_argument("--max-area", type=float, default=0.15, help="maximum triangle area")
args = parser.parse_args()

R_INNER = args.inner
R_OUTER = args.outer
N_INNER = args.n_inner
N_OUTER = args.n_outer
MIN_ANGLE = 30.0    # quality constraint (degrees)
MAX_AREA = args.max_area
BASENAME = f"circular_annulus_inner{R_INNER:g}_outer{R_OUTER:g}"

# Define the PSLG: boundary points and segments of both circles, and a hole
points = []
segments = []
for n, r in ((N_INNER, R_INNER), (N_OUTER, R_OUTER)):
    start = len(points)
    for j in range(n):
        theta = 2.0*math.pi*j/n
        points.append((r*math.cos(theta), r*math.sin(theta)))
    segments.extend((start + j, start + (j + 1) % n) for j in range(n))

with open(BASENAME + ".poly", "w") as f:
    f.write(f"{len(points)} 2 0 0\n")
    for k, (x, y) in enumerate(points):
        f.write(f"{k} {x:.12f} {y:.12f}\n")
    f.write(f"{len(segments)} 0\n")
    for k, (a, b) in enumerate(segments):
        f.write(f"{k} {a} {b}\n")
    f.write("1\n0 0.0 0.0\n")  # one hole, marked at the origin

# Run Triangle: p=PSLG, z=zero-based, q=quality, a=max area, e=output edges
subprocess.run(["triangle", f"-pzq{MIN_ANGLE}a{MAX_AREA}e", BASENAME + ".poly"],
               check=True, stdout=subprocess.DEVNULL)

def read_rows(filename):
    """Read a Triangle output file, skipping comments; return header and rows."""
    with open(filename) as f:
        lines = [l for l in (l.strip() for l in f) if l and not l.startswith("#")]
    return lines[0].split(), [l.split() for l in lines[1:]]

# Post-process into the clean convention used by mesh/test/data/annuli
(header, rows) = read_rows(f"{BASENAME}.1.node")
with open(BASENAME + ".node", "w") as f:
    f.write(f"{header[0]} 2 0 0\n")
    for r in rows:
        f.write(f"{r[0]} {float(r[1]):.12f} {float(r[2]):.12f}\n")

(header, rows) = read_rows(f"{BASENAME}.1.ele")
with open(BASENAME + ".ele", "w") as f:
    f.write(f"{header[0]} 3 0\n")
    for r in rows:
        f.write(f"{r[0]} {r[1]} {r[2]} {r[3]}\n")

# Keep only boundary edges (marker != 0)
(header, rows) = read_rows(f"{BASENAME}.1.edge")
boundary_edges = [r for r in rows if r[3] != "0"]
with open(BASENAME + ".edge", "w") as f:
    f.write(f"{len(boundary_edges)} 0\n")
    for k, r in enumerate(boundary_edges):
        f.write(f"{k} {r[1]} {r[2]}\n")

# Tidy up intermediate files
for ext in (".poly", ".1.node", ".1.ele", ".1.edge", ".1.poly"):
    if os.path.exists(BASENAME + ext):
        os.remove(BASENAME + ext)

num_nodes = sum(1 for _ in open(BASENAME + ".node")) - 1
num_eles = sum(1 for _ in open(BASENAME + ".ele")) - 1
print(f"Wrote {BASENAME}: {num_nodes} nodes, {num_eles} elements, "
      f"{len(boundary_edges)} boundary edges")
