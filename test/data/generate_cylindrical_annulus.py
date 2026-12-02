#!/usr/bin/env python3
"""Generate a tetrahedral mesh of a cylindrical annulus (a thick-walled tube) in
TetGen format (.node/.ele/.face) for use with Chaste's TrianglesMeshReader<3,3>.

The tube has inner radius 4.0, outer radius 10.0 and occupies 0 <= z <= LENGTH,
with its axis along z through the origin.

Method:
 1. Shewchuk's Triangle (Ubuntu package: triangle-bin) generates a quality
    Delaunay triangulation of the circular annulus cross-section (as in
    generate_annulus.py, but coarser).
 2. The cross-section is extruded along z into NUM_LAYERS layers of triangular
    prisms, and each prism is split into 3 tetrahedra. The split always uses the
    diagonal from the lower-indexed bottom node to the higher-indexed top node of
    each quadrilateral side face, so neighbouring prisms share conforming faces.
 3. Tetrahedra are oriented to have positive volume, and boundary faces (faces
    belonging to exactly one tetrahedron) are written to the .face file.

Usage: python3 generate_cylindrical_annulus.py
Requires: the `triangle` executable on PATH (apt install triangle-bin), numpy
"""
import math
import os
import subprocess

import numpy as np

R_INNER = 4.0
R_OUTER = 10.0
LENGTH = 20.0
NUM_LAYERS = 20     # layers of prisms along z (dz = LENGTH/NUM_LAYERS)
N_INNER = 24        # boundary points on the inner circle
N_OUTER = 60        # boundary points on the outer circle
MIN_ANGLE = 30.0    # quality constraint (degrees)
MAX_AREA = 0.8      # maximum triangle area in the cross-section
BASENAME = "cylindrical_annulus_inner4_outer10_length20"
CROSS_SECTION = BASENAME + "_cross_section"


def read_rows(filename):
    """Read a Triangle output file, skipping comments; return header and rows."""
    with open(filename) as f:
        lines = [l for l in (l.strip() for l in f) if l and not l.startswith("#")]
    return lines[0].split(), [l.split() for l in lines[1:]]


# 1. Cross-section: PSLG of both circles with a hole at the origin
points = []
segments = []
for n, r in ((N_INNER, R_INNER), (N_OUTER, R_OUTER)):
    start = len(points)
    for j in range(n):
        theta = 2.0*math.pi*j/n
        points.append((r*math.cos(theta), r*math.sin(theta)))
    segments.extend((start + j, start + (j + 1) % n) for j in range(n))

with open(CROSS_SECTION + ".poly", "w") as f:
    f.write(f"{len(points)} 2 0 0\n")
    for k, (x, y) in enumerate(points):
        f.write(f"{k} {x:.12f} {y:.12f}\n")
    f.write(f"{len(segments)} 0\n")
    for k, (a, b) in enumerate(segments):
        f.write(f"{k} {a} {b}\n")
    f.write("1\n0 0.0 0.0\n")

# p=PSLG, z=zero-based, q=quality, a=max area, Y=no Steiner points on the boundary
# (so boundary nodes stay exactly on the circles)
subprocess.run(["triangle", f"-pzYq{MIN_ANGLE}a{MAX_AREA}", CROSS_SECTION + ".poly"],
               check=True, stdout=subprocess.DEVNULL)

_, rows = read_rows(f"{CROSS_SECTION}.1.node")
xy = np.array([[float(r[1]), float(r[2])] for r in rows])
_, rows = read_rows(f"{CROSS_SECTION}.1.ele")
triangles = np.array([[int(r[1]), int(r[2]), int(r[3])] for r in rows])

for ext in (".poly", ".1.node", ".1.ele", ".1.poly"):
    if os.path.exists(CROSS_SECTION + ext):
        os.remove(CROSS_SECTION + ext)

# 2. Extrude: node (i, layer k) has index k*n2d + i
n2d = len(xy)
z_values = np.linspace(0.0, LENGTH, NUM_LAYERS + 1)
nodes = np.array([[x, y, z] for z in z_values for (x, y) in xy])

tets = []
for k in range(NUM_LAYERS):
    for tri in triangles:
        a, b, c = sorted(tri)               # sort so the diagonals are consistent
        A, B, C = (k*n2d + i for i in (a, b, c))
        At, Bt, Ct = (i + n2d for i in (A, B, C))
        tets.append([A, B, C, Ct])
        tets.append([A, B, Bt, Ct])
        tets.append([A, At, Bt, Ct])
tets = np.array(tets)

# 3. Orient tetrahedra to positive volume
p = nodes[tets]
signed_volumes = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0])
assert np.all(np.abs(signed_volumes) > 1e-12), "degenerate tetrahedron"
negative = signed_volumes < 0
tets[negative, 2], tets[negative, 3] = tets[negative, 3].copy(), tets[negative, 2].copy()

# Boundary faces are those belonging to exactly one tetrahedron
face_count = {}
for tet in tets:
    for omit in range(4):
        face = tuple(int(v) for j, v in enumerate(tet) if j != omit)
        key = tuple(sorted(face))
        face_count.setdefault(key, [0, face])[0] += 1
boundary_faces = [face for count, face in face_count.values() if count == 1]

with open(BASENAME + ".node", "w") as f:
    f.write(f"{len(nodes)} 3 0 0\n")
    for i, (x, y, z) in enumerate(nodes):
        f.write(f"{i} {x:.12f} {y:.12f} {z:.12f}\n")

with open(BASENAME + ".ele", "w") as f:
    f.write(f"{len(tets)} 4 0\n")
    for i, t in enumerate(tets):
        f.write(f"{i} {t[0]} {t[1]} {t[2]} {t[3]}\n")

with open(BASENAME + ".face", "w") as f:
    f.write(f"{len(boundary_faces)} 0\n")
    for i, face in enumerate(boundary_faces):
        f.write(f"{i} {face[0]} {face[1]} {face[2]}\n")

volume = np.abs(signed_volumes).sum()/6.0
print(f"Wrote {BASENAME}: {len(nodes)} nodes, {len(tets)} tetrahedra, "
      f"{len(boundary_faces)} boundary faces, volume {volume:.4f}")
