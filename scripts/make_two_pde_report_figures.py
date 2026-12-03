#!/usr/bin/env python3
"""
Make the figures for the report on TestNodeBasedTwoPdesAnnularDomain
(docs/two_pde_annulus_report.tex), from the FE mesh in test/data and the
simulation output.

Usage:
    python3 make_two_pde_report_figures.py [--output-dir DIR] [--figures-dir DIR]

--output-dir defaults to
    $CHASTE_TEST_OUTPUT/TestNodeBasedTwoPdesAnnularDomain_Atherosclerosis/results_from_time_0
(CHASTE_TEST_OUTPUT defaults to /home/chaste/testoutput), and --figures-dir to
docs/figures in this project. Needs numpy and matplotlib only: the VTU files
written by Chaste (zlib-compressed, base64 appended data) are read directly.
"""

import argparse
import base64
import os
import re
import struct
import zlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MESH_BASE = os.path.join(PROJECT_DIR, "test", "data", "circular_annulus_inner30_outer50")

# Parameters of the simulation (must match the test)
R_IN, R_OUT = 30.0, 50.0
R_CELL_IN, R_CELL_OUT = 30.5, 49.5
DT = 1.0/200.0
SAMPLING_MULTIPLE = 200
BC_AMPLITUDE, BC_SIGMA = 1.0, 0.25
INSERTION_RATE_PER_UNIT_CCL2 = 0.05

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "figure.dpi": 150})


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------

def read_triangle_mesh(base):
    """Read a Triangle-format .node/.ele/.edge mesh (zero-based)."""
    def rows(fname):
        with open(fname) as f:
            lines = [l.split() for l in f if l.strip() and not l.startswith("#")]
        return lines[1:]
    nodes = np.array([[float(r[1]), float(r[2])] for r in rows(base + ".node")])
    eles = np.array([[int(r[1]), int(r[2]), int(r[3])] for r in rows(base + ".ele")])
    edges = np.array([[int(r[1]), int(r[2])] for r in rows(base + ".edge")])
    return nodes, eles, edges


_DTYPES = {"Float64": "<f8", "Float32": "<f4", "Int64": "<i8", "Int32": "<i4",
           "UInt64": "<u8", "UInt32": "<u4", "UInt8": "<u1"}


def read_vtu(fname):
    """
    Read a VTU file with zlib-compressed, base64-encoded appended data (as written
    by Chaste) and return a dict of arrays keyed by DataArray name.
    """
    with open(fname, "rb") as f:
        text = f.read().decode("latin-1")
    if 'header_type="UInt32"' not in text or "vtkZLibDataCompressor" not in text:
        raise RuntimeError(fname + ": only UInt32-header zlib-compressed VTU is supported")
    appended = text[text.index("<AppendedData"):]
    data = appended[appended.index("_") + 1:]
    data = data[:data.index("</AppendedData>")].strip()

    arrays = {}
    for m in re.finditer(r"<DataArray([^>]*)/?>", text):
        attrs = dict(re.findall(r'(\w+)="([^"]*)"', m.group(1)))
        if attrs.get("format") != "appended":
            continue
        offset = int(attrs["offset"])
        # Header: [num_blocks, block_size, last_block_size, compressed sizes...]
        first = base64.b64decode(data[offset:offset + 16])
        num_blocks = struct.unpack("<I", first[:4])[0]
        header_bytes = 4*(3 + num_blocks)
        header_len = 4*((header_bytes + 2)//3)
        header = struct.unpack("<%dI" % (3 + num_blocks),
                               base64.b64decode(data[offset:offset + header_len])[:header_bytes])
        comp_sizes = header[3:]
        body_len = 4*((sum(comp_sizes) + 2)//3)
        body = base64.b64decode(data[offset + header_len:offset + header_len + body_len])
        raw, pos = b"", 0
        for size in comp_sizes:
            raw += zlib.decompress(body[pos:pos + size])
            pos += size
        arr = np.frombuffer(raw, dtype=_DTYPES[attrs["type"]])
        ncomp = int(attrs.get("NumberOfComponents", "1"))
        arrays[attrs["Name"]] = arr.reshape(-1, ncomp) if ncomp > 1 else arr
    return arrays


def output_step(time):
    return int(round(time/DT))


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def figure_geometry(nodes, eles, edges, out):
    r_edge = np.linalg.norm(nodes[edges].mean(axis=1), axis=1)
    inner_edges = edges[r_edge < 0.5*(R_IN + R_OUT)]
    outer_edges = edges[r_edge >= 0.5*(R_IN + R_OUT)]
    tri = mtri.Triangulation(nodes[:, 0], nodes[:, 1], eles)

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6))
    ax = axes[0]
    ax.triplot(tri, color="0.75", lw=0.25)
    for e in inner_edges:
        ax.plot(*nodes[e].T, color="tab:red", lw=1.5)
    for e in outer_edges:
        ax.plot(*nodes[e].T, color="tab:blue", lw=1.5)
    t = np.linspace(0, 2*np.pi, 400)
    for r in (R_CELL_IN, R_CELL_OUT):
        ax.plot(r*np.cos(t), r*np.sin(t), "k--", lw=0.8)
    # Gaussian flux profiles, drawn radially (inward on inner boundary, outward on outer)
    th = np.linspace(-np.pi, np.pi, 400)
    g = BC_AMPLITUDE*np.exp(-th**2/(2*BC_SIGMA**2))
    ax.fill(np.r_[(R_IN - 8*g)*np.cos(th), R_IN*np.cos(th[::-1])],
            np.r_[(R_IN - 8*g)*np.sin(th), R_IN*np.sin(th[::-1])], color="tab:red", alpha=0.3, lw=0)
    ax.fill(np.r_[(R_OUT + 8*g)*np.cos(th), R_OUT*np.cos(th[::-1])],
            np.r_[(R_OUT + 8*g)*np.sin(th), R_OUT*np.sin(th[::-1])], color="tab:blue", alpha=0.3, lw=0)
    ax.annotate("Lipid influx", xy=(R_IN - 8, -1), xytext=(-2, -16), color="tab:red",
                arrowprops=dict(arrowstyle="->", color="tab:red"), ha="center")
    ax.annotate("CCL2 influx", xy=(R_OUT + 8, 0), xytext=(40, 52), color="tab:blue",
                arrowprops=dict(arrowstyle="->", color="tab:blue"), ha="center")
    ax.text(0, 12, r"$\Gamma_{\mathrm{in}}$: $r=30$" "\n" r"$\Gamma_{\mathrm{out}}$: $r=50$",
            ha="center", va="center")
    ax.plot([], [], color="tab:red", label=r"$\Gamma_{\mathrm{in}}$")
    ax.plot([], [], color="tab:blue", label=r"$\Gamma_{\mathrm{out}}$")
    ax.plot([], [], "k--", lw=0.8, label="cell region bounds")
    ax.legend(loc="lower left", fontsize=7, frameon=False)
    ax.set_aspect("equal")
    ax.set_xlim(-62, 62)
    ax.set_ylim(-62, 62)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    ax.set_title("(a) Domain, boundaries and flux profiles")

    ax = axes[1]
    ax.triplot(tri, color="0.4", lw=0.4)
    for e in inner_edges:
        ax.plot(*nodes[e].T, color="tab:red", lw=1.5)
    for e in outer_edges:
        ax.plot(*nodes[e].T, color="tab:blue", lw=1.5)
    ax.plot(R_CELL_IN*np.cos(t), R_CELL_IN*np.sin(t), "k--", lw=0.8)
    ax.plot(R_CELL_OUT*np.cos(t), R_CELL_OUT*np.sin(t), "k--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlim(27, 52)
    ax.set_ylim(-8, 8)
    ax.set_xlabel("$x$")
    ax.set_title("(b) FE mesh near $\\theta=0$")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def figure_flux_profile(out):
    th = np.linspace(-np.pi, np.pi, 800)
    g = BC_AMPLITUDE*np.exp(-th**2/(2*BC_SIGMA**2))
    fig, ax = plt.subplots(figsize=(4.2, 2.4))
    ax.plot(th, g, color="k")
    ax.axvspan(-BC_SIGMA, BC_SIGMA, color="0.85")
    ax.set_xlabel(r"$\theta$ (rad)")
    ax.set_ylabel(r"$g(\theta)$")
    ax.set_xlim(-np.pi, np.pi)
    ax.set_xticks([-np.pi, -np.pi/2, 0, np.pi/2, np.pi])
    ax.set_xticklabels([r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


# Cells are coloured by stored lipid from white (none) to black (most)
STORED_CMAP = "Greys"


def max_lipid_stored(output_dir, time):
    """Largest lipid_stored over all cells at the given time (stored lipid only increases)."""
    cells = read_vtu(os.path.join(output_dir, "results_%d.vtu" % output_step(time)))
    stored = cells.get("lipid_stored", np.zeros(0))
    return float(stored.max()) if len(stored) else 1.0


def figure_snapshots(output_dir, times, out):
    vmax = max_lipid_stored(output_dir, max(times))
    fig, axes = plt.subplots(2, len(times), figsize=(2.6*len(times), 6.0), layout="constrained")
    sc = None
    for col, time in enumerate(times):
        step = output_step(time)
        cells = read_vtu(os.path.join(output_dir, "results_%d.vtu" % step))
        cell_xy = cells["Vertex positions"][:, :2] if "Vertex positions" in cells else np.zeros((0, 2))
        stored = cells["lipid_stored"] if "lipid_stored" in cells else np.zeros(len(cell_xy))
        for row, name in enumerate(("CCL2", "Lipid")):
            pde = read_vtu(os.path.join(output_dir, "pde_results_%s_%d.vtu" % (name, step)))
            xy = pde["Vertex positions"][:, :2]
            conn = pde["connectivity"].reshape(-1, 3)
            tri = mtri.Triangulation(xy[:, 0], xy[:, 1], conn)
            ax = axes[row, col]
            tpc = ax.tripcolor(tri, pde[name], shading="gouraud", cmap="viridis")
            if len(cell_xy):
                sc = ax.scatter(cell_xy[:, 0], cell_xy[:, 1], c=stored, cmap=STORED_CMAP, vmin=0.0, vmax=vmax,
                                s=3.0, edgecolor="0.5", lw=0.15)
            ax.set_aspect("equal")
            ax.set_xlim(-52, 52)
            ax.set_ylim(-52, 52)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.set_title("%s, $t=%g$ (%d cells)" % (name, time, len(cell_xy)))
            cb = fig.colorbar(tpc, ax=ax, fraction=0.046, pad=0.02)
            cb.ax.tick_params(labelsize=7)
    if sc is not None:
        cb = fig.colorbar(sc, ax=axes, orientation="horizontal", fraction=0.04, pad=0.02, aspect=50)
        cb.set_label("cell lipid_stored (all panels)")
        cb.ax.tick_params(labelsize=7)
    fig.savefig(out, dpi=200)
    plt.close(fig)


def figure_lipid_stored(output_dir, time, out):
    step = output_step(time)
    cells = read_vtu(os.path.join(output_dir, "results_%d.vtu" % step))
    xy = cells["Vertex positions"][:, :2]
    stored = cells["lipid_stored"]
    r = np.linalg.norm(xy, axis=1)
    theta = np.arctan2(xy[:, 1], xy[:, 0])

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    ax = axes[0]
    t = np.linspace(0, 2*np.pi, 400)
    for rr in (R_IN, R_OUT):
        ax.plot(rr*np.cos(t), rr*np.sin(t), color="0.6", lw=0.8)
    sc = ax.scatter(xy[:, 0], xy[:, 1], c=stored, s=4, cmap=STORED_CMAP, vmin=0.0, edgecolor="0.5", lw=0.15)
    fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02, label="lipid_stored")
    ax.set_aspect("equal")
    ax.set_xlim(-52, 52)
    ax.set_ylim(-52, 52)
    ax.set_title("(a) Cells coloured by stored Lipid, $t=%g$" % time)
    ax.set_xticks([])
    ax.set_yticks([])

    ax = axes[1]
    sc = ax.scatter(theta, r, c=stored, s=4, cmap=STORED_CMAP, vmin=0.0, edgecolor="0.5", lw=0.15)
    ax.axhline(R_CELL_IN, color="0.5", ls="--", lw=0.8)
    ax.axhline(R_CELL_OUT, color="0.5", ls="--", lw=0.8)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_ylim(R_IN, R_OUT)
    ax.set_xlabel(r"$\theta$ (rad)")
    ax.set_ylabel("$r$")
    ax.set_title("(b) Cell positions in $(\\theta, r)$")
    fig.tight_layout()
    fig.savefig(out, dpi=200)
    plt.close(fig)


def figure_inner_boundary_ccl2(output_dir, nodes, edges, profile_times, end_time, data, out):
    r_edge = np.linalg.norm(nodes[edges].mean(axis=1), axis=1)
    inner_edges = edges[r_edge < 0.5*(R_IN + R_OUT)]
    inner_nodes = np.unique(inner_edges)
    theta_nodes = np.arctan2(nodes[inner_nodes, 1], nodes[inner_nodes, 0])
    order = np.argsort(theta_nodes)
    lengths = np.linalg.norm(nodes[inner_edges[:, 0]] - nodes[inner_edges[:, 1]], axis=1)

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax = axes[0]
    for time in profile_times:
        u = read_vtu(os.path.join(output_dir, "pde_results_CCL2_%d.vtu" % output_step(time)))["CCL2"]
        ax.plot(theta_nodes[order], u[inner_nodes][order], label="$t=%g$" % time)
    ax.set_xlim(-np.pi, np.pi)
    ax.set_xlabel(r"$\theta$ (rad)")
    ax.set_ylabel(r"$c$ on $\Gamma_{\mathrm{in}}$")
    ax.set_title("(a) CCL2 on the inner boundary")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)

    times = np.arange(0, end_time + 0.5, 1.0)
    integrals = []
    for time in times:
        u = read_vtu(os.path.join(output_dir, "pde_results_CCL2_%d.vtu" % output_step(time)))["CCL2"]
        u = np.maximum(u, 0.0)
        integrals.append(np.sum(lengths*0.5*(u[inner_edges[:, 0]] + u[inner_edges[:, 1]])))
    integrals = np.array(integrals)
    expected = np.concatenate([[0], np.cumsum(INSERTION_RATE_PER_UNIT_CCL2*0.5*(integrals[1:] + integrals[:-1]))])

    ax = axes[1]
    ax.plot(times, expected, color="k", label=r"$\int_0^t k_{\mathrm{ins}} I(s)\,ds$")
    ax.plot(data["time"], data["num_cells"], color="tab:orange", ls="--", label="cells inserted")
    ax.set_xlabel("$t$")
    ax.set_ylabel("number of cells")
    ax.set_title("(b) Expected vs actual insertions")
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    return times, integrals


def figure_time_series(data, out):
    panels = [("num_cells", "Cell number"),
              ("integral_CCL2", r"$\int_\Omega c\,dA$"),
              ("integral_Lipid", r"$\int_\Omega \ell\,dA$"),
              ("total_lipid_stored", r"$\sum_i s_i$")]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.6), sharex=True)
    for ax, (column, label) in zip(axes.flat, panels):
        ax.plot(data["time"], data[column], color="k", lw=1.2)
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    for ax in axes[1]:
        ax.set_xlabel("$t$")
    # Lipid balance check on the stored-lipid panel
    influx = BC_AMPLITUDE*BC_SIGMA*np.sqrt(2*np.pi)*R_IN*data["time"]
    ax = axes[1, 1]
    ax.plot(data["time"], influx, color="tab:red", ls=":", lw=1.2, label="total Lipid influx")
    ax.plot(data["time"], data["integral_Lipid"] + data["total_lipid_stored"], color="tab:blue",
            ls="--", lw=1.0, label=r"$\int_\Omega \ell\,dA + \sum_i s_i$")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def main():
    default_output = os.path.join(os.environ.get("CHASTE_TEST_OUTPUT", "/home/chaste/testoutput"),
                                  "TestNodeBasedTwoPdesAnnularDomain_Atherosclerosis", "results_from_time_0")
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", default=default_output, help="simulation results directory")
    parser.add_argument("--figures-dir", default=os.path.join(PROJECT_DIR, "docs", "figures"))
    args = parser.parse_args()
    os.makedirs(args.figures_dir, exist_ok=True)

    data = np.genfromtxt(os.path.join(args.output_dir, "pde_integrals.dat"), names=True, delimiter="\t")
    end_time = float(data["time"][-1])
    nodes, eles, edges = read_triangle_mesh(MESH_BASE)

    figure_geometry(nodes, eles, edges, os.path.join(args.figures_dir, "geometry.pdf"))
    figure_flux_profile(os.path.join(args.figures_dir, "flux_profile.pdf"))
    snapshot_times = [end_time/4, end_time/2, end_time]
    figure_snapshots(args.output_dir, snapshot_times, os.path.join(args.figures_dir, "snapshots.png"))
    figure_lipid_stored(args.output_dir, end_time, os.path.join(args.figures_dir, "lipid_stored.png"))
    times, integrals = figure_inner_boundary_ccl2(args.output_dir, nodes, edges, snapshot_times, end_time,
                                                  data, os.path.join(args.figures_dir, "inner_boundary_ccl2.pdf"))
    figure_time_series(data, os.path.join(args.figures_dir, "time_series.pdf"))

    # Numbers quoted in the report
    print("end time %g: cells %d, CCL2 %.1f, Lipid %.1f, stored %.1f"
          % (end_time, data["num_cells"][-1], data["integral_CCL2"][-1],
             data["integral_Lipid"][-1], data["total_lipid_stored"][-1]))
    print("first cell at t =", data["time"][np.argmax(data["num_cells"] > 0)])
    print("inner-boundary CCL2 integral at t=50,100,150,200:",
          [round(float(integrals[int(t)]), 2) for t in (50, 100, 150, 200) if t <= end_time])
    print("mesh: %d nodes, %d elements, %d boundary edges" % (len(nodes), len(eles), len(edges)))
    print("Figures written to", args.figures_dir)


if __name__ == "__main__":
    main()
