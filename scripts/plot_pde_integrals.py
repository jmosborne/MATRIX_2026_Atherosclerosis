#!/usr/bin/env python3
"""
Plot cell number, the domain integrals of each PDE, and the totals over all
cells of any CellData items (e.g. lipid_stored, the Lipid taken up by cells)
over time, from the pde_integrals.dat file written by PdeIntegralWriterModifier.

Usage:
    python3 plot_pde_integrals.py [path/to/pde_integrals.dat] [-o output.png]

The default input is the output of TestNodeBasedTwoPdesAnnularDomain:
    $CHASTE_TEST_OUTPUT/TestNodeBasedTwoPdesAnnularDomain_Atherosclerosis/
        results_from_time_0/pde_integrals.dat
where CHASTE_TEST_OUTPUT defaults to /home/chaste/Chaste/output (or
$CHASTE_TEST_OUTPUT if set). The figure is saved next to the data file
(pde_integrals.png) unless -o is given, and the plotted data are saved as a CSV
file next to the figure (pde_integrals.csv) unless --csv is given.
"""

import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def default_data_file():
    output_root = os.environ.get("CHASTE_TEST_OUTPUT", "/home/chaste/Chaste/output")
    return os.path.join(output_root,
                        "TestNodeBasedTwoPdesAnnularDomain_Atherosclerosis",
                        "results_from_time_0", "pde_integrals.dat")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data_file", nargs="?", default=default_data_file(),
                        help="pde_integrals.dat file to plot")
    parser.add_argument("-o", "--output", help="output image file (default: next to data file)")
    parser.add_argument("--csv", help="output CSV file of the plotted data (default: next to image file)")
    args = parser.parse_args()

    data = np.genfromtxt(args.data_file, names=True, delimiter="\t")
    time = data["time"]
    integral_columns = [name for name in data.dtype.names if name.startswith("integral_")]
    total_columns = [name for name in data.dtype.names if name.startswith("total_")]

    panels = [("num_cells", "Cell number")] + \
             [(name, "Integral of\n" + name[len("integral_"):]) for name in integral_columns] + \
             [(name, "Total " + name[len("total_"):] + "\nin cells") for name in total_columns]

    fig, axes = plt.subplots(len(panels), 1, figsize=(6, 2.6*len(panels)), sharex=True)
    for ax, (column, label) in zip(np.atleast_1d(axes), panels):
        ax.plot(time, data[column], lw=1.5)
        ax.set_ylabel(label)
        ax.grid(alpha=0.3)
    np.atleast_1d(axes)[-1].set_xlabel("Time")
    fig.tight_layout()

    output_file = args.output or os.path.join(os.path.dirname(os.path.abspath(args.data_file)),
                                              "pde_integrals.png")
    fig.savefig(output_file, dpi=150)
    print("Saved", output_file)

    # Save the plotted data (time and each panel's column) as CSV
    columns = ["time"] + [column for column, _ in panels]
    csv_file = args.csv or os.path.splitext(output_file)[0] + ".csv"
    np.savetxt(csv_file, np.column_stack([data[c] for c in columns]),
               delimiter=",", header=",".join(columns), comments="", fmt="%.10g")
    print("Saved", csv_file)


if __name__ == "__main__":
    main()
