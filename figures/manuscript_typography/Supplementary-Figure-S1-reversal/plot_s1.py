# Author: Narayanan Puthillathu
"""Render early AAT trajectories and the state-dependent reversal criterion."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    data = pd.read_csv(args.source)
    args.out.mkdir(parents=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11, "axes.titlesize": 12,
        "axes.labelsize": 11, "xtick.labelsize": 10, "ytick.labelsize": 10,
        "legend.fontsize": 10, "axes.spines.top": False, "axes.spines.right": False,
        "savefig.facecolor": "white", "pdf.fonttype": 42, "svg.fonttype": "none",
    })
    fig = plt.figure(figsize=(8.3, 6.8), layout="constrained")
    grid = fig.add_gridspec(2, 2)
    asp = fig.add_subplot(grid[0, 0])
    flux = fig.add_subplot(grid[0, 1])
    quotient = fig.add_subplot(grid[1, :])

    for branch, color in (("OFF", "#1f5a85"), ("ON", "#b85f2f")):
        rows = data.loc[data.branch == branch].sort_values("time")
        early = rows.loc[rows.time <= 0.1]
        asp.plot(early.time, 1000 * early["[Asp]"], color=color, label=branch, lw=2.3)
        flux.plot(early.time, early.J_AAT, color=color, label=branch, lw=2.3)
        quotient.plot(rows.time, rows.Q_over_Keq, color=color, label=branch, lw=2.3)

    asp.set(xlabel="Time (min)", ylabel="Matrix aspartate (µM)")
    asp.set_ylim(48, 117)
    flux.set(xlabel="Time (min)", ylabel="AAT flux (nmol min⁻¹ mg⁻¹)")
    quotient.axhline(1, color="#5b6570", ls="--", lw=1.2)
    quotient.set(xlabel="Time (min)", ylabel="Reaction quotient / equilibrium constant")
    quotient.set_xscale("symlog", linthresh=0.01)
    quotient.set_xlim(0, 10000)
    quotient.set_ylim(0.18, 1.25)
    quotient.set_xticks([0, 1, 100, 10000], ["0", "1", "100", "10,000"])
    for axis, heading in (
        (asp, "A  Early matrix aspartate"),
        (flux, "B  Early AAT flux"),
        (quotient, "C  State-dependent reversal criterion"),
    ):
        axis.set_title(heading, loc="left", fontweight="bold", pad=10)
        axis.legend(loc="upper right", frameon=False)

    for suffix in ("png", "pdf", "svg"):
        fig.savefig(args.out / f"S1_trajectory_reversal.{suffix}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
