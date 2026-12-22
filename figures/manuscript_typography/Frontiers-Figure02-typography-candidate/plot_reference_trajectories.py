# Author: Narayanan Puthillathu
"""Render the reference concentration trajectories from the native source table."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def main():
    source = Path(__file__).resolve().parents[1] / "figure_sources/root/S1_source.csv"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=source)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    columns = ["time", "branch", "[Asp]", "[aKG]", "[NAA]"]
    trajectories = pd.read_csv(args.source, usecols=columns)
    branches = {
        branch: trajectories.loc[trajectories["branch"] == branch].sort_values("time")
        for branch in ("ON", "OFF")
    }
    if len(trajectories) != sum(map(len, branches.values())) or not np.array_equal(
        branches["ON"]["time"], branches["OFF"]["time"]
    ):
        raise ValueError("Expected paired ON and OFF trajectories on a common time grid")
    if not np.isfinite(trajectories.drop(columns="branch").to_numpy()).all():
        raise ValueError("The source contains nonfinite trajectory values")

    args.out.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10.3,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
    })
    figure, axes = plt.subplots(1, 3, figsize=(9, 3.2), layout="constrained")
    panels = (
        ("A  Aspartate", "[Asp]", "Aspartate (µM)", 1000),
        ("B  α-Ketoglutarate", "[aKG]", "α-Ketoglutarate (µM)", 1000),
        ("C  NAA", "[NAA]", "NAA (mM)", 1),
    )
    styles = (("ON", "#1f5a85", "-"), ("OFF", "#b85f2f", "--"))
    for axis, (title, column, ylabel, scale) in zip(axes, panels, strict=True):
        for branch, color, linestyle in styles:
            curve = branches[branch]
            axis.plot(
                curve["time"], scale * curve[column], color=color,
                linestyle=linestyle, linewidth=2.55, label=f"ASPNAT {branch}",
            )
        axis.set_xscale("symlog", linthresh=0.1)
        axis.set_xlim(0, 10000)
        axis.set_xticks([0, 1, 100, 10000], ["0", "1", "100", "10,000"])
        axis.set(xlabel="Time (min)", ylabel=ylabel)
        axis.set_title(title, loc="left", fontweight="bold")
    axes[1].set_ylim(top=200)
    axes[1].legend(loc="upper right", frameon=False, fontsize=10.3, handlelength=1.3)

    stem = args.out / "Figure2_reference_trajectories"
    figure.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white")
    figure.savefig(stem.with_suffix(".pdf"), facecolor="white")
    trajectories[columns].to_csv(args.out / "Figure2_reference_trajectories_source.csv", index=False)
    plt.close(figure)


if __name__ == "__main__":
    main()
