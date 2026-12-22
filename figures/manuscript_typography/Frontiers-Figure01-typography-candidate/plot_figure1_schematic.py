# Author: Narayanan Puthillathu
"""Draw the Figure 1 conceptual pathway with explicit compartment boundaries."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--out", type=Path, required=True)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)
mpl.rcParams.update({"font.family":"DejaVu Sans", "pdf.fonttype":42})
fig = plt.figure(figsize=(8.8, 3.45), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 100), ylim=(0, 40))
ax.axis("off")

ink = "#142838"
blue = "#21516d"
teal = "#15645e"
rust = "#895125"
soft = "#f1f7fa"
ax.add_patch(Rectangle((1.2, 1.8), 72.8, 35.8, facecolor=soft, edgecolor="#7a8a98", linewidth=1.1))
ax.add_patch(Rectangle((74.0, 1.8), 24.7, 35.8, facecolor="#fbfaf7", edgecolor="#7a8a98", linewidth=1.1))

def label(x, y, s, color=ink, size=10.5, ha="center", weight="normal"):
    ax.text(x, y, s, color=color, fontsize=max(size, 10.1), ha=ha, va="center", weight=weight, zorder=5)

def arrow(start, end, color, style="-|>", dashed=False):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle=style, mutation_scale=12, color=color,
                                 linewidth=2.5, linestyle="--" if dashed else "-", zorder=3))

label(3.5, 34.5, "Mitochondrial matrix", ha="left", weight="bold")
label(86.4, 34.5, "Outside matrix", weight="bold")
label(15.0, 27.5, "Glutamate + OAA")
label(53.8, 27.5, "Aspartate + α-ketoglutarate")
label(32.6, 30.1, "GOT2", blue, 10, weight="bold")
arrow((25.2, 27.5), (39.0, 27.5), blue, "<|-|>")
label(43.0, 24.0, "α-Ketoglutarate can enter the TCA cycle", size=10.1)
label(15.5, 16.9, "OAA + acetyl-CoA")
label(15.5, 11.3, "Citrate + CoASH")
label(22.4, 14.1, "Citrate synthase", rust, 8.6, ha="left")
arrow((15.5, 15.6), (15.5, 12.7), rust)
label(46.5, 16.9, "Aspartate + acetyl-CoA")
label(46.5, 11.3, "NAA + CoASH")
label(52.0, 14.1, "ASPNAT", teal, 8.6, ha="left", weight="bold")
arrow((46.5, 15.6), (46.5, 12.7), teal)
label(65.8, 23.4, "Aspartate", blue, 9)
label(86.7, 23.4, "Aspartate", blue, 9)
arrow((67.3, 21.8), (84.8, 21.8), blue)
label(65.8, 14.8, "Glutamate", blue, 9)
label(86.7, 14.8, "Glutamate", blue, 9)
arrow((84.8, 16.4), (67.3, 16.4), blue)
label(77.5, 19.1, "AGC1", blue, 9.7, weight="bold")
label(57.3, 6.2, "NAA", teal, 9, ha="right")
label(86.5, 6.2, "Effective NAA loss", teal, 9)
arrow((58.2, 6.2), (76.3, 6.2), teal, dashed=True)

fig.savefig(args.out / "Figure1_schematic.pdf")
fig.savefig(args.out / "Figure1_schematic.png", dpi=300)
fig.savefig(args.out / "Figure1_schematic.jpeg", dpi=300, pil_kwargs={"quality":96})
plt.close(fig)
