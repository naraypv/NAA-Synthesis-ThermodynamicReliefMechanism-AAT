# Author: Narayanan Puthillathu
"""Plot complementary flux and pool outputs from qualified native pairs."""
from argparse import ArgumentParser
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


parser = ArgumentParser(description=__doc__)
parser.add_argument('--sources', type=Path, required=True)
parser.add_argument('--out', type=Path, required=True)
args = parser.parse_args()

grid = pd.read_csv(args.sources / 'S2_source.csv', usecols=['accepted', 'parameter_OAA', 'parameter_AcCoA', 'aspnat_on', 'asp_export_off', 'asp_export_on'])
capacity = pd.read_csv(args.sources / 'S3_source.csv').query("family == 'aspnat_capacity'").copy()
assert len(grid) == 441 and grid.accepted.all()
assert len(capacity) == 42 and capacity.accepted.all()
assert grid[['parameter_OAA', 'parameter_AcCoA']].drop_duplicates().shape[0] == 441
assert (grid.asp_export_off > 0).all()
assert np.allclose(capacity.aspnat_on, 0.01 * capacity.on_NAA, atol=1e-9)
grid['residual_export_pct'] = 100 * grid.asp_export_on / grid.asp_export_off

fig, axes = plt.subplots(2, 2, figsize=(8.3, 6.1), layout='constrained')
for ax, field, title, units in zip(
    axes[0], ['aspnat_on', 'residual_export_pct'],
    ['A  ASPNAT flux', 'B  Residual aspartate export'],
    ['nmol min⁻¹ mg⁻¹ reference protein', '% of matched OFF export'],
):
    values = grid.pivot(index='parameter_OAA', columns='parameter_AcCoA', values=field)
    image = ax.pcolormesh(values.columns * 1000, values.index * 1000, values,
                          shading='nearest', cmap='viridis')
    ax.scatter(14, 0.16, s=35, facecolors='none', edgecolors='white')
    ax.set(xscale='log', yscale='log', xlabel='Clamped acetyl-CoA (µM)',
           ylabel='Clamped OAA (µM)')
    ax.set_title(title, loc='left', fontweight='bold')
    fig.colorbar(image, ax=ax, label=units)

for ax, species, multiplier, title, unit in zip(
    axes[1], ['Asp', 'NAA'], [1000, 1],
    ['C  Matrix aspartate', 'D  Matrix NAA'], ['µM', 'mM'],
):
    for law, name, color in [('effective', 'Effective AAT', '#1f5a85'),
                             ('pingpong', 'Ping-pong AAT', '#b85f2f')]:
        rows = capacity[capacity.law == law].sort_values('percent_of_reference')
        for branch, line in [('on', '-'), ('off', '--')]:
            ax.plot(rows.percent_of_reference, rows[f'{branch}_{species}'] * multiplier,
                    linestyle=line, color=color, marker='o' if law == 'effective' else None,
                    markevery=4, markersize=2.5, label=f'{name}, {branch.upper()}')
    ax.axvline(100, color='0.55', linestyle=':', linewidth=0.8)
    ax.set(xlabel='ASPNAT capacity (% of reference)', ylabel=f'{species} ({unit})')
    ax.set_title(title, loc='left', fontweight='bold')
axes[1, 0].set_ylim(top=166)
axes[1, 0].legend(loc='upper right', fontsize=7, frameon=False)
args.out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(args.out, dpi=300)
