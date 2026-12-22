# Author: Narayanan Puthillathu
"""Recreate Figure R7 from supplied native figure-source CSVs; no simulations."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import shutil

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

BLUE, ORANGE, OLIVE = '#1f5a85', '#b85f2f', '#627d38'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, default=Path(__file__).resolve().parent / 'sources')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    source = args.source_dir.resolve()
    out = args.out.resolve()
    manifest = json.loads((source / 'source_manifest.json').read_text())
    for name, expected in manifest.items():
        if digest(source / name) != expected['sha256']:
            raise RuntimeError(f'Source file changed: {name}')
    out.mkdir(parents=True, exist_ok=False)
    raw = read_csv(source / 'figure_R7_fit_source.csv')
    assert len(raw) == 8
    selected, benchmarks = {}, {}
    counts = [{key: value if key == 'benchmark_id' else int(value)
               for key, value in row.items()}
              for row in read_csv(source / 'figure_R7_mapping_counts.csv')]
    for bid in ['choi2004_rat_acetyl', 'choi2004_rat_aspartyl']:
        rows = [dict(row) for row in raw if row['benchmark_id'] == bid]
        assert len(rows) == 4
        for row in rows:
            for key in ['matrix_residence_h', 'precursor_aware_fitted_tau_h']:
                row[key] = float(row[key])
        rows.sort(key=lambda row: row['matrix_residence_h'])
        selected[bid] = rows
        first = rows[0]
        benchmarks[bid] = {
            'label_tau_h': float(first['reported_tau_central_h']),
            'label_tau_spread_h': float(first['reported_tau_spread_h']),
            'flux_umol_g_h': float(first['central_rate_umol_g_h']),
            'pool_anchor_umol_g': float(first['pool_calibration_umol_g'])}
        count = next(item for item in counts if item['benchmark_id'] == bid)
        assert count['distinct_native_timing_curves'] == 4
        assert count['positive_external_residence_rows'] == 972
        assert all(int(row['represented_mapping_count']) == 243 for row in rows)
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 12, 'axes.labelsize': 12,
        'axes.titlesize': 13, 'xtick.labelsize': 11, 'ytick.labelsize': 11,
        'axes.edgecolor': 'black', 'axes.labelcolor': 'black', 'text.color': 'black',
        'xtick.color': 'black', 'ytick.color': 'black', 'figure.facecolor': 'white',
        'axes.facecolor': 'white', 'savefig.facecolor': 'white', 'pdf.fonttype': 42,
        'ps.fonttype': 42, 'svg.fonttype': 'none'})
    fig, axes = plt.subplots(1, 2, figsize=(8.3, 5.0), sharey=True)
    fig.subplots_adjust(left=.10, right=.975, bottom=.29, top=.82, wspace=.20)
    for ax, bid, color, letter in zip(axes, selected, [BLUE, ORANGE], ['A', 'B']):
        rows = selected[bid]; b = benchmarks[bid]
        x = np.asarray([r['matrix_residence_h'] for r in rows])
        y = np.asarray([r['precursor_aware_fitted_tau_h'] for r in rows])
        ax.axhspan(b['label_tau_h'] - b['label_tau_spread_h'], b['label_tau_h'] + b['label_tau_spread_h'],
                   facecolor=OLIVE, alpha=.16, edgecolor='none', zorder=0)
        ax.axhline(b['label_tau_h'], color=OLIVE, ls=(0, (4, 3)), lw=1.3, zorder=1)
        ax.plot(x, y, color=color, marker='o', ms=7.3, lw=1.8, zorder=3)
        for xi, yi in zip(x, y):
            ax.annotate(f'{yi:.2f}', (xi, yi), xytext=(0, 7), textcoords='offset points',
                        ha='center', va='bottom', fontsize=10.5)
        ax.set_xscale('log')
        ax.set_xlim(.12, 7.5)
        ax.set_xticks(x, ['0.17', '0.56', '1.67', '5.56'])
        ax.minorticks_off()
        ax.set_ylim(8, 16.5)
        ax.set_yticks([8, 10, 12, 14, 16])
        ax.grid(axis='y', color='#dddddd', linewidth=.65)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_title(f'{letter}  {rows[0]["moiety"]} moiety', loc='left', fontweight='bold', pad=31)
        ax.text(0, 1.035, f'Rate {b["flux_umol_g_h"]:.2f} µmol/g/h; pool {b["pool_anchor_umol_g"]:.1f} µmol/g',
                transform=ax.transAxes, fontsize=10.5, va='bottom')
        count = next(c for c in counts if c['benchmark_id'] == bid)
        box = ax.get_position()
        fig.text((box.x0 + box.x1) / 2, .145,
            f'Within band: {count["distinct_curves_within_band"]}/4 distinct curves\n'
            f'{count["mapped_conditions_within_band"]}/972 mapped conditions',
            ha='center', va='top', fontsize=11.3, linespacing=1.25)
    axes[0].set_ylabel('Precursor-aware fitted τ (h)', labelpad=8)
    fig.supxlabel('Matrix NAA residence time (h)', y=.188, fontsize=12)
    handles = [Line2D([], [], color='black', marker='o', lw=1.6, ms=5.5, label='Native model fit'),
               Patch(facecolor=OLIVE, alpha=.16, label='Reported descriptive band'),
               Line2D([], [], color=OLIVE, ls=(0, (4, 3)), lw=1.3, label='Reported central τ')]
    fig.legend(handles=handles, loc='lower center', bbox_to_anchor=(.5, .005), ncol=3,
               frameon=False, fontsize=10.5, handlelength=1.8, columnspacing=1.5)
    stem = out / 'figure_R7_physiology'
    fig.savefig(stem.with_suffix('.png'), dpi=300)
    fig.savefig(stem.with_suffix('.pdf'), metadata={'Title': 'Central rate and pool constraints on modeled NAA labeling', 'Author': None})
    fig.savefig(stem.with_suffix('.svg'), metadata={'Title': 'Central rate and pool constraints on modeled NAA labeling', 'Creator': 'Matplotlib'})
    plt.close(fig)
    shutil.copyfile(source / 'figure_R7_caption.md', out / 'figure_R7_caption.md')
    provenance = {
        'figure': 'R7',
        'method': 'Render the supplied native figure-source CSV values; no biological integration, parameter fitting or observation recalculation.',
        'source_files': manifest,
        'plot_script_sha256': digest(__file__),
        'numpy': np.__version__,
        'matplotlib': matplotlib.__version__,
        'canvas_inches': [8.3, 5.0],
        'png_dpi': 300,
        'output_files': {path.name: {'sha256': digest(path), 'bytes': path.stat().st_size}
                         for path in sorted(out.iterdir()) if path.is_file()}}
    (out / 'figure_R7_reproduction.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(json.dumps({'figure': 'R7', 'source_rows': len(raw), 'output_files': provenance['output_files']}))


if __name__ == '__main__':
    main()
