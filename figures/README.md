# Native Antimony revision: figures and reporting

**Author:** Narayanan Puthillathu

**Correspondence:** [puthillathu.1@osu.edu](mailto:puthillathu.1@osu.edu)

This folder contains the 15 source figures, their exact plotted tables and captions and separate reporting scripts. It contains no new biological simulations. The simulation code and full scientific data are distributed in their own archives.

See the [figure concordance](../README.md#figure-numbering) for the six supplementary figures in the final manuscript.

## Contents

- `figures/`: R1–R7 and S1–S8 as 300-dpi PNG and vector PDF/SVG.
- `figure_sources/`: unchanged CSVs used to construct the approved figures. Many columns record repeated deterministic mappings, not biological replicates.
- `figure_index.json`: figure titles, captions and relative image paths.
- `provenance/`: original group-level methods, source hashes, captions and manifests. These are preserved provenance records; original asset names in those manifests refer to their source bundles. The top-level `MANIFEST.sha256` checks this release's actual names.
- `reporting/`: portable plotting code, separated from the supplementary simulation archive.

The figure assets are the visually reviewed publication versions. Root figures were rendered under Python 3.12.14, NumPy 2.3.5, pandas 2.2.3 and Matplotlib 3.10.8. The R4/S5/S6, extension and R7 approved assets were rendered in the scientific environment; the R7 reproduction requirements preserve Matplotlib 3.10.7. Minor vector serialization or font differences can depend on the plotting environment. All plotted numerical values remain the native source values.

## Reproduce figures

Install the root plotting requirements in a suitable plotting environment. From the figures directory:

```bash
python -m pip install -r requirements.txt
python reporting/root/plot_root_figures.py --output reproduced/root
python reporting/r7/plot_r7.py --out reproduced/r7
```

The root group uses four included unmodified input tables. R7 uses the included native source curves and already fitted points; plotting does not perform fitting. Its own requirements file specifies the exact environment used for the byte-identical PNG reproduction check.

For the complete dataset, run this command from the figures directory.

    python ../data/NAA_Native_Simulation_Data/extract_data.py --destination ../native_data

```bash
python reporting/uncertainty/plot_uncertainty_native.py --root ../native_data --out reproduced/uncertainty
python reporting/extensions/build_figures.py --data-root ../native_data --output reproduced/extensions --bundle reproduced/extensions.zip
```

Every output directory must be new. Each group checks its source records or manifests. No plotting script imports an ODE solver, runs an Antimony model, or changes the input data. The full data manifests and normalization receipts bridge any public path-only metadata transformation to its original source.

The manuscript's scientific limitations apply equally to every figure: normalization and capacities are assumed or conditionally matched, all reported intervals are scenario distributions or explicitly identified source bands, and the reduced networks do not establish in vivo flux magnitudes, chronic disease effects or net ATP benefits.
