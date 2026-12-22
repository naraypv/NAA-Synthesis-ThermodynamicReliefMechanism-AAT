# Figure R7 reproduction

Run from this directory using the plotting environment:

```bash
python -m pip install -r requirements.txt
python plot_r7.py --out reproduced_R7
```

The output directory must be new. An alternative source directory can be supplied with `--source-dir`. All paths are resolved from CLI inputs or the script location. The script verifies the supplied source hashes and creates 300-dpi PNG, PDF and SVG files plus the scientific caption and a reproduction receipt. It imports no simulation engine and performs no biological integration or parameter fitting.

The eight central fitted-timing points and associated counts are read directly from the native figure-source CSVs. The same original Matplotlib rendering statements are retained. Source tables additionally provide the native and already fitted enrichment curves, observation-status table and compact preparation-specific summaries; they are not measured time courses. The four points per moiety represent 972 repeated mappings, not 972 independent curves. The full scientific interpretation and precursor assumptions are in the supplied caption.

The complete native raw physiology dataset is distributed separately. This plotting package needs only its included source tables. It is separate from the supplementary simulation-code archive.
