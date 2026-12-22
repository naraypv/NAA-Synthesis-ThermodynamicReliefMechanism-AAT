# Native extension figure reproduction

This reporting script reads the accepted native extension data. It does not load, translate or execute a biological model. It requires Python, NumPy and Matplotlib. The production figures were rendered with Python 3.11.14 and NumPy 2.3.5.

Extract the scientific data archive, then run from any directory. Supply the directory that contains `antimony_results/extensions_v2` as `--data-root`.

```sh
python build_figures.py --data-root path/to/scientific-data --output rebuilt-extension-figures --bundle rebuilt-extension-figures.zip
```

Both output paths must be new. The preserved extension methods file is supplied beside the script. An alternative location can be passed with `--methods`.

The script writes R5, R6, S7 and S8 in PNG, PDF and SVG, their exact plotted CSVs, captions, the methods text and run/source-hash provenance. It verifies ZIP CRC and all figure-manifest entries. `TRANSFORMATION.json` records the portable adaptation. No numerical simulation or parameter selection is performed. Existing data and simulation sources remain unchanged.
