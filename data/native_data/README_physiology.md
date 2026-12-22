# Native NAA physiology data

This archive contains every file from the accepted native physiology production run and its accepted compact qualification run. Biological dynamics were executed from Antimony through Tellurium/libRoadRunner. The production directory contains complete native branch and group records, source snapshots, configuration, attempts and event ledger, observation mappings, calibration surfaces, native and fitted label curves, physical reservoir trajectories, comparison curves, numerical checks and summaries. Compressed CSV files remain byte-identical to their original native output files.

## Directories

- `antimony_results/physiology_v1`: accepted complete production data.
- `antimony_results/physiology_smoke_v3`: accepted compact numerical qualification.
- `physiology_provenance`: source/export identities, normalization rule, complete row counts and export manifest.

The original run manifests retain the original hashes. Seven metadata-containing records are exported with the private project-root prefix removed from path strings. Their original and exported hashes, sizes and replacement counts are listed in `NORMALIZATION.json`. All numerical values and order are preserved. Use `EXPORT_MANIFEST.json` to verify the public files; retain the original run manifests to trace the original execution identities. No output is regenerated or fitted during export.

## Scientific interpretation

The production design comprises 1,215 paired matrix conditions, 135 unique OFF systems, 121,500 fixed observation mappings, 12,150 calibration rows, 125 label-grid curves, 39 distinct calibration timing curves, and 38 reservoir branches. The methods in each source snapshot specify the equations, normalization, parameters, fitting windows and acceptance checks.

The 972 positive-residence central mappings for each Choi moiety represent four unique timing curves, each reused by 243 matrix conditions. Zero acetyl curves and three aspartyl curves fall in their respective reported fitted-time bands. The corresponding repeated mapping counts are 0/972 and 729/972. These are deterministic model-to-model consistency results, not independent biological samples or refits of measured time courses. Normalized label fraction is enrichment divided by its asymptote, not an assumption of 100% carbon-13 labeling. Total-label t63 and the fitted labeling time constant are separate estimands.

The human benchmark is rate-only. The Xu comparison uses a transferred pool and has no matched labeling-time benchmark. Zero placeholders in generic summary fields for these unavailable tests must not be read as failed observations. The labeled figure-source observation-status table supplied with Figure R7 states these unavailable comparisons explicitly.

The complete source qualification is supplied in the core data archive. All 13 native SBML snapshots and their full validation/reload report are supplied in the supplementary simulation-code archive. The latter reports zero semantic errors and exact checked native reload parity, with incomplete unit annotations and 2,003 retained warnings. Reproduction commands and pinned dependencies are in that code archive. No plotting scripts are included here.
