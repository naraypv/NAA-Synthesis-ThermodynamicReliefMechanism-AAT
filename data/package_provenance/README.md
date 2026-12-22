# Complete native Antimony simulation data

This deliverable combines the complete accepted core, extension and physiology datasets. The three independently verified dataset archives are stored byte for byte inside an uncompressed outer ZIP. No scientific data, equations, source snapshots, values, record order or inner archive are changed during combination.

## Extracting and checking the data

1. Extract this outer ZIP to a new folder.
2. Run `python extract_data.py --destination native_data` from that folder. Python 3 with its standard ZIP/LZMA support is sufficient. No simulation software is required for extraction.
3. The helper verifies all three archive checksums and expands them into one shared scientific namespace. It refuses to replace existing different files. Allow at least 1.6 GB of free space for the extracted entries in addition to the archives. Native physiology CSV gzip files remain compressed and need additional space if separately expanded.

Alternatively, use a ZIP utility with LZMA support to extract each file in `archives/` into the same empty directory. The resulting top-level scientific directories are `antimony_results`, `antimony_execution`, `antimony_analysis` and `physiology_provenance`. Their paths do not conflict. `MANIFEST.json`, `MANIFEST.sha256` and `INNER_AUDIT.json` identify the exact archives and verification evidence.

## Included results

| Dataset | Complete scientific scope |
|---|---|
| Core | 4,090 deterministic requests with 4,039 accepted and 51 design-infeasible cases, 25,000 accepted uncertainty pairs, and eight accepted assay-capacity comparisons. All primitive designs, paired tables, case receipts, attempts, saved trajectories, source/runtime qualification and kinetic qualification are retained. |
| Extensions | 194 groups, 421 branches and 227 accepted comparisons, comprising 160 finite-OAA pairs, 64 conserved-compartment comparisons and three historical-reconstruction comparisons. Includes 40 OFF-demand matches, 21 trajectory checks, 16 selected algebraic checks and the two preserved historical-model retry histories. |
| Physiology | 1,215 accepted matrix pairs with 135 unique OFF systems, 121,500 observation mappings, 12,150 calibration rows, 125 label-grid curves, 39 distinct calibration timing curves and 38 physical reservoir branches. Includes accepted qualification, native source snapshots, complete matrix records and native/synthetic observation curves. |

These are model conditions and mappings. Reused vectors, OFF systems and observation mappings are explicitly documented and are not independent biological replicates. Numerical acceptance does not establish physiological validation. The low assay-capacity transfer cases remain separate from the original 5-to-100 capacity prior. Full case and failure records are retained for the accepted production sets. Interrupted earlier executions and superseded qualification attempts are identified in status records, with complete private originals preserved separately.

## Reading the records and their hashes

Core `.jsonl.gz` and `.json.gz` sources were decoded before ZIP_LZMA compression to avoid nested compression. They therefore extract as `.jsonl` and `.json` files. No records were omitted. In particular, `case_results.jsonl.gz` becomes `case_results.jsonl`, and `primitive_case_design.json.gz` becomes `primitive_case_design.json`. Native physiology `.csv.gz` files retain their original compressed bytes. The extension payloads retain their scientific filenames.

Original run manifests identify the original execution files. Some exported path metadata has a private absolute project prefix removed, leaving the scientific relative path. Consequently, an original manifest must not be applied blindly to a normalized public file or to a decoded core file. Use the exported-content manifest and its original/export identity bridge.

| Archive | Exported-content manifest | Original/export identity bridge | Execution chronology |
|---|---|---|---|
| Core | `MANIFEST.sha256` inside the core archive | `NORMALIZATION.json` links original stored, decompressed and released hashes | `RUN_STATUS.json` |
| Extensions | `EXTENSIONS_MANIFEST.sha256` | `EXTENSIONS_NORMALIZATION.json` | `EXTENSIONS_RUN_STATUS.json` and the retained interruption receipt |
| Physiology | `physiology_provenance/EXPORT_MANIFEST.json` | `physiology_provenance/NORMALIZATION.json` | `physiology_provenance/RUN_STATUS.json` |

The final combination audit checks whole-archive identity, every manifest-covered payload, all identity bridges, expected final production counts and decoded gzip integrity. Exported text is also checked for unintended private absolute paths and execution-job metadata. The outer bundle changes no inner bytes.

## Related deliverables

The separate supplementary simulation-code archive supplies the portable native launcher, complete active Antimony sources, native-generated SBML and environment records. Figure assets and reporting scripts are supplied separately in the reporting/figures deliverable. Source snapshots and methods included here establish scientific provenance. No biological simulations are executed by the extraction helper. No public repository accession or DOI deposit is claimed by this data package.
