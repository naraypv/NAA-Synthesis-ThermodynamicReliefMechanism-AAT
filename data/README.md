# Dataset guide

**Author:** Narayanan Puthillathu

**Correspondence:** [puthillathu.1@osu.edu](mailto:puthillathu.1@osu.edu)

| Folder | Contents |
| --- | --- |
| `raw_csv/` | Simulation numbers and trajectories grouped by analysis. |
| `native_data/` | Direct inputs to the reporting scripts and selected simulation outputs. |
| `NAA_Native_Simulation_Data/archives/` | Expanded core, extension and physiology datasets with the original group names. |
| `low-aspnat-full-native-evidence/` | Sensitivity results for the three ASPNAT capacity settings. The verifier reads the numbered parts in order. |
| `structural-sensitivity-evidence/` | Reversible enzyme and bilateral transport comparisons. |
| `aspnat-inhibition-sensitivity/` | Inhibition model, twelve cases and verification code. |
| `package_provenance/` | Historical file inventories and source records. |

The [main instructions](../README.md) give commands for verifying the sensitivity results. Use `NAA_Native_Simulation_Data/extract_data.py` to assemble a local analysis tree. The script joins split JSON Lines tables. Source archive manifests describe the original exports. Use [FILES.csv](../FILES.csv) for this distribution. Timing and computer-specific fields have been omitted from the public data.
