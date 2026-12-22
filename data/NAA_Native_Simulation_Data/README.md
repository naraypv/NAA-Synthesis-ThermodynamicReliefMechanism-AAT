# Native simulation datasets

**Author:** Narayanan Puthillathu

**Correspondence:** [puthillathu.1@osu.edu](mailto:puthillathu.1@osu.edu)

The expanded `archives/` subdirectories contain the core parameter sweeps, model extensions and physiological observation models. Use the core comparisons for AAT flux and metabolite trajectories. The extensions vary transport and oxaloacetate supply. The physiology data describe tissue concentrations and isotope labeling.

From the repository root run `python3 data/NAA_Native_Simulation_Data/extract_data.py --destination full_data_bundle/native_data` to create one analysis tree. The destination must be new. The script combines ordered record parts. Historical manifests document the source archives. Use the root inventory to check the published files.
