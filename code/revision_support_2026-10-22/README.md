# Supplementary simulation code

Kinetic simulations of mitochondrial aspartate and N-acetylaspartate metabolism.

## Files

- `mitochondrial_aspartate_node.py`: model equations, numerical integration and 18 simulation analyses.
- `correlated_lhs_robustness.py`: independent and correlated parameter ensembles.
- `perturbation_simulations.py`: enzyme, transport and clearance perturbations.
- `run_paper1.py`: command-line entry point and numerical output export.
- `requirements.txt`: Python dependencies.

## Run

Use Python 3.12 and keep the files together.

```bash
python -m pip install -r requirements.txt
python run_paper1.py --suite all
```

Individual suites are `baseline`, `main`, `covariance` and `perturbations`.
Use `--help` for command-line options. Parameters and random seeds are defined in the simulation modules.
