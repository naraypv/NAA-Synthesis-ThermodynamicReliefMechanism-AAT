# N-Acetylaspartate Synthesis as a Thermodynamic Relief Mechanism for Mitochondrial Aspartate Aminotransferase

**Author:** Narayanan Puthillathu

**Correspondence:** [puthillathu.1@osu.edu](mailto:puthillathu.1@osu.edu)

## Abstract

N-acetylaspartate (NAA) is abundant in mammalian neurons. We asked whether NAA synthesis increases the net forward flux of mitochondrial aspartate aminotransferase (AAT, encoded by GOT2) when oxaloacetate (OAA) is scarce. In a kinetic model of the mitochondrial matrix, aspartate N-acetyltransferase (ASPNAT) consumed aspartate to form NAA. At 160 nM OAA, activating ASPNAT lowered steady-state aspartate from 141 to 105 µM and increased net forward AAT flux by 30.9%. The relative increase was greatest when both OAA supply and aspartate export through aspartate–glutamate carrier 1 (AGC1) were low. AAT flux increased gradually with ASPNAT capacity. Acetyl-CoA availability limited NAA synthesis. We held its concentration constant in each simulation and used fluxes as indicators of energy metabolism. The net change in ATP production remains undetermined. In a two-compartment model, matrix ASPNAT increased AAT flux by 53.3%, whereas external ASPNAT decreased it by 36.0% relative to the same baseline. With finite OAA supply, activating matrix ASPNAT increased AAT flux in 156 of 160 comparisons. Flux remained constant in four controls where a fixed OAA input set the steady-state rate. The results suggest that NAA synthesis can increase forward AAT flux by removing matrix aspartate when product accumulation limits the reaction. The magnitude of this effect in neurons requires experimental measurement. 

## How to use this repository

This repository contains models, simulation results and plotting code for the study of mitochondrial aspartate metabolism. The simulations compare aspartate aminotransferase (AAT) flux with aspartate N-acetyltransferase (ASPNAT) active or inactive.

```sh
git clone https://github.com/naraypv/NAA-Synthesis-ThermodynamicReliefMechanism-AAT.git
cd NAA-Synthesis-ThermodynamicReliefMechanism-AAT
python3 -B verify_inventory.py
python3 -B data/aspnat-inhibition-sensitivity/verify.py
```

The first check reads every listed file and compares its size and checksum with [the inventory](FILES.csv). The second checks 12 inhibition cases using the Python standard library. Both run without installing the simulation software.

To inspect results without running the models, start with [raw tables](data/raw_csv/) and [figure data](figures/figure_sources/). For a new simulation, create a separate Python environment using the version in the simulation instructions below. Use a different environment for plotting.

## Repository guide

| Directory | What it contains | Where to start |
| --- | --- | --- |
| [code](code/) | Simulation launcher, model checks, export scripts and dependencies | [Simulation instructions](code/README.md) |
| [models](models/) | Antimony models and corresponding SBML model files | [Model guide](models/README.md) |
| [data](data/) | Raw trajectories, numerical results and sensitivity checks | [Dataset guide](data/README.md) |
| [figures](figures/) | Figure source tables, rendered figures, captions and plotting scripts | [Figure guide](figures/README.md) |
| [lean](lean/) | Formal checks of balance equations, kinetics and exchange | [Proof guide](lean/README.md) |

Each archive has been expanded. Large JSON Lines tables are stored in numbered parts under a folder named after the table. Each line contains one complete JSON record. Read the parts in filename order. No archive extraction or Git LFS setup is required.

The inventory lists paths relative to the root, file sizes, content checksums and the role of each file. It excludes itself. Checksums identify files. Historical manifests describe earlier source packages and can differ from this edition. The reproducibility code and documentation are attributed to Narayanan Puthillathu. Scientific references retain their published authorship.

## Simulation requirements

Python 3.11, Tellurium 2.2.11.1, Antimony 3.1.0, libRoadRunner 2.8.0.

Canonical core: `models/original/NAA_ReliefValve_runnable.ant`

## Run the simulations

Use Python 3.11.14 and the pinned requirements and constraints in `code/`. First create and activate a virtual environment.
Run these commands from the repository root.

```sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r code/requirements.txt -c code/constraints.txt
python code/run_simulations.py --stage verify
python code/run_simulations.py --stage qualify --out qualification_run
python code/run_simulations.py --stage all --out complete_run --workers 2
```

The verify stage checks the package and direct dependencies. The qualify stage checks the models and SBML exports. The all stage runs the full simulation suites and requires substantially more time and storage.

The output directories must be new. Each native run writes a
`reproduction_receipt.json` and a log for each stage. See `code/README.md`
for individual suites, model scope, and SBML unit-annotation limitations.

The direct sensitivity reruns below import RoadRunner in the current Python
process. On Linux, set the same interpreter library search path that the
launcher supplies for its subprocesses. This is needed when the Python
installation keeps its shared library outside the system search path.

```sh
export LD_LIBRARY_PATH="$(python -c 'import sys; sys.path.insert(0, "code"); from run_simulations import native_environment; print(native_environment()["LD_LIBRARY_PATH"])')"
```

## Check the fixed ASPNAT capacity sensitivity

This separate sensitivity run evaluates all 5,000 frozen parameter vectors in
three kinetic and transport formulations. It compares the original sampled
ASPNAT capacities with fixed values of 23/60 and 27/60 nmol min⁻¹ mg⁻¹
reference protein. All nine groups contain 5,000 matched OFF/ON pairs. The
fixed values assume that numerical capacities transfer from assay protein to
reference protein.

Use the expanded results to recompute the reportable relative AAT changes and group statistics.

```sh
cp -R data/low-aspnat-full-native-evidence low_aspnat_check
python low_aspnat_check/verify.py code/antimony_execution low_aspnat_check
```

To rerun the native calculation, use the pinned simulation environment above
and a new results directory.

```sh
mkdir low_aspnat_rerun
python low_aspnat_check/run.py code/antimony_execution low_aspnat_rerun
python low_aspnat_check/verify.py code/antimony_execution low_aspnat_rerun
```

## Check the structural sensitivities

The ping-pong comparison repeats the finite-OAA and two-compartment designs
with microscopic AAT kinetics. The AGC1 comparison repeats the two-compartment
design with first-order or bilateral exchange at three cytosolic
α-ketoglutarate sink conductances. Bilateral capacity is matched to the
first-order OFF export with zero cytosolic sink.

```sh
cp -R data/structural-sensitivity-evidence structural_check
python structural_check/verify.py
```

To regenerate the native records, use the pinned simulation environment and
fresh output directories.

```sh
mkdir structural_check/pingpong_rerun structural_check/bilateral_sink_rerun
python structural_check/pingpong/run.py code/antimony_execution structural_check/pingpong_rerun
python structural_check/bilateral_sink/run.py code/antimony_execution structural_check/bilateral_sink_rerun
```

## Check the substrate-dependent ASPNAT inhibition sensitivity

This forward-rate counterfactual compares two inhibition forms at three ASPNAT
capacities and two NAA clearances. It retains the fixed CoASH factor and uses
the 0.56 mM NAA inhibition constant reported by Wiame et al. (2010,
doi:10.1042/BJ20091024). The archived model and run script specify the
substrate-dependent denominator.

```sh
cp -R data/aspnat-inhibition-sensitivity inhibition_check
python inhibition_check/verify.py
mkdir inhibition_rerun
python inhibition_check/run.py code/antimony_execution inhibition_rerun
cp inhibition_check/verify.py inhibition_rerun/
python inhibition_rerun/verify.py
```

Use the pinned simulation environment for the native rerun.

## Regenerate the figures

Run the plotting commands from the repository root in a Python 3.12 plotting
environment. Use a new output directory. These commands regenerate the
archived figure variants and supplementary plots. The scripts
read the distributed source data. They do not rerun the simulations.

```sh
python -m pip install -r figures/requirements.txt
python data/NAA_Native_Simulation_Data/extract_data.py --destination full_data_bundle/native_data
mkdir reproduction

typography=figures/manuscript_typography
reporting=figures/reporting
root_data=$reporting/root/data
native_data=full_data_bundle/native_data

python "$typography/Frontiers-Figure01-typography-candidate/plot_figure1_schematic.py" --out reproduction/figure_01
python "$typography/Frontiers-Figure02-typography-candidate/plot_reference_trajectories.py" --source figures/figure_sources/root/S1_source.csv --out reproduction/figure_02
python "$typography/Frontiers-Figure03-typography-candidate/plot_root_figures.py" --data-root "$root_data" --output reproduction/figure_03
python "$typography/Frontiers-Figures04-05-10-typography-candidate/plot_root_figures.py" --data-root "$root_data" --output reproduction/figures_04_05_10
python "$typography/Frontiers-Figures06-09-typography-candidate/build_figures.py" --data-root data/native_data --output reproduction/figures_06_08_09 --bundle reproduction/figures_06_08_09.zip --methods "$reporting/extensions/extension_methods.md"
python "$typography/Frontiers-Figures06-09-typography-candidate/plot_uncertainty_native.py" --root "$native_data" --out reproduction/figure_07
python "$reporting/r7/plot_r7.py" --out reproduction/figure_11
python "$typography/Supplementary-Figure-S1-reversal/plot_s1.py" --source figures/figure_sources/root/S1_source.csv --out reproduction/supplementary_figure_s1
python "$reporting/root/plot_root_figures.py" --data-root "$root_data" --output reproduction/supplementary_root
python "$reporting/uncertainty/plot_uncertainty_native.py" --root "$native_data" --out reproduction/supplementary_uncertainty
python "$reporting/extensions/build_figures.py" --data-root "$native_data" --output reproduction/supplementary_extensions --bundle reproduction/supplementary_extensions.zip
python "$reporting/plot_grid_and_capacity.py" --sources figures/figure_sources/root --out reproduction/S7_grid_and_capacity.png
```

The complete data extraction needs at least 1.6 GB. The extraction helper
verifies the three native archive checksums. The smaller `data/native_data/`
tree contains the selected input files used by the three revised extension
figures.

## Figure numbering

The manuscript contains ten figures. Figure 1 is a schematic. Figure 2 uses
Figure2_reference_trajectories_source.csv. The supplement contains six figures. The source files retain their original labels.

| Source figure | Manuscript location |
| --- | --- |
| S1 | Supplement S1 |
| S2 | Main Figure 5 |
| S3 | Supplement S2 |
| S4 | Main Figure 3 |
| S5 | Supplement S3 |
| S6 | Supplement S4 |
| S7 | Supplement S5 |
| S8 | Supplement S6 |

R1 through R7 identify additional analyses in the reviewer response.

Within figures/figure_sources/, root/ contains S1–S4 and R1–R3,
uncertainty/ contains S5, S6 and R4, extensions/ contains S7, S8, R5
and R6, and physiology/ contains R7. The archive retains alternate layouts.
Use the caption and axis labels to identify the analysis in each plot.



## Lean checks of model identities

Run `lake build` from `lean/` with Elan and Lean 4.28.0. The algebraic proof
modules have no external package dependencies. They check the following
statements from Methods 2.4, Results 3.1 and 3.4–3.5, and Supplementary
Sections S5–S6.

- The sign of relief for positive matched OFF flux, monotonicity in ON
  flux at fixed OFF flux, and the −100% lower bound for nonnegative ON flux.
- Paired AAT and aspartate allocation, fixed-input redistribution, and
  the finite-OAA balance contributions from MDH and citrate synthase.
- Incremental C4 withdrawal, finite-OAA and compartment carbon ledgers,
  and cancellation of intercompartment NAA transfer.
- The zero numerator of the effective AAT expression at its assumed
  equilibrium quotient, with nonzero affinities and equilibrium constant.

The core kinetic checks also verify positive denominators, nonnegative
ASPNAT flux, forward and reverse AAT direction on each side of the
configured equilibrium, and inward-pointing derivatives on the three
zero-concentration faces. All 18 reference parameters and the three
translated expressions were checked against the runnable Antimony model.

The ping-pong module checks the four-state spanning-tree rate identity,
its nonnegative denominator and explicit zero-denominator branch, the
two half-reaction ratios, and the squared Haldane relation. The
translated tree weights, rate guard, association terms and Haldane
assignments were compared against both native ping-pong variants.

The bilateral exchange module checks saturation denominators, forward
and reverse direction, the zero-flux equilibrium, the calcium-zero
case, and the matrix-aspartate boundary. It verifies net transfer of
one positive charge inward per forward reaction and conservation of
total reaction charge. The electrochemical ratio check treats the
positive voltage factor and proton activities as inputs. The native
voltage and pH expression was matched to both bilateral models. This
check covers the transporter reaction and its fixed boundaries.

For the fixed-boundary core, Lean also checks the one-sided capacity
bounds on AAT and ASPNAT and the inward or tangent directions at the
upper faces defined by `Vf/k_export`, `Vf/k_aKG`, and
`Vmax_ASPNAT/k_NAA`. All three removal coefficients must be positive.
The reference initial concentrations lie below these bounds. For a
different initial state, each upper face can be raised to include that
initial concentration. These are conservative algebraic bounds on the
vector field, with trajectory invariance requiring a separate analytic
argument.

For the same core with three strictly positive removal coefficients,
the rate-order lemmas imply at most one nonnegative steady-state triple
over exact rationals. The result covers the ASPNAT-off branch as well
as positive capacity. It assumes the stationary balances and does not
supply a stationary-state existence or convergence theorem.

The relief and core kinetic lemmas use exact rational arithmetic. The balance and
equilibrium identities are stated for abstract rings or fields. Their
hypotheses are the manuscript balance equations. ODE existence,
uniqueness, invariant concentrations, convergence, full microscopic
thermodynamic consistency, and physiological validation remain separate
checks.

### Real-valued core ODE

The `lean/analysis/` project pins Mathlib at the revision recorded in
its Lake manifest. From that directory, run:

```sh
lake exe cache get Mathlib.Analysis.ODE.PicardLindelof Mathlib.Analysis.ODE.Gronwall Mathlib.Analysis.SpecialFunctions.ExpDeriv Mathlib.Tactic.FunProp Mathlib.Tactic.Positivity
lake build
```

This module verifies that the real-valued core vector field is
continuously differentiable near any nonnegative initial state under
positive affinity and equilibrium parameters and the fixed
nonnegative boundary concentrations. It applies Picard–Lindelöf to
obtain a local solution and uses the local ODE uniqueness theorem to
show that any two solutions with the same initial state coincide near
the initial time. The proof uses the native unit reference volume.
Local solutions preserve nonnegative concentrations for sufficiently
short forward times when the forward AAT capacity, boundary glutamate
and boundary oxaloacetate are positive and ASPNAT capacity is
nonnegative. Continuous induction extends this result throughout each
closed forward interval on whose neighborhood the solution satisfies
the ODE. The module also verifies upper bounds on forward AAT and
ASPNAT rates and a nonpositive derivative at or above each
capacity-based upper face when the associated removal is positive.
An integrating-factor comparison also keeps each existing solution
inside a box throughout the forward interval. Each upper bound must
cover the initial concentration and the relevant capacity divided by
the removal coefficient. Compactness bounds the vector field on this
box. The solution is Lipschitz on a half-open forward interval, and a
trajectory in the box has a finite left limit in the box at the right
endpoint. The left derivative there agrees with the vector field,
so a local solution through the endpoint extends the bounded
trajectory past that finite time. Two such solutions with the same
initial state agree throughout their shared forward interval while
the state stays in the smooth concentration domain. These results
give a bounded solution for all forward times in the fixed-boundary
core under the stated positive-removal and initial-box assumptions.
A separate theorem verifies uniqueness among forward solutions in
the same box, including a one-sided derivative at the initial time.
The native reference parameters and initial state instantiate the
existence theorem. For the fixed-boundary core, a unique nonnegative real steady state
exists under the stated domain and capacity assumptions with all three
removal coefficients positive. Existence follows from a scalar
intermediate-value argument. Any finite limit of a nonnegative forward solution satisfies the steady-state balances and therefore equals the unique steady state under the same parameter conditions. Lean also verifies the three signed Jacobian column sums at positive concentrations. Each equals the negative of its corresponding removal coefficient. This implies strict column diagonal dominance with negative diagonal entries when all three removal coefficients are positive. Whether every trajectory converges remains open. The core has no nonnegative steady state at zero NAA removal with active ASPNAT and positive substrate supply and alpha-ketoglutarate removal. At zero aspartate export the ASPNAT-off comparator has no nonnegative steady state under positive AAT forward capacity, glutamate, oxaloacetate, and alpha-ketoglutarate removal. The extension ODEs have separate dynamics.

`FrontiersAcetylBound.lean` checks the step-input labeling bound for the two-pool tracer equations in amount coordinates. For amount-weighted detection, the unlabeled fraction is bounded above by the exponential with the total residence time. A one-pool time constant above that residence time strictly worsens the weighted objective when at least one positive sampling time has positive weight. At central acetyl calibration, 8/0.70 hours lies below the 12-hour descriptive band edge. The proof checks the mathematical observation model. The native comparison uses the archived simulation and fit records.

## Acetyl precursor sensitivity

The central rate and pool settings from Figure R7 were held fixed while the first-order precursor lag varied. Fits used either the same precursor input as the simulated curve or a step input. Reproduce the calculation in the pinned simulation environment from the package directory.

```sh
python code/antimony_execution/physiology/check_acetyl_precursor_sensitivity.py
```

The saved output is in `data/acetyl_precursor_sensitivity.json`.
