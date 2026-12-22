# Supplementary Information

# Conditional effects of N-acetylaspartate synthesis on mitochondrial aspartate aminotransferase flux

This supplement describes the native Antimony/Tellurium revision. Every numerical result used in the revised manuscript is newly calculated from the submitted reaction specification or an explicitly named native extension. Withdrawn SciPy production outputs are excluded. Original inputs and the historical chronology remain preserved as provenance.

# S1. Reader guide and source identity

The source listing recovered from the submitted supplement is retained exactly as `NAA_ReliefValve_original.ant`. Its SHA-256 is `729e88e523d640fe6cab1476e97e72125a94576b57579eaa4f014774902082dd`. The executable formatting-only copy is `NAA_ReliefValve_runnable.ant`, with SHA-256 `53e13a502fafe4bff02d6763f40b5a2ad742438ba190f9866ef7112a8e99d973`. The comparison preserves all 294 mathematical tokens. The original parser failure and the line-joining operation are documented, so the runnable source is not silently substituted for the submitted text.

The native runtime is Python 3.11.14, Tellurium 2.2.11.1, Antimony 3.1.0, libRoadRunner 2.8.0 and NumPy 2.3.5. Antimony 3.1.0 is the installed version actually used, rather than the different historical requirements-file pin. The shared runner has SHA-256 `7dc185433d8b336faa7df8b0438eda2a7d959be2e1e53fdfb02d20e538eaa3e9`.

## Table S1. Model and analysis inventory

| Component | Native sources | Interpretation |
|---|---|---|
| Submitted core | Formatting-only runnable NAA_ReliefValve | Original equations, values and initial conditions |
| Effective AAT comparators | First-order and bilateral export | Authored native copies exposing matching and control parameters |
| Ping-pong AAT comparators | First-order and bilateral export | Complete two-half-reaction mechanism with its own capacity relation |
| Finite OAA | finite_oaa_v1 | Dynamic OAA, maintained redox boundaries, finite kinetic supply and CS competition |
| Conserved compartments | conserved_compartments_v1 | Explicit volumes, NAA transfer, external GOT1 and alpha-ketoglutarate return |
| Historical extensions | historical_oaa_reconstruction_v1 and historical_compartments_reconstruction_v1 | Native reconstructions of documented historical equations, with their rate floors retained |
| Physical reservoir | naa_reservoir_v1 and naa_reservoir_tracking_v1 | Serial NAA transfer/clearance and cumulative amount accounting |
| Passive isotope | naa_tracer_v1 | Normalized precursor, labeled matrix and external NAA states |
| Observation fit | naa_observation_fit_v1 | Native one-pool precursor-aware observation model |

There are 13 active native sources. The original literal listing and an unsuccessful formatting attempt are historical evidence, not additional production models. The finite-OAA model, GOT1 compartment model and tissue observation reservoir are separate experiments; they are not combined into one physiologically calibrated system.

## Table S2. Completed production designs and retained exclusions

| Suite | Requested comparisons or conditions | Accepted | Other outcomes |
|---|---:|---:|---|
| Deterministic core | 4,090 pairs | 4,039 | 24 opposite-direction AGC matches and 27 infeasible synthesis requests |
| Assay-capacity transfer | 8 pairs | 8 | None |
| Uncertainty | 25,000 pairs | 25,000 | None |
| Extensions | 194 groups, 421 branches, 227 comparisons | 227 comparisons | Two historical groups passed after the uniform tighter retry |
| Physiological matrix | 1,215 pairs, 135 unique OFF systems | 1,215 | None |
| Native labeling grid | 125 timing settings | 125 | None |
| Physical reservoir trajectories | 38 branches | 38 | Includes an explicit zero-clearance finite-horizon case |

The four core, uncertainty, assay and physiological matrix suites have no native solver exceptions or successful retries in accepted production. Design infeasibility is distinct from solver nonconvergence. Extension retries are trace-state numerical events in the explicitly preserved historical models. All specified comparison signs are retained. The observation grid contains 121,500 mappings and the calibration tables contain 12,150 rows. These rows do not represent that many independent biological observations or native matrix integrations.

## Table S3. Reference native endpoint and mass-balance partition

| Quantity | ASPNAT OFF | ASPNAT ON | ON minus OFF |
|---|---:|---:|---:|
| AAT, nmol min⁻¹ mg⁻¹ reference protein | 0.140952854 | 0.184531341 | 0.043578487 |
| Aspartate export, same units | 0.140952854 | 0.105370177 | −0.035582677 |
| ASPNAT, same units | 0 | 0.079161164 | 0.079161164 |
| Aspartate, mM | 0.140952854 | 0.105370177 | −0.035582677 |
| Alpha-ketoglutarate, mM | 0.070476427 | 0.092265670 | 0.021789243 |
| NAA, mM | Numerical trace near zero | 7.916116373 | Approximately 7.916116373 |
| Q/Keq | 0.940705826 | 0.920648678 | −0.020057149 |
| Conditional reaction Gibbs energy, kJ mol⁻¹ | −0.157624407 | −0.213201123 | −0.055576715 |

The OFF NAA endpoint contains an approximately −2.3 × 10⁻¹⁶ mM numerical trace, within the declared −10⁻¹² mM allowance. It is retained in raw output rather than silently clipped. The accepted reference comparison has a common 4,000-min endpoint after tighter continuation. Dense illustrative trajectories separately extend to 10,000 min. Approximately 55.05% of the added sink flux is supplied by extra AAT and 44.95% by reduced competing export. Relative AAT increase is 30.9171%.

# S2. Interpretation of source measurements and parameter status

An inherited numerical parameter is not thereby a directly measured neuronal parameter. The source model combines transferred kinetic scales, selected effective capacities and imposed boundary pools. Native reconstruction preserves those values for the reference while the added designs expose their consequences. No single preparation provides the entire parameter set.

## Table S4. Preparation-specific evidence and its permitted use

| Source | Quantity | Use and restriction |
|---|---|---|
| Madhavarao et al. (2003), Figure 7 and Table 1 | Apparent maxima 23 and 27 nmol h⁻¹ mg⁻¹ partially purified rat-brain assay protein | Separate 23/60 and 27/60 capacity-transfer sensitivities. Denominator equivalence and transfer to the multiplicative law are assumptions. |
| Madhavarao et al. (2003), Figure 8 and Table 1b | NAA IC50 0.85 mM and CoA IC50 0.42 mM, with empirical inhibition measurements | Empirical inhibition scales. The model does not identify inhibitor binding or reproduce the entire inhibition experiment. |
| Lu et al. (2004) | Microsomal and mitochondrial fraction activities reported per hour per mg | Localization/activity context. These activities are not a measured 29-per-minute neuronal Vmax. |
| Patel and Clark (1979), Figure 4 | Aspartate efflux 54 ± 3 without added pyruvate; NAA efflux 8.6 ± 0.6 at 5 mM pyruvate, nmol min⁻¹ mg⁻¹ mitochondrial protein | Assay-scale counterfactual. Distinct conditions and efflux estimands prevent interpretation as a matched net-GOT2 OFF/ON pair. |
| Moreno et al. (2001) | Human control synthesis 9.2 ± 3.9 nmol min⁻¹ g⁻¹ | Human rate-only mapping. No imported rat pool or rat labeling time. |
| Choi and Gruetter (2004) | Rat synthesis 0.7 ± 0.1 acetyl and 0.6 ± 0.1 aspartyl µmol g⁻¹ h⁻¹; pool about 8 µmol g⁻¹; fitted labeling constants 14 ± 2 and 13 ± 2 h | Same-study, model-dependent consistency screen with explicit precursor assumptions. Not independent validation. |
| Xu et al. (2008) | Rat synthesis 0.19 ± 0.02 µmol g⁻¹ h⁻¹, with a transferred 9.9 µmol g⁻¹ pool | Rate-plus-pool mapping with the NAA/NAAG signal limitation. A matched labeling-time constraint is unavailable. |

Whole-tissue concentrations do not directly justify a matrix aspartate pool of 100–140 µM or a matrix NAA pool near 7.9 mM. Reference protein per gram of tissue, matrix water volume and extra-matrix detection must be specified. The models therefore report those mappings as assumed or calibrated. Their missing independent measurements are an unresolved physiological limitation.

The capacity of 29 and effective removal of 0.01 min⁻¹ are not described as independently measured inputs selected without reference to model behavior. The original historical source of their exact numerical choice is not established by the present audit. The manuscript calls them effective reference settings and distinguishes all new OFF matching, synthesis conditioning and observation calibration.

# S3. Numerical safeguards and standards checks

The complete native convergence protocol is given in Section S4 below. An endpoint is accepted only after a common-horizon dynamic calculation and a fresh tighter continuation. Native amount derivatives are compared with stoichiometry times native reaction rates, and volume conversion is tested in the installed runtime. The nonnegative criterion is checked on the recorded states. It is not a proof about every unobserved internal integrator point. Native algebraic equilibrium checks are independent numerical comparisons, not proofs of global dynamical stability.

## Table S5. Additional numerical evidence

| Check | Evidence and scope |
|---|---|
| Source/runtime gate | Literal token identity, native source replay, reset, volume, amount derivatives and per-species absolute tolerances |
| Kinetic gate | 458 checks covering original/effective identity, equilibrium/reversal, microscopic constants, 270 stationary linear-system comparisons, saturation limits and transport matching |
| Extension equation gate | 133 checks of rates, balances, volume semantics, transfer conservation, MDH reversal and calibration algebra |
| Extension endpoint checks | 40 OFF-demand matches, 21 representative common-horizon trajectory comparisons and 16 native NLEQ2 checks |
| Reservoir independent checks | Three native RK4 comparisons, maximum concentration discrepancy approximately 1.86 × 10⁻⁸ mM, with a step-refinement discrepancy approximately 1.00 × 10⁻¹¹ mM |
| Passive-label independent checks | Five native RK4 comparisons, maximum normalized-fraction discrepancy approximately 6.51 × 10⁻¹⁰, with a step-refinement discrepancy approximately 1.80 × 10⁻¹² |
| Native SBML export/reload | All 13 active sources passed semantic checks without errors and gave zero saved concentration difference over the checked 20-min native trajectories |

SBML unit-annotation warnings remain because the source and authored models do not fully encode unit definitions for every quantity. The native export test verifies semantic validity and serialization consistency, not complete machine-checked dimensional annotation or an independent biological implementation. The documented mM, min, µL and reference-protein conventions govern interpretation.

Earlier source-formatting failures and unsuitable API/integrator qualification configurations were rejected before accepted production. A core uncertainty execution was stopped before exhausting its service output budget and rerun fully with the same frozen inputs and durable redirected logs. An extension execution was interrupted by the service output quota and was also rerun fully. Interrupted endpoints were not reused. The accepted outputs are separately named and hashed. These infrastructure events are not counted as biological design failures or suppressed as if all attempted executions had passed.

The historical OAA reconstruction retains a 10⁻¹⁵ mM rate-evaluation floor. This produces a tiny persistent loss at zero NAA and can create a small negative trace on very long integration. The first historical OAA attempt reached approximately −1.019 × 10⁻¹⁰ mM and failed the nonnegative criterion. A uniform tighter retry passed at the common 4,000-min comparison. The historical compartment reconstruction first reached approximately −1.591 × 10⁻¹² mM and passed its tighter retry at 12,500 min. These floor-related qualifications apply to the labeled historical reconstructions. The canonical and corrected sources are not silently projected onto nonnegative states.

# S4. Native core simulation methods

## Source and execution

The authoritative mathematical source is the Antimony model in the submitted supplementary document. The exact recovered UTF-8 listing is preserved as `models/original/NAA_ReliefValve_original.ant`. Its SHA256 is `729e88e523d640fe6cab1476e97e72125a94576b57579eaa4f014774902082dd`.

The submitted listing contains line breaks that the established Antimony parser does not accept. Its reverse-capacity assignment ends one line with a division symbol. Two reaction declarations also separate their rate expressions onto different logical lines. The executable source is a separately named formatting-only copy. Comments and blank lines were removed. Continued expressions and their reaction declarations were joined. All 294 comment-stripped mathematical, identifier and numerical tokens remain identical. `formatting_provenance.json` records both hashes and the failed loading attempts. The authoritative executable copy is `models/original/NAA_ReliefValve_runnable.ant`, with SHA256 `53e13a502fafe4bff02d6763f40b5a2ad742438ba190f9866ef7112a8e99d973`.

Every production model is loaded by `tellurium.loada` from an actual `.ant` source. All biological reaction rates, state derivatives and time integrations are evaluated by the native RoadRunner executable. Python selects parameters, performs scalar conditioning around native rate queries, records results and calculates descriptive summaries. It does not implement a biological ordinary differential equation. Antimony emits the SBML used internally. An independent Python SBML builder is not used.

The established runtime is Python 3.11.14, Tellurium 2.2.11.1, Antimony 3.1.0 and libRoadRunner 2.8.0. NumPy 2.3.5 supports array handling and sampling. SciPy is used for the outer bracketed scalar root finder and sampling statistics. It is not used for biological integration. Each output configuration records the actual installed versions and source hashes.

## Units and source state

The matrix concentration unit is mM and the time unit is minutes. The original normalized compartment has numerical size one. Under the explicitly assumed matrix volume of 1 microlitre per mg reference protein, a concentration rate of 1 mM/min corresponds numerically to an amount rate of 1 nmol/min/mg reference protein. This convention does not identify a tissue protein conversion.

Every core branch starts with the source concentrations of 0.050 mM Asp, 0.050 mM alpha-ketoglutarate and 0.010 mM NAA. The OFF branch changes only the declared ASPNAT capacity to zero. It therefore retains the original initial NAA pool and its removal tail. No zero-NAA steady-state initialization is substituted silently. The generic sink controls are separately declared variants and suppress ASPNAT in their ON branch while activating the specified alternative sink.

The source values remain reference assumptions or transferred model parameters. The capacity of 29 is an effective model setting. It is not presented as a direct neuronal ASPNAT maximal rate. The inhibition factors retain NAA and CoA values of 0.850 and 0.420 mM. These values are linked to Madhavarao et al. 2003, page 831, Figure 8 and Table 1(b). The assumed multiplicative inhibition law is not a mechanistic identification of inhibitor binding.

## Native numerical contract

The shared runner uses native CVODE in stiff BDF mode. Relative tolerance is 1e-10. Absolute concentration tolerance is 1e-13 mM. It is converted to an explicit amount-tolerance vector by multiplying each species tolerance by its actual compartment volume. The vector order is the order returned by the executable model. The returned native vector is checked after setting it. A volume-two native model verifies that `getRatesOfChange` returns amount derivatives in the established runtime. Concentration derivatives are those native amount derivatives divided by their corresponding constant compartment volumes.

The initial maximum number of native steps is 100,000 per simulation call. Common candidate horizons are 100, 300, 1,000, 3,000, 10,000, 30,000, 100,000, 300,000, 1,000,000, 3,000,000 and 10,000,000 minutes. Every branch in a group is advanced to the same candidate horizon. Passing the numerical gate requires finite states and rates, concentration no lower than minus 1e-12 mM, an absolute concentration derivative no greater than 1e-9 mM/min, a scaled derivative no greater than 1e-7 per minute, and agreement of native amount derivatives with native stoichiometry times reaction rates to 1e-9 in the amount-rate unit. The scaled residual divides each absolute concentration derivative by the larger of its concentration magnitude and the prespecified floor. Core floors are 1e-6 mM. Dynamic OAA uses 1e-8 mM in the separate extension module.

After every branch first passes these gates at a common horizon, each is initialized independently in a reset native executable at its endpoint and continued with tenfold tighter relative and absolute tolerances. The continuation duration is the larger of 1,000 minutes and one quarter of that horizon. The final comparison time is common to all branches. The concentration drift bound is 1e-7 mM plus 1e-6 times the larger endpoint magnitude. The reaction-rate drift bound is 1e-9 plus 1e-6 times the larger endpoint magnitude. All final residual checks must also pass. An unsuccessful continuation is retained, and the original trajectories advance uniformly to the next candidate horizon. Actual native endpoint times are checked against requested times.

An unsuccessful attempt may be retried once from the declared source initial state. The retry tightens both numerical tolerances tenfold and increases the native step limit tenfold. Every exception, candidate horizon, unsuccessful continuation and retry is retained. The first residual-gate receipt and the final plateau-acceptance horizon are distinct fields. Failure to find an acceptable numerical endpoint is not treated as a proof that no finite steady state exists.

The executable cache is local to each worker process. Resetting restores original source parameter values and initial species concentrations. When a scenario changes compartment volume, the runner restores source concentrations at that volume before applying declared concentration overrides. Native assignment-rule targets remain controlled by Antimony and cannot be overwritten. Qualification verifies these reset and volume semantics on the actual runtime.

## Independent numerical checks

The original paired reference and the selected core and assay comparisons receive a native `nleq2` steady-state check after CVODE settling. Presimulation and approximate fallback are disabled. The algebraic endpoint must satisfy the same residual and state-drift checks. This tests the stationary solution through an independent native solver. It does not replace the recorded dynamic convergence.

A separate short original transient is compared with native Runge-Kutta 4/5. Its verified setting uses fixed output stepping, epsilon 1e-14 and maximum step 1e-5 minutes over 0 to 0.1 minutes. Both the state discrepancy and the actual native endpoint time are checked. Earlier unsuitable variable-step and coarser settings remain in the failed qualification records. This short test qualifies only the stated transient comparison. It does not establish accuracy of every possible long Runge-Kutta trajectory. Dense original CVODE trajectories separately cover 0 to 10,000 minutes, with 1,201 logarithmically resolved time points including the source initial state.

## Primitive designs

The deterministic suite contains 4,090 requested paired conditions.

| Family | Requested pairs |
|---|---:|
| Original and kinetic reference comparisons | 6 |
| Nine microscopic AAT families across two transport laws | 18 |
| AGC boundary scenarios | 72 |
| AGC affinity corners | 16 |
| OAA and export grids across three formulations | 2,883 |
| OAA and acetyl-CoA grid | 441 |
| ASPNAT and generic sink controls | 27 |
| AAT capacity multipliers | 5 |
| Graded removal and ASPNAT capacity | 110 |
| Isolated-mitochondrial efflux-scale conditions | 72 |
| Tissue-rate and normalization conditions | 360 |
| Centered local perturbations | 80 |

OAA/export grids use 31 logarithmic OAA levels from 1e-5 to 0.01 mM and 31 logarithmic export coefficients from 0.05 to 5 per minute. OAA/acetyl-CoA grids use 21 logarithmic levels from 1e-5 to 0.01 mM and 0.001 to 0.1 mM. Graded NAA removal spans 1e-5 to 0.1 per minute at 17 logarithmic levels. Graded aspartate export spans 1e-4 to 5 per minute at 17 logarithmic levels. ASPNAT capacity uses 21 levels from zero to 100. Centered local sensitivities use both plus/minus 1 percent and plus/minus 0.5 percent. Thermodynamically dependent quantities are recalculated natively from their assignment rules.

The frozen original 5,000 parameter vectors are used in three formulations. They give 15,000 paired calculations. The retained original vector sequence has canonical sorted-JSON SHA256 `90a33b95f98362531136857b7e710446b33d894d6787cde41a3184aaaf20ada6`. Only parameter vectors are recovered. Historical outcomes and convergence arrays are excluded. The explicit name map converts the prior parameter identifiers to the identifiers of the submitted Antimony source without changing values or order. Both the stored input hash and its inverse-mapped original identity are checked before reuse.

| Parameter | Range | Sampling |
|---|---:|---|
| OAA | 0.00005 to 0.0005 mM | Logarithmic |
| Acetyl-CoA | 0.005 to 0.05 mM | Logarithmic |
| Aspartate export coefficient | 0.3 to 3 per minute | Linear |
| Alpha-ketoglutarate removal coefficient | 1 to 4 per minute | Linear |
| Effective ASPNAT capacity | 5 to 100 | Logarithmic |
| NAA inhibition parameter | 0.5 to 1.5 mM | Linear |
| CoA inhibition parameter | 0.2 to 0.8 mM | Linear |
| Forward AAT equilibrium constant | 5 to 8 | Linear |
| AAT OAA affinity parameter | 0.03 to 0.1 mM | Linear |
| Effective NAA removal coefficient | 0.005 to 0.02 per minute | Logarithmic |

The additional uncertainty design uses 1,000 draws in each of five prescribed scenarios and two formulations, giving 10,000 additional pairs. Each starts from the same independently stratified Latin-hypercube variates with seed 123. Scenario A imposes an inverse OAA/acetyl-CoA dependence. Scenario B adds a positive OAA/export dependence. The raw transformed variants clip the imposed scores to 0.001 to 0.999. Their rank-permuted counterparts preserve each sampled marginal exactly. The primitive input manifest records the formula choice, marginal-preservation check, realized rank correlations and variate identity. These imposed dependencies are sensitivity scenarios rather than measured biological correlations.

The complete uncertainty suite therefore contains 25,000 pairs. Reusing the same vectors across formulations is an intentional paired design. These calculations are not 25,000 independent biological samples.

## Native conditioning and interpretation

Every matched comparison derives its OFF point anew from native original reaction rates. The original steady OFF aspartate and alpha-ketoglutarate balances give a one-dimensional relation. A bracketed scalar solve queries the native AAT and export rates along that relation. AAT and AGC capacity scales are then matched using native rates at that point. Nonpositive or opposite-direction capacities are classified as design-infeasible. They are retained without a manufactured negative capacity.

Rate-conditioned cases vary OAA and first-order removal coefficients to achieve the requested OFF throughput at the freshly calculated original OFF concentrations. ASPNAT capacity is then determined from a native ASPNAT rate query at the requested synthesis flux. The ON-minus-OFF response is not a calibration target. Both full branches are subsequently integrated and checked against their conditioning targets. Values outside inherited sensitivity ranges remain explicitly flagged. Those ranges are not physiological acceptance intervals.

The generic linear and saturable sinks are matched to the newly integrated native original ON ASPNAT flux at its native aspartate concentration. They consume aspartate without producing NAA. Their purpose is to separate a product-removal effect from the particular ASPNAT saturation and inhibition law.

Absolute AAT ON/OFF fluxes and their difference are the primary results. A relative comparison is reportable only after numerical acceptance and with a positive OFF flux at least one percent of the newly calculated original native OFF flux. No small constant is added to the denominator. The raw ratio, reporting threshold and reason for any undefined or unreportable ratio remain in the tables. Ten, twenty and thirty percent exceedance fractions describe the chosen parameter scenarios. They are not biological confidence statements.

Zero NAA removal and zero aspartate export are also evaluated as explicit finite-time diagnostics over 10,000 minutes. No steady-state result is assigned merely because a plotted curve appears flat.

## Transferred assay-capacity sensitivity

The separate eight-case assay suite uses 23/60 and 27/60 nmol/min/mg assay protein across four combinations of AAT and transport law. The source is Madhavarao et al. 2003, Figure 7 and Table 1 on page 831, DOI [10.1046/j.1471-4159.2003.01905.x](https://doi.org/10.1046/j.1471-4159.2003.01905.x). The preparation was partially purified rat-brain assay protein. The two apparent maxima came from separate single-substrate saturation experiments with the other substrate held at 2 mM.

Dividing an hourly rate by 60 is a unit conversion. Assigning that value to the model's reference-protein denominator is an additional, explicitly stated assumption. Treating either single-substrate apparent maximum as the capacity in the multiplicative two-substrate model is also an assumption. These cases are sensitivity calculations. They do not establish a neuronal capacity or replace the original reference setting of 29. They remain separate from the original uncertainty prior of 5 to 100.

## Output records

Each run contains the frozen primitive design, source and software identities, newly derived conditioning reference, append-only attempt ledger, complete compressed case receipts, compact paired-flux CSV, group summary and file manifest. Design infeasibility, numerical ineligibility, native solver exceptions and successful retries are separate counts. Output manifests identify only new native results. Interrupted service jobs and unsuccessful qualification attempts remain preserved as historical execution records and are excluded from the final accepted result set.


# S5. Complete AAT and transport derivation

## Model identity and scope

The original effective model is preserved separately from the authored comparator files in `models/kinetics`. Every law below is declared directly in Antimony. Native assignment rules calculate dependent capacities, microscopic constants, enzyme-cycle weights and thermodynamic observables. Native reactions calculate biological fluxes. The models retain the source ASPNAT law, reference parameter values and original initial concentrations. The four kinetic/transport combinations are sensitivity comparisons within a three-pool node. They are not fitted neuronal kinetic systems.

The matrix has numerical volume one throughout this module. Concentrations are mM and time is minutes. Under the stated 1 microlitre per mg reference convention, native amount rates have the same numerical values as concentration rates. None of the calculations establishes a protein-to-tissue normalization.

## Original effective AAT law

The forward reaction is

\[
A+B\rightleftharpoons P+Q,
\qquad A=\mathrm{Glu},\ B=\mathrm{OAA},\ P=\alpha\mathrm{KG},\ Q=\mathrm{Asp}.
\]

The source equation is

\[
v_{\mathrm{eff}}=s\frac{V_f AB/(K_AK_B)-V_rPQ/(K_PK_Q)}{(1+A/K_A+Q/K_Q)(1+B/K_B+P/K_P)},
\qquad V_r=\frac{V_fK_PK_Q}{K_{eq}K_AK_B}.
\]

The original source has scale factor \(s=1\). The authored model exposes the factor as `aat_scale`. The first-power relation gives zero flux at \(PQ/(AB)=K_{eq}\) and the correct sign across that equilibrium. It establishes internal consistency of the effective equation. Its product denominator is not the stationary denominator of the complete two-half-reaction mechanism below.

The state-specific thermodynamic ratio is

\[
q=\frac{[Asp][\alpha KG]}{K_{eq}[Glu][OAA]}.
\]

The native assignment `Q_over_Keq` evaluates this ratio. Conditional reaction Gibbs energy is \(RT\ln q\) at 310.15 K, with concentrations treated as activities. The aspartate reversal boundary changes with the concurrent alpha-ketoglutarate concentration. It is not a common fixed threshold for distinct states.

## Complete reversible ping-pong comparator

The microscopic cycle is

\[
E+A\underset{a_{-1}}{\stackrel{a_1}{\rightleftharpoons}}X
\underset{a_{-2}}{\stackrel{a_2}{\rightleftharpoons}}F+P,
\]

\[
F+B\underset{b_{-1}}{\stackrel{b_1}{\rightleftharpoons}}Y
\underset{b_{-2}}{\stackrel{b_2}{\rightleftharpoons}}E+Q.
\]

Product release from the first half-reaction precedes binding of the second substrate. The model has two enzyme forms and two complexes. It has no ternary substrate complex. Let \(e>0\) be an arbitrary enzyme normalization. The apparent capacities and Michaelis constants are

\[
V_f=e\frac{a_2b_2}{a_2+b_2},\qquad
V_r=e\frac{a_{-1}b_{-1}}{a_{-1}+b_{-1}},
\]

\[
K_A=\frac{V_f}{e}\frac{a_{-1}+a_2}{a_1a_2},\qquad
K_B=\frac{V_f}{e}\frac{b_{-1}+b_2}{b_1b_2},
\]

\[
K_P=\frac{V_r}{e}\frac{a_{-1}+a_2}{a_{-2}a_{-1}},\qquad
K_Q=\frac{V_r}{e}\frac{b_{-1}+b_2}{b_{-2}b_{-1}}.
\]

Microscopic detailed balance around the cycle requires

\[
K_{eq}=\frac{a_1a_2b_1b_2}{a_{-1}a_{-2}b_{-1}b_{-2}}
=\left(\frac{V_f}{V_r}\right)^2\frac{K_PK_Q}{K_AK_B}.
\]

Therefore

\[
V_r=V_f\sqrt{\frac{K_PK_Q}{K_{eq}K_AK_B}}.
\]

The squared relation depends on the complete microscopic mechanism and these true apparent constants. Replacing only the reverse capacity in the original effective law would not preserve its equilibrium. The comparator therefore replaces the full AAT rate law.

Choose free fractions \(f,r\in(0,1)\). With \(u_f=V_f/e\) and \(u_r=V_r/e\), the native realization is

\[
a_2=u_f/f,\quad b_2=u_f/(1-f),\quad
a_{-1}=u_r/r,\quad b_{-1}=u_r/(1-r),
\]

\[
a_1=\frac{u_f(a_{-1}+a_2)}{a_2K_A},\quad
b_1=\frac{u_f(b_{-1}+b_2)}{b_2K_B},
\]

\[
a_{-2}=\frac{u_r(a_{-1}+a_2)}{a_{-1}K_P},\quad
b_{-2}=\frac{u_r(b_{-1}+b_2)}{b_{-1}K_Q}.
\]

Every elementary constant is positive. Substitution recovers all apparent constants and the equilibrium loop. The nine combinations of \(f,r\in\{0.1,0.5,0.9\}\) expose the microscopic nonidentifiability. They are not estimated cellular fractions or a probability distribution. Their identical limiting capacities do not require identical mixed-substrate rates.

For the four enzyme states numbered \(0,1,2,3\), define native edge rates

\[
u=(a_1A,a_2,b_1B,b_2),\qquad
w=(a_{-1},a_{-2}P,b_{-1},b_{-2}Q).
\]

The directed spanning-tree weight for state \(i\), with indices modulo four, is

\[
\tau_i=w_iw_{i+1}w_{i+2}+w_iw_{i+1}u_{i-1}
+w_iu_{i+2}u_{i-1}+u_{i+1}u_{i+2}u_{i-1}.
\]

The exact stationary cycle rate is

\[
v_{\mathrm{pp}}=se\frac{\prod_i u_i-\prod_i w_i}{\sum_i\tau_i}.
\]

The native Antimony source declares all four weights explicitly. For nonnegative concentrations their denominator is nonnegative. If all available substrate and product paths vanish, the source explicitly returns zero net rate. No negative biological state is silently clamped to zero. Numerical nonnegativity is checked separately.

With products absent, the limiting law is \(V_fAB/(K_AB+K_BA+AB)\). With substrates absent, it is \(-V_rPQ/(K_PQ+K_QP+PQ)\). These limits and reconstruction of all four apparent constants are verified independently. A separate stationary linear-system calculation uses the native microscopic edge constants to verify the native tree expression at 270 positive metabolite states across the nine families. This algebra is a mathematical verification calculation. It is not a production biological integration.

## Bilateral aspartate/glutamate exchange

The authored forward transport reaction is

\[
Asp_m^-+Glu_c^-+H_c^+\rightleftharpoons Asp_c^-+Glu_m^-+H_m^+.
\]

It is declared as a native reaction with boundary proton species. The voltage convention is \(\Delta\psi=\psi_m-\psi_c\). A forward cycle transfers one net positive charge inward. With fixed proton activities and voltage,

\[
\frac{\Delta G}{RT}=\ln\frac{[Asp]_c[Glu]_m}{[Asp]_m[Glu]_c}
-\ln(10)(pH_m-pH_c)+\frac{F\Delta\psi}{RT}.
\]

The effective equilibrium constant is

\[
K_{\mathrm{eff}}=\exp\left(-\frac{F\Delta\psi}{RT}\right)10^{pH_m-pH_c}.
\]

The native effective exchange law is

\[
J=c_{Ca}\frac{V_f[Asp]_m[Glu]_c/(K_{Am}K_{Gc})-V_r[Asp]_c[Glu]_m/(K_{Ac}K_{Gm})}
{(1+[Asp]_m/K_{Am}+[Glu]_m/K_{Gm})(1+[Glu]_c/K_{Gc}+[Asp]_c/K_{Ac})},
\]

\[
V_r=V_f\frac{K_{Ac}K_{Gm}}{K_{\mathrm{eff}}K_{Am}K_{Gc}}.
\]

It permits both directions and vanishes at the fixed electrochemical equilibrium. Its affinities are effective saturation parameters. They are not a uniquely identified microscopic carrier cycle. The calcium factor is a fixed activity multiplier rather than a fitted calcium response curve. Voltage, pH and external substrate pools remain imposed boundaries. Their maintenance cost is not calculated.

| Boundary or affinity | Reference value | Status |
|---|---:|---|
| Matrix Asp affinity | 2.4 mM | Transferred intact-heart internal homoexchange value |
| External Asp affinity | 0.216 mM | Transferred intact-heart external homoexchange value |
| Matrix Glu affinity | 3 mM | Historical reconstituted-carrier value with orientation limitations |
| External Glu affinity | 0.216 mM | Transferred external-substrate scale |
| External Asp | 1.5 mM | Assumed fixed boundary |
| External and matrix Glu | 10 mM | Assumed fixed boundaries |
| Matrix and external pH | 7.8 and 7.2 | Assumed fixed boundaries |
| Matrix minus external voltage | Minus 0.150 V | Assumed fixed boundary |
| Temperature | 310.15 K | Declared comparison temperature |

The matrix-Asp interval 1.9 to 2.9 mM and external-Asp interval 0.193 to 0.239 mM retain the preparation-specific reported scales. Matrix-Glu 1.5 to 6 mM and external-Glu 0.1 to 0.4 mM are declared stress ranges. None is a neuronal confidence interval. The source studies distinguish intact and reconstituted systems, membrane faces and substrate pairs. They cannot be treated as one jointly measured neuronal parameter set.

## Matching and controls

An AAT scale and an AGC forward capacity may be matched to the freshly evaluated native original OFF point. A positive target is divided by the native unit-capacity rate at that point. The parameters remain fixed for the corresponding ON simulation. Opposite-direction or zero unit-capacity rates make that requested match infeasible. The procedure does not fit a desired percentage response or a full response curve.

Generic linear and saturable aspartate sinks are native reactions with separate activation parameters. They do not form NAA. Their fluxes are matched to the newly integrated original ON ASPNAT point. All three routes preserve their different substrate dependence away from that point.

The core steady-state balance gives

\[
\Delta J_{AAT}=J_{ASPNAT}+J_{generic}+\Delta J_{export}.
\]

The partition into added AAT throughput and displaced export is therefore explicitly reported. It describes this reduced topology. It does not identify a unique physiological purpose of NAA synthesis or establish an ATP benefit.

## Qualification and sources

The qualification record contains 458 passed mathematical checks. These include native original/effective identity at 50 states, equilibrium and reversal, microscopic positivity, apparent-parameter reconstruction, native squared Haldane identity, 270 stationary linear-system comparisons, saturation limits, AGC equilibrium and reversal across twelve boundary combinations and all four native OFF matches. Exact model hashes are recorded.

The original mathematical model is the preserved submitted Antimony listing. For context and experimental parameter interpretation, the relevant primary references are listed below.

1. Marchesani F et al. Protein Science. 2023. Article e4609. [DOI10.1002/pro.4609](https://doi.org/10.1002/pro.4609). The apparent-constant squared Haldane form is illustrated for an aminotransferase. This is not a GOT2 microscopic-parameter source.
2. Kishore N, Tewari YB, Goldberg RN. Journal of Chemical Thermodynamics. 1998. [DOI10.1006/jcht.1998.0404](https://doi.org/10.1006/jcht.1998.0404). AAT equilibrium measurements must be linked to the stated reaction direction and conditions.
3. Palmieri L et al. EMBO Journal. 2001. [DOI10.1093/emboj/20.18.5060](https://doi.org/10.1093/emboj/20.18.5060). Carrier substrate exchange and calcium response support a bounded effective transport comparison.
4. Sluse FE et al. Biochimica et Biophysica Acta. 1991. [DOI10.1016/S0005-2728(05)80128-8](https://doi.org/10.1016/S0005-2728(05)80128-8). Internal and external affinity interpretation depends on preparation and membrane orientation.
5. Dierks T, Krämer R. Biochimica et Biophysica Acta. 1988. [DOI10.1016/0005-2736(88)90233-7](https://doi.org/10.1016/0005-2736(88)90233-7). Reconstituted-carrier orientation limits direct transfer of kinetic constants.


# S6. Finite OAA and conserved compartment specification

## Scope and source provenance

These models test finite OAA supply and compartment bookkeeping in the reduced aspartate node. They are separate extensions. They are not a single integrated mitochondrial model. They do not calculate respiratory ATP production, neuronal energy balance or a chronic disease phenotype.

The submitted Supplementary Material contains the original `NAA_ReliefValve` Antimony listing. Its preserved literal SHA256 is `729e88e523d640fe6cab1476e97e72125a94576b57579eaa4f014774902082dd`. A separately retained runnable copy joins incomplete mathematical statements and reaction rate expressions without changing the mathematical tokens. Its provenance and token comparison are supplied with the core model. The original literal listing is not replaced.

The four `.ant` files in this directory are explicit new model versions. Two add finite redox-dependent OAA supply or conserved compartment transfers. Two reconstruct fully specified historical simplified extension equations in native Antimony. The historical equation specification has SHA256 `8591122ae8568cd6cdbbcb085fc92d96bfe80aa12a3698d98fb87003f8e0f8e0`. A reconstruction is not described as a recovered historical executable. Model diffs and source hashes are provided in `provenance.json` and the adjacent `.diff` files.

Every biological kinetic expression, reaction stoichiometry, calibration expression and diagnostic balance is defined in Antimony. Tellurium loads each source with `tellurium.loada`. RoadRunner evaluates the rates and integrates the reaction system with native CVODE. The Python files select scenarios, call the shared native runner, inspect model values and save results. They do not define a biological ODE right hand side, reconstruct a model in SBML or integrate with SciPy. Only scenario designs were recovered from withdrawn analyses. No withdrawn calculated endpoint is an input or an accepted result.

## Units and original core

The common amount reference is 1 mg of the declared preparation protein. Numerical compartment sizes are microlitres per common reference. Species concentrations are mM. A concentration of 1 mM is 1 nmol per microlitre. Native reaction rates therefore represent nmol/min per reference and native species amounts represent nmol per reference. Dividing an amount derivative by compartment volume gives mM/min.

Write matrix Asp, alpha-ketoglutarate and NAA concentrations as A, K and N. The core forward reaction is glutamate plus OAA forming Asp plus alpha-ketoglutarate. Its effective reversible law is

\[
J_A=\frac{V_fGO/(K_GK_O)-V_rAK/(K_KK_A)}
{(1+G/K_G+A/K_A)(1+O/K_O+K/K_K)},
\qquad
V_r=\frac{V_fK_KK_A}{K_{eq}K_GK_O}.
\]

The denominator is positive over nonnegative concentrations. The Haldane constraint makes the numerator vanish when

\[
\frac{AK}{GO}=K_{eq}.
\]

The diagnostic displacement is `Q_over_Keq = AK/(K_eq GO)`. Forward and reverse terms of this effective expression are not treated as separately measured microscopic exchange fluxes.

The original ASPNAT law is

\[
J_N=V_N\frac{A}{K_{N,A}+A}\frac{C}{K_{N,C}+C}
\frac{1}{1+N/I_N}\frac{1}{1+H/I_H},
\]

where C is acetyl-CoA and H is CoASH. The reference matrix losses are `J_export = k_export A`, `J_aKG_removal = k_aKG K` and `J_NAA_export = k_NAA N` at matrix volume 1. The final term is an effective loss in the core model. Its interpretation changes explicitly when it becomes a transfer in the conserved compartment extension.

The inherited values are shown below. They define the historical model operating point. They are not a jointly measured parameter set for a single neuronal preparation.

| Quantity | Value | Numerical unit or interpretation |
|---|---:|---|
| Matrix volume | 1 | microlitre per common protein reference |
| AAT forward amount capacity | 1615 | nmol/min/mg |
| AAT affinities for Glu, OAA, Asp and alpha-KG | 8.9, 0.05, 2, 0.64 | mM |
| AAT equilibrium constant | 6.6 | forward concentration quotient convention |
| ASPNAT reference amount capacity | 29 | nmol/min/mg in the historical model |
| ASPNAT affinities for Asp and acetyl-CoA | 0.58, 0.058 | mM |
| NAA and CoASH inhibition scales | 0.85, 0.42 | mM, empirical IC50-form factors |
| Matrix clamped Glu, acetyl-CoA and CoASH | 10, 0.014, 0.026 | mM |
| Core OAA boundary | 0.00016 | mM |
| Asp, alpha-KG and NAA loss coefficients | 1, 2, 0.01 | per min |

The 29 per minute ASPNAT capacity is retained as the inherited model parameter. It is not silently reinterpreted as a measured rate. Madhavarao et al. reported partially purified rat-brain assay capacities of 27 and 23 nmol/h/mg for the two substrate titrations. Their NAA and CoA inhibition scales were empirical IC50 values. Lu et al. reported microsomal and mitochondrial fraction activities in nmol/h/mg. The assay protein denominators differ from the model reference. The complete source qualification and separate capacity-transfer sensitivity belong to the corresponding core and physiological analyses. These extension runs do not establish denominator equivalence or physiological calibration. Sources are Madhavarao et al., 2003, DOI [10.1046/j.1471-4159.2003.01905.x](https://doi.org/10.1046/j.1471-4159.2003.01905.x), Figure 7, Figure 8 and Table 1, and Lu et al., 2004, DOI [10.1016/j.molbrainres.2003.12.002](https://doi.org/10.1016/j.molbrainres.2003.12.002).

## Finite OAA model

`finite_oaa_v1.ant` changes OAA from a boundary species to a dynamic species. The state vector is matrix Asp, alpha-KG, NAA and OAA. Initial concentrations are 0.05, 0.05, 0.01 and 0.00016 mM. Matrix volume remains 1.

The amount balances are

\[
V_m\dot A=J_A-J_N-J_E,\qquad
V_m\dot K=J_A-J_K,\qquad
V_m\dot N=J_N-J_{N,out},
\]

\[
V_m\dot O=J_s+J_M-J_{CS}-J_A.
\]

Here `J_s` is an OAA amount input. It is not an OAA concentration clamp. Malate, NAD+, NADH, acetyl-CoA and the citrate output remain declared external boundaries. The model has finite kinetic supply capacity under these imposed boundaries. It does not describe a closed preparation with a finite total substrate inventory.

### Redox-resolved effective MDH law

Let M be malate, P be NAD+ and H be NADH. The fixed redox boundary satisfies

\[
P=N_T\frac{r}{1+r},\qquad H=N_T\frac{1}{1+r}.
\]

These expressions are native Antimony assignment rules for boundary species. They are not calculated by a Python rate function. The MDH expression is

\[
\phi(O)=\frac{MP-OH/K'_M}{K_MK_P}
\left[(1+M/K_M+O/K_{M,O})(1+P/K_P+H/K_H)\right]^{-1},
\qquad J_M=\lambda V_M\phi(O).
\]

It reverses when `OH/(MP) = K'_M`. The assigned values are malate 0.3 mM, total NAD 1 mM, transformed equilibrium coefficient `K'_M = 1e-5`, malate affinity 0.2 mM, OAA affinity 0.02 mM, and NAD+ and NADH affinities 0.1 mM each. Redox ratios are 100, 300 and 1000. These are declared structural scenarios. They are not estimates of a jointly measured neuronal redox state or a microscopic MDH mechanism.

Citrate synthase is

\[
J_{CS}=c_{CS}V_{CS}\frac{O}{K_{CS,O}+O}\frac{C}{K_{CS,C}+C}.
\]

The reference capacity is 14.5 nmol/min/mg. OAA and acetyl-CoA affinities are 0.005 and 0.01 mM. The acetyl-CoA boundary is 0.014 mM. The capacity multiplier is 0, 0.1, 1 or 3.

### OFF-only supply calibration

A new native execution of the canonical model supplies the accepted ASPNAT-OFF AAT flux `J_A,ref`. No previous calculated value is imported. At the canonical OAA boundary `O_ref = 0.00016 mM`, define

\[
D_{ref}=J_{A,ref}+J_{CS}(O_{ref}),\qquad
V_M=\frac{zD_{ref}}{\phi(O_{ref})},\qquad
J_{s,ref}=(1-z)D_{ref}.
\]

The `z = 0` case sets `V_M = 0` explicitly through a native piecewise rule. A positive share requires positive native `phi(O_ref)`. The scenario source is `J_s = lambda J_s,ref` and the same multiplier acts on the MDH capacity. All expressions are declared in the model. The calibrated capacity and source remain unchanged between OFF and ON.

At `lambda = 1`, the finite supply balances the fresh canonical OFF demand. Forty OFF-matching checks verify the resulting concentrations and AAT flux after independent native integration. Other supply multipliers deliberately permit a different OFF operating point.

The design uses MDH shares 0, 0.25, 0.75 and 1. Supply multipliers are 0.25, 0.5, 1 and 2. The zero-MDH cases use only redox ratio 100 because redox cannot affect them. There are 160 OFF/ON groups and 320 branches. The zero-MDH, zero-CS arm is a fixed-input control. Its steady OAA balance constrains net AAT flux to the prescribed input. It is retained regardless of the resulting percentage response.

## Conserved compartment model

`conserved_compartments_v1.ant` contains matrix Asp, alpha-KG and NAA plus external Asp, alpha-KG and NAA. External initial concentrations are 1.5, 0.05 and 3.5 mM. Matrix initial conditions are the canonical 0.05, 0.05 and 0.01 mM.

Write matrix and external subscripts as m and c. The native amount balances are

\[
V_m\dot A_m=J_A-J_{N,m}-J_E,
\quad V_m\dot K_m=J_A-J_K+J_R,
\quad V_m\dot N_m=J_{N,m}-J_T,
\]

\[
V_c\dot A_c=J_E+J_C-J_{N,c}-J_{E,c},
\quad V_c\dot K_c=J_C-J_R,
\quad V_c\dot N_c=J_{N,c}+J_T-J_{N,c,out}.
\]

The intercompartment reactions are actual native reactions with a reactant in one compartment and a product in the other. RoadRunner converts each amount rate to the corresponding concentration derivative using the appropriate volume. NAA transfer cancels exactly when the two amount balances are added.

GOT1 uses the same effective AAT law and affinity convention as the reference GOT2 law. Its fixed total forward amount capacity is 500 nmol/min/mg. The external Glu and OAA boundaries are 10 and 0.01 mM. The inherited law applied to GOT1 is a structural modeling choice.

ASPNAT has identical total amount capacity, affinity values and inhibition scales in the two locations. Its local acetyl-CoA and CoASH boundaries are 0.014 and 0.026 mM in both locations. Activity switches select absent, matrix or external ASPNAT. The two locations do not operate simultaneously in production scenarios. A simultaneous-activity setting is used only for the native algebraic equal-capacity qualification.

The amount flux definitions are

\[
J_E=g_AA_m,\quad J_{E,c}=g_cA_c,\quad
J_R=g_RK_c,\quad J_K=V_mk_KK_m,
\]

\[
J_T=V_mk_NN_m,\qquad J_{N,c,out}=V_ck_{N,c}N_c.
\]

Conductances `g_A`, `g_c` and the reference `g_R` are 1, 0.1 and 0.5 microlitre/min/mg. The alpha-KG return multiplier is 0, 0.1, 1 or 4. Matrix alpha-KG removal is 2/min. Matrix NAA transfer is 0.01/min. External NAA clearance is 0.0005 or 0.005/min.

Matrix volume remains 1 microlitre/mg and external-to-matrix ratios are 1, 5, 10 and 20. Total enzyme amount capacities and the amount conductances remain fixed as volume changes. Concentration-rate capacities therefore change with volume. This isolates bookkeeping from changes in total enzyme amount. The volume ratios, conductances and clearances are sensitivity assumptions.

There are 32 parameter configurations. Each has OFF, matrix and external branches, giving 96 branches and 64 matched comparisons. Removing alpha-KG return is a prespecified coupling control. The one-way return is a phenomenological link. It is not a full carrier model or a quantitatively calibrated malate-aspartate shuttle.

RoadRunner changes species concentrations when a compartment size is changed at fixed amount. The shared loader therefore applies volume changes first, restores model-declared mutable concentrations at the new volume, and then applies the explicit parameter and initial-state overrides. Assigned boundary species remain governed by their native rules. Native preflight tests verify the actual behavior.

## Historical native reconstructions

`historical_oaa_reconstruction_v1.ant` reconstructs the historical four-state extension. It has no finite constant OAA source and no explicit NAD boundary. Its MDH law is

\[
J_{M,h}=50\frac{M/0.2-O/(0.02\times10^{-5})}{1+M/0.2+O/0.02},
\qquad M=0.3\;\mathrm{mM}.
\]

It retains the reference CS expression and the same dynamic OAA balance. The coefficient named `Keq_MDH` in that historical expression is not the redox-resolved transformed constant in the new MDH law. The affinity factors also enter its zero-flux condition. Historical rate evaluation floors each dynamic concentration at `1e-15 mM`. Those safeguards are explicit native `max` assignment rules in the reconstruction. The original canonical Antimony model remains unclipped and unchanged.

`historical_compartments_reconstruction_v1.ant` uses equal numerical volumes, reference alpha-KG return, and external NAA clearance 0.005/min. Its matrix NAA removal leaves the modeled system. It does not enter the external NAA pool. All other listed historical equations and initial states are retained. The original zero floor for rate evaluation is explicit in native assignment rules. The historical matrix NAA loss appears in its carbon output ledger.

The historical reconstructions add one OAA OFF/ON pair and one compartment triplet. The complete extension design therefore has 194 groups, 421 branches and 227 comparisons. These counts exclude the separate new canonical reference calculation and algebraic qualification probes.

## Carbon and amount accounting

The finite OAA model has dynamic carbon inventory

\[
I_C=V_m(4A+5K+6N+4O).
\]

Its signed boundary carbon input and output are

\[
F_{in}=5J_A+2J_N+4J_s+4J_M+2J_{CS},
\]

\[
F_{out}=4J_E+5J_K+6J_{N,out}+6J_{CS}.
\]

The native identity is `F_in - F_out = dI_C/dt`. The CS input and output terms explicitly count acetyl-CoA entering and citrate leaving. A negative reversible flux retains its sign. The historical OAA model omits `J_s`.

For the conserved compartment model,

\[
I_C=V_m(4A_m+5K_m+6N_m)+V_c(4A_c+5K_c+6N_c),
\]

\[
F_{in}=9(J_A+J_C)+2(J_{N,m}+J_{N,c}),
\quad
F_{out}=4J_{E,c}+5J_K+6J_{N,c,out}.
\]

The historical compartment output additionally includes `6J_T` because matrix NAA removal is a boundary loss. The conserved transfer contributes no boundary carbon term.

ASPNAT gross C2 and C4 use are reported as `2J_N` and `4J_N` carbon-atom rates. These are distinguished from the net boundary balance and from changes in competing Asp removal. Alpha-KG removal is not an explicit alpha-KG-to-OAA pathway. The native `aKG_to_OAA_return` observable is zero in all four models. Neither the amount ledger nor the carbon ledger assigns oxidative ATP yield to that unresolved removal.

## Numerical qualification and retained chronology

Production requires a passed shared native source/runtime gate and a passed extension equation gate. The extension preflight checks native loading, amount derivatives against independently authored native balances, carbon identities, MDH equilibrium reversal, OFF-demand calibration algebra, volume conversion, fixed total enzyme capacities, conserved NAA transfer and historical boundary loss.

The shared configuration uses native CVODE in stiff mode, relative tolerance `1e-10` and absolute concentration tolerance `1e-13 mM`. The actual native amount-tolerance vector is this concentration tolerance multiplied by each species compartment volume. Its order and retained values are inspected. The time grid for endpoint eligibility is 100, 300, 1000, 3000, 10000, 30000, 100000, 300000, 1000000, 3000000 and 10000000 min.

Every branch must have finite values, concentrations no lower than `-1e-12 mM`, absolute concentration residual no greater than `1e-9 mM/min`, and scaled residual no greater than `1e-7/min`. Scaling uses the larger of concentration magnitude and a floor. The floor is `1e-6 mM` for Asp, alpha-KG and NAA pools and `1e-8 mM` for dynamic OAA. The native amount-derivative versus stoichiometry identity tolerance is `1e-9 nmol/min/mg`.

Additional extension gates require all native balance observables to be finite, every steady per-pool amount residual to be no greater than `1e-8 nmol/min/mg`, native amount and concentration identity errors no greater than `1e-9`, and the carbon ledger error no greater than `1e-8` in its carbon-rate units. The same gates apply to all response signs.

All branches in a matched group are tested at the same horizons. When every branch qualifies, a freshly reset native CVODE execution continues each endpoint at tenfold tighter tolerances. The duration is the larger of 1000 min and 25% of the qualifying horizon. Final states share the same absolute time. Allowed state drift is `1e-7 mM + 1e-6` times the larger endpoint magnitude. Allowed reaction-rate drift is `1e-9 nmol/min/mg + 1e-6` times the larger endpoint magnitude. All residual and balance gates must still pass. A failed continuation is retained and later horizons remain available.

The uniform retry rule allows a second attempt from the original initial state, with tenfold tighter integration tolerances and tenfold more allowed native internal steps. Initial failures, retries, unsuccessful horizons, rejected branches and execution errors remain in the receipts. Production comparisons exclude a group that fails the declared numerical gates. No outcome is selected because it is positive or close to a preferred biological pool.

Representative corrected-model endpoints receive an independent native RoadRunner NLEQ2 algebraic check. Historical reconstructions retain their original rate-evaluation floors and use the same native continuation gate. Their representative trajectories are still checked against the production endpoints. These additional checks are saved separately and their failures are reported.

Native source formatting and API-probe failures occurred before production. The source-formatting failure was resolved by joining reaction declarations with their rate expressions. A derivative API probe was corrected from the internal executable object to the RoadRunner API. These events are documented in provenance and are not reclassified as failed biological scenarios.

## Outputs and interpretation

Each group has an immutable result receipt with complete native parameter values, boundary concentrations, compartment sizes, initial concentrations, source and generated-SBML hashes, integration configuration, attempt chronology, states, amount rates and diagnostic observables. Consolidated JSONL and CSV files retain every group and branch. Pair tables include absolute OFF and ON fluxes, differences, raw percentages and eligibility.

Raw percentages are accompanied by an explicit reporting threshold of 1% of the newly executed canonical OFF AAT flux. This is a denominator convention, not a biological significance threshold. Absolute differences remain available when a percentage is not reportable.

Representative native trajectories use the same initial conditions, parameters and final common horizon as their production groups. The source tables include all selected native species, reactions and observables. No plotting code is included in this simulation directory.

Numerical acceptance establishes that a specified native model reached the declared endpoint criteria. It does not establish that its parameter choices or resulting pools are physiologically correct. The models leave compartment-specific protein normalization, redox state, native MDH kinetics, GOT1 capacity, transfer kinetics and NAA clearance incompletely constrained. Their results delimit conditional behavior of the stated models.


# S7. Tissue reservoir, isotope and observation specification

## Source and execution

The matrix reactions descend from the Antimony listing in the submitted supplementary document. The original text is preserved. A separately recorded executable file joins multiline mathematical statements and reaction declarations without changing its mathematical token stream. That formatting correction is necessary for the installed Antimony parser. The physiological extension changes the terminal matrix NAA loss into transfer to an external NAA reservoir. Every other original matrix reaction, parameter and initial concentration is retained unless explicitly varied in the case design.

The reservoir, passive isotope and observation models are human-readable Antimony files. Tellurium loads those files with `loada`. RoadRunner evaluates all reaction rates, derivatives and dynamic trajectories. Python enumerates cases, calls the native engine, fits parameters through native simulations and performs observation mapping. It contains no biological differential equation implementation or independent isotope propagator.

These are new executions of the submitted native specification and explicit extensions. They are not represented as recovered historical Tellurium outputs. The earlier project paper script used a different numerical implementation. Its results are not inputs to this analysis.

## Observation anchors and preparation boundaries

The human benchmark is the control synthesis rate of 9.2 ± 3.9 nmol/min/g reported by Moreno and colleagues [1]. The accessible primary abstract does not provide a matched numerical control pool and turnover estimate. Human synthesis is therefore a rate-only constraint. A rat pool or rat labeling time constant is not imposed on the human preparation.

Choi and Gruetter report NAA acetyl and aspartyl synthesis estimates of 0.7 ± 0.1 and 0.6 ± 0.1 µmol/g/h in alpha-chloralose-anesthetized rat brain [2]. Their fitted labeling time constants are 14 ± 2 and 13 ± 2 h. Their kinetic analysis estimates an approximately 8 µmol/g pool. These quantities come from the same experiment and modeling analysis. They are not three independent validation observations. The measured aspartate precursor time constant is approximately 1.0 ± 0.2 h. The model uses a 1 h first-order precursor case for the aspartyl comparison and explicitly examines other precursor inputs. Complete turnover over several time constants is distinct from the fitted time constant.

Xu and colleagues report 0.19 ± 0.02 µmol/g/h in an isoflurane-anesthetized rat neocortical preparation [3]. Their 9.9 µmol/g pool is transferred from an earlier regional concentration measurement and enters the rate calculation. The proton signal contains unresolved NAA and NAAG. The present model contains NAA alone. Its comparison with that estimate is an operational measurement comparison with an explicit chemical-resolution limitation. The Choi label constraint is not imposed on Xu's different preparation.

Reported spreads define descriptive screening bands. They are not automatically confidence intervals. Pool bands of ±10% and ±20% are analyst-selected sensitivity bands because matched independent pool uncertainties are unavailable. No independently measured neuronal matrix protein normalization, matrix NAA concentration or matched raw precursor/product curve is available here. Conditional compatibility cannot establish those quantities.

The separate isolated-mitochondria comparator of Patel and Clark uses adult rat nonsynaptic brain mitochondria under State 3 conditions [4]. Its Figure 4 caption reports aspartate efflux of 54 ± 3 nmol/min/mg mitochondrial protein without added pyruvate and NAA efflux of 8.6 ± 0.6 nmol/min/mg at 5 mM pyruvate. These are efflux measurements under defined substrate conditions. They are not resting neuronal net GOT2 flux and are not substituted into the tissue synthesis constraints.

The baseline ASPNAT capacity of 29 is an effective reference setting. The separate Madhavarao apparent maximal rates of 27 and 23 nmol/h/mg assay protein convert to 0.45 and 0.383333 nmol/min/mg [5]. Their partially purified assay-protein denominator is not a measured neuronal mitochondrial denominator. Core kinetic analyses examine that explicit transfer assumption separately. The present retained physiological grid uses effective capacities of 5, 29 and 100. That range does not claim to be a measured physiological capacity range. The NAA and CoA inhibition factors remain empirical approximations. They are not a complete fit of the source inhibition experiments.

## Matrix and external NAA

Concentrations are mM and time is min. The original matrix has a unit volume. Its dimensional interpretation is one microliter per mg of an unidentified reference-protein denominator. Under that explicit convention, a matrix rate of one mM/min equals one nmol/min/mg reference protein. This does not identify total tissue protein, neuronal protein or mitochondrial protein.

Let matrix and external volumes be V_m and V_e. Matrix NAA is N_m and external NAA is N_e. In the generalized equations below, J_N denotes a matrix concentration production rate. Its corresponding native amount rate is R_N=V_m J_N. The native original reaction identifier `J_ASPNAT` denotes that amount rate. Its numerical equality with a concentration rate holds at the retained V_m=1 only. The native reactions are

- Matrix NAA synthesis at the original ASPNAT amount rate R_N.
- Transfer from matrix to external NAA at amount rate V_m k_m N_m.
- External clearance at amount rate V_e k_e N_e.

The native mass balances imply

\[
\frac{dN_m}{dt}=J_N-k_mN_m,
\qquad
\frac{dN_e}{dt}=\frac{V_m}{V_e}k_mN_m-k_eN_e.
\]

Their summed amount balance is

\[
\frac{d(V_mN_m+V_eN_e)}{dt}=V_mJ_N-V_ek_eN_e.
\]

Transfer cancels. The one-way transfer is a phenomenological topology, not a measured mitochondrial transporter law. External clearance has no feedback onto matrix synthesis in this topology. Its absence is a model limitation, not evidence that external clearance cannot affect synthesis biologically.

Matrix residence is 1/k_m. External residence is 1/k_e when k_e is positive. At steady state, total NAA amount divided by its production rate is the sum of these residence times. This is not generally an isotope-labeling time constant or a nonlinear concentration accumulation time.

## Prespecified cases and shared OFF reference

The full matrix design contains 1,215 cases. OAA is 50, 160 or 500 nM. Aspartate export is 0.3, 1 or 3/min. Alpha-ketoglutarate removal is 1, 2 or 4/min. Effective ASPNAT capacity is 5, 29 or 100 nmol/min/mg reference protein. The empirical NAA inhibition scale is 0.5, 0.85 or 1.5 mM. Matrix NAA transfer is 0.001, 0.003, 0.01, 0.03 or 0.1/min. Other original parameters remain at their submitted values. These are sensitivity assumptions and retained primitive designs, not independent physiological measurements.

There are 135 distinct OFF dynamic systems. With ASPNAT capacity set to zero, its inhibition scale no longer affects any reaction. Native reaction-rate and derivative probes verify that independence at two nonsteady states. One OFF integration is shared with the nine capacity/inhibition ON combinations for each remaining parameter vector. Each group is integrated to a common horizon and then continued on the same schedule. The logical OFF parameterization for each pair retains that pair's inhibition scale. The cache is justified by the verified absence of its effect when ASPNAT is zero.

The native physical reservoir uses an external-to-matrix volume ratio of 10 and external residence of 12 h during these steady-state integrations. Its linear, one-way structure permits additional external-residence and volume observation maps without altering the matrix solution. Those maps are analytical consequences of the native reaction balances. They are not counted as additional dynamic integrations. Thirty-eight separate native reservoir trajectories explicitly verify volume and clearance changes.

Each pair reports AAT ON and OFF, their signed difference, ASPNAT flux, ASPNAT/AAT, all modeled concentrations, reaction-quotient displacement, inhibition and residuals. The aspartate partition is checked from the independently reported native fluxes and concentrations. A relative effect is interpreted only when absolute OFF AAT exceeds one percent of a freshly simulated original-reference OFF flux. The unfiltered ratio and its low-denominator flag are retained. Neither eligibility nor case selection depends on effect sign.

## Tissue mapping and non-identifiability

Let rho be an assumed amount of reference-normalized protein per gram of tissue. Then V_m is 0.001 rho mL/g and tissue NAA synthesis is rho J_N nmol/min/g. The amount measurement is

\[
P_{N,tissue}=V_mN_m+V_eN_e
\]

in µmol/g. At steady state, N_e equals V_m J_N/(V_e k_e). Thus the external volume changes its concentration while preserving the external amount. Rate and total pool alone cannot identify that volume.

Every matrix condition is mapped across external residence of 1, 6, 12, 24 and 48 h, rho of 1, 3, 10, 30 and 100 mg reference/g, and external volume of 0.1, 0.3, 0.6 and 0.9 mL/g. This yields 121,500 assumption mappings. The geometric bound V_m+V_e≤1 mL/g is explicitly assumed. Incompatible geometry and numerical failures are retained. Matching row counts include repeated volume mappings. Summaries also report distinct matrix-condition counts.

Separate calibration surfaces solve for the rho required to reproduce a central tissue rate. Where a pool anchor exists, they solve for external residence required to reproduce the central pool and its 0.8 and 1.2 sensitivity factors. A nonpositive required external residence is incompatible with the specified serial topology. Fitted rho and residence are reported as calibrated values. Rate and pool are not counted again as held-out checks. The corresponding labeling comparison is a same-study, model-dependent consistency diagnostic. There are 39 distinct calibration timing curves in the retained full design. Their repeated use across matrix conditions is recorded by a shared curve identifier.

## Native isotope model and observation fit

The isotope model concerns one NAA moiety at a time. Enrichment is normalized to the assumed precursor asymptote. A fraction of one therefore does not assert 100% absolute carbon-13 enrichment. The prescribed precursor is either an immediate normalized step or a first-order approach to that plateau with time constant 0.5, 1, 2 or 6 h. These are assumed inputs, not recovered experimental precursor curves.

The native model has precursor, labeled matrix NAA and labeled external NAA states. Label synthesis is J_N times precursor enrichment. Matrix label transfers at the same coefficient as unlabeled NAA, and external label clears at the same coefficient as the external pool. It is a passive tracer at metabolic steady state. No isotope effect on reaction rates is assumed. Equal NAA-amount detection across the two compartments is an explicit observation assumption.

Because the tracer equations are linear in production, the timing grid uses a unit production scale. Normalized enrichment is independent of that arbitrary amplitude and of the external concentration representation. The amount balances are explicitly checked at several external volumes. The grid crosses five matrix transfer coefficients, five external residence times and five precursor inputs, giving 125 distinct timing settings. All curves are generated by native Antimony reactions and RoadRunner integration.

The reported tissue labeling time constants are fitted kinetic parameters. The serial-pool model's time to 63.2% labeling is reported separately as a timing diagnostic. It is never treated as the same estimand.

A distinct native Antimony one-pool observation model is fit to the native serial-pool curve. Fits use 229 equally spaced times including both endpoints over each of 0–19, 0–72 and 0–240 h. All points have equal weight. The normalized plateau is fixed at one. The sole fitted parameter is the one-pool labeling time constant, constrained to 0.01–1,000 h. A scalar golden-section search minimizes mean squared error by repeatedly simulating the observation model through RoadRunner. A precursor-aware fit uses the prescribed precursor input. A separate naive fit assumes a step precursor. Fitted curves, time constants, errors and fit-bound flags are retained. This is model-to-model observation mapping. It does not refit measured Choi data.

For preparation-specific consistency screens, the 19 h precursor-aware time constant is compared with the reported fitted band only where a study supplies it. The assumed acetyl input is a step. The aspartyl input uses a 1 h time constant. Other inputs are reported as sensitivities. Curves constructed from the published central and spread time constants are native observation-model illustrations, not experimental data points.

## Dynamic limits and numerical evidence

The full physical-reservoir design contains 19 settings in both ASPNAT arms, giving 38 trajectories. Fifteen settings cross the five matrix transfer coefficients with external residence of 1, 12 and 48 h. Three further settings change the protein/volume map at a reference 12 h residence. The last setting has zero external clearance. All trajectories use the same 72 h horizon in both arms. Matrix initial concentrations are Asp=0.05, alpha-ketoglutarate=0.05 and NAA=0.01 mM. External NAA begins at zero for these dynamic comparisons. Native accounting reactions integrate synthesis and clearance and provide a cumulative amount-conservation check.

Sustained synthesis with zero external clearance yields ongoing accumulation. It is a finite-horizon result, not a claimed finite steady state. With ASPNAT OFF, the initial NAA amount is conserved and redistributes. Exact zero clearance is not a calibrated chronic disease model.

The shared native CVODE protocol uses relative tolerance 1e-10 and a concentration-equivalent absolute tolerance of 1e-13 mM. Absolute amount tolerances scale with compartment volume. Steady-state acceptance requires finite nonnegative concentrations, an absolute concentration derivative no larger than 1e-9 mM/min, concentration-scaled derivative no larger than 1e-7/min, native stoichiometric balance and flow-scaled residual no larger than 1e-8. All physiological groups first settle for 100,000 min and can continue uniformly if required. This common lower horizon also resolves extremely small residual OFF reservoir amounts under the flow-scaled criterion. A fresh native continuation uses tenfold tighter tolerances. Attempts, unsuccessful horizons, retries and final nonconvergence remain in the record.

Native RoadRunner RK4 repeats five tracer cases, including equal residence times, and three full reservoir trajectories. Tracer steps are at most 0.05 min and are repeated at 0.025 min. Reservoir steps are at most 0.001 min, with one trajectory repeated at 0.0005 min. Requested output intervals are subdivided explicitly, and native endpoint times are checked. An initial coarse native RK45 check failed and is retained as qualification evidence. It is not used for production results or claimed as a passing independent check. Tracer fractions must remain bounded and monotone within numerical allowance. The matrix step-input solution is also checked against its analytical first-order limit. That expression is a verification identity, not the production tracer engine. Native rate probes and cumulative accounting verify amount conservation independently of effect sign.

## Reproduction and outputs

Run `python antimony_execution/physiology/run_physiology.py --profile full --out antimony_results/physiology_v1` in the established Tellurium environment. Its required shared-library environment must be active. The smoke profile is a bounded runtime qualification and is not a substitute for the full design. The output directory must not already exist.

The run records source snapshots and hashes, runtime versions, configuration, an append-only ledger, raw native branch records, pair and endpoint tables, attempt histories, fixed observation maps, calibration surfaces, native label and reservoir trajectories, native fitted curves, numerical checks and summary counts. Plotting code is outside this simulation package. No whole-cell ATP balance or chronic disease phenotype follows from these reduced models.

## Primary references

[1] Moreno A, Ross BD, Blüml S. Direct determination of the N-acetyl-L-aspartate synthesis rate in the human brain by 13C MRS and [1-13C]glucose infusion. Journal of Neurochemistry. 2001;77:347–350. https://doi.org/10.1046/j.1471-4159.2001.t01-1-00282.x

[2] Choi IY, Gruetter R. Dynamic or inert metabolism? Turnover of N-acetyl aspartate and glutathione from D-[1-13C]glucose in the rat brain in vivo. Journal of Neurochemistry. 2004;91:778–787. https://doi.org/10.1111/j.1471-4159.2004.02716.x

[3] Xu S, Yang J, Shen J. Measuring N-acetyl aspartate synthesis in vivo using proton magnetic resonance spectroscopy. Journal of Neuroscience Methods. 2008;172:8–12. https://doi.org/10.1016/j.jneumeth.2008.04.001

[4] Patel TB, Clark JB. Synthesis of N-acetyl-L-aspartate by rat brain mitochondria and its involvement in mitochondrial/cytosolic carbon transport. Biochemical Journal. 1979;184:539–546. https://doi.org/10.1042/bj1840539

[5] Madhavarao CN, Chinopoulos C, Chandrasekaran K, Namboodiri MAA. Characterization of the N-acetylaspartate biosynthetic enzyme from rat brain. Journal of Neurochemistry. 2003;86:824–835. https://doi.org/10.1046/j.1471-4159.2003.01905.x



# S8. Interpretation of the preparation-specific results

At the ±20% analyst-selected pool band, the fixed mapping grid has 432 acetyl-compatible rows representing 108 distinct matrix conditions and 596 aspartyl-compatible rows representing 149 distinct conditions. At ±10%, those counts are 268/67 and 356/89, respectively. Changing a screening band changes these deterministic counts; it does not change a statistical confidence level.

Central synthesis/pool calibration yields 972 positive-external-residence mappings for each Choi moiety, representing four unique timing curves. The remaining 243 cases require nonpositive external residence. Acetyl has zero of four unique curves, or zero of 972 repeated mappings, inside the 12–16 h fitted-time band. Aspartyl has three of four curves, or 729 of 972 mappings, inside the 11–15 h band. Each unique central curve is reused by 243 matrix conditions. Figure R7 shows four points per moiety rather than hundreds of apparent independent observations.

The human rate-only comparison has 11,880 matching rows and 594 distinct matrix conditions. Its pool and labeling checks are not applicable. Xu has 764 rows and 191 matrix conditions within its rate-plus-transferred-pool ±20% screen, and 484/121 within ±10%. Its fitted-time constraint is also not applicable. Numerical zero placeholders in a generic summary schema are not interpreted as failed unavailable tests. Source-status tables state the difference explicitly.

The physical model’s total amount divided by synthesis is the sum of matrix and external residence times. Serial mixing and a delayed precursor change the observed enrichment curve. The 19-h fitted time constant, a long-window fit and t63 are therefore retained as different quantities. No fitting of measured Choi trajectories was performed. Fitted and native synthetic curves are provided for checking the observation mapping.

# S9. Figure changes and reproduction

## Table S6. Relationship to the submitted figures

| Submitted figure | Revised location | Change |
|---|---|---|
| 1, network concept | Main balance equations and Table 1; native model inventory | Explicit scope and reaction definitions replace claims of a complete physiological pathway |
| 2, reference transient/equilibrium | Figure S1 | Newly simulated curves, resolved early time, simultaneous Q/Keq, no common 115 µM threshold |
| 3, NAA accumulation/removal | Figures S1D and S3E–F; reservoir analysis | Effective removal label and matrix-versus-tissue distinction |
| 4, capacity and contour | Figures R1, R2 and S2 | Assay-transfer sensitivity, physical units, defined 30% contour and true reference coordinates |
| 5, substrate maps | Figures R2 and S2 | Common coordinates, native data and absolute rates |
| 6, export-dependent responses | Figures R2 and S3 | Matched formulation comparison, absolute rates and denominator-qualified percentages |
| 7, capacity and local sensitivity | Figures S3 and S4 | Percent-of-reference capacity, centered ±1% and ±0.5% sensitivities |
| 8, energetic proxies | Figure S8 | C4 and C2 carbon accounting replaces transformed ATP proxies |
| 9, compartments | Figures R6 and S7 | Each configuration’s own OFF baseline, explicit transfer/volumes and common-horizon trajectories |
| 10, categorical perturbations | Figure S3 and explicit parameter statements | Graded parameters, no connecting lines between disease categories, correct removal arithmetic |
| Additional result | Figures R3, R4, R5, R7, S5 and S6 | Rate conditioning, uncertainty, finite supply, observation consistency, dependence and generic/microscopic controls |

The simulation archive contains native model and execution code only. Plotting code is supplied in separate reporting material, with CSV source tables, captions, vector PDFs/SVGs and 300-dpi PNGs. Every figure is linked to its accepted native source data. Reproduction begins with native source/runtime and equation qualification, then runs the requested suite into a new output directory. No old SciPy module or withdrawn result is needed. The full command inventory is in the portable launcher README. Public repository deposition has not been performed and no DOI is invented.

# S10. Exact runnable core listing

The listing below is the formatting-only executable copy. Comments were omitted and continued statements joined; it is mathematically token-identical to the submitted core. Full authored comparator and extension sources, native SBML exports and all parameter defaults are supplied as separate files in the simulation archive.

```
model NAA_ReliefValve()
    compartment mito = 1.0;
    species Asp in mito;
    species aKG in mito;
    species NAA in mito;
    const species Glu in mito;
    const species OAA in mito;
    const species AcCoA in mito;
    const species CoASH in mito;
    Asp   = 0.050;
    aKG   = 0.050;
    NAA   = 0.010;
    Glu   = 10.0;
    OAA   = 0.000160;
    AcCoA = 0.014;
    CoASH = 0.026;
    Vr_AAT := Vf_AAT * Km_aKG * Km_Asp_AAT / (Keq_AAT * Km_Glu * Km_OAA);
    J_AAT: Glu + OAA -> Asp + aKG; (Vf_AAT * Glu * OAA / (Km_Glu * Km_OAA) - Vr_AAT * Asp * aKG / (Km_aKG * Km_Asp_AAT)) / ((1 + Glu/Km_Glu + Asp/Km_Asp_AAT) * (1 + OAA/Km_OAA + aKG/Km_aKG));
    J_ASPNAT: Asp + AcCoA -> NAA + CoASH; Vmax_ASPNAT * (Asp / (Km_Asp_ASPNAT + Asp)) * (AcCoA / (Km_AcCoA + AcCoA)) * (1 / (1 + NAA / IC50_NAA)) * (1 / (1 + CoASH / IC50_CoA));
    J_export: Asp -> ; k_export * Asp;
    J_aKG_removal: aKG -> ; k_aKG * aKG;
    J_NAA_export: NAA -> ; k_NAA * NAA;
    Vf_AAT      = 1615.0;
    Km_Glu      = 8.9;
    Km_OAA      = 0.050;
    Km_Asp_AAT  = 2.0;
    Km_aKG      = 0.64;
    Keq_AAT     = 6.6;
    Vmax_ASPNAT   = 29.0;
    Km_Asp_ASPNAT = 0.580;
    Km_AcCoA     = 0.058;
    IC50_NAA     = 0.850;
    IC50_CoA     = 0.420;
    k_export = 1.0;
    k_aKG    = 2.0;
    k_NAA    = 0.01;
end
```




# Figures

## Figure S1. Native source trajectories and the state-dependent equilibrium criterion

![Figure S1. Native source trajectories and the state-dependent equilibrium criterion](../figures/S1.png)

Both branches start at the original 0.050 mM Asp, 0.050 mM alpha-ketoglutarate and 0.010 mM NAA. Panels A and B resolve the first 0.1 min. An independently configured native Runge–Kutta 4/5 calculation agrees with native CVODE over this interval; the early behavior is not a plotting interpolation artifact. Panels C and D use 1,201 saved points through 10,000 min, with a linear region at zero and a logarithmic time scale thereafter. Forward AAT has Q/Keq below one. The aspartate reversal concentration is Keq[Glu][OAA]/[alpha-ketoglutarate] and therefore changes with time and branch; a common 115 µM threshold is not used. The small initial OFF NAA pool decays. The plotted long endpoint is distinct from the common 4,000-min accepted reference comparison.

## Figure S2. OAA and acetyl-CoA grid under the original effective law

![Figure S2. OAA and acetyl-CoA grid under the original effective law](../figures/S2.png)

All 441 pairs use the same physical units and coordinates. OAA spans 0.01–10 µM and acetyl-CoA spans 1–100 µM. Circles identify the original 0.16 µM OAA and 14 µM acetyl-CoA coordinates. Panels A and B share a logarithmic absolute-flux color scale. Panels C and D show absolute and relative changes. Aspartate export is 1 min−1 and effective NAA removal is 0.01 min−1. Clamped inputs and the 1 µL mg−1 reference volume are model assumptions.

## Figure S3. Graded perturbations with absolute and denominator-qualified responses

![Figure S3. Graded perturbations with absolute and denominator-qualified responses](../figures/S3.png)

Capacity is expressed as percent of the original setting of 29; the sampled absolute capacity range is 0–100 nmol min−1 mg−1 reference protein. Export and effective NAA removal use their respective original coefficients of 1 and 0.01 min−1 as 100%. These are continuous parameter titrations, not categorical disease conditions. OFF and ON absolute fluxes appear at left. Panel D uses a logarithmic response axis. Relative values at right are omitted when OFF flux is below 1% of the freshly calculated original OFF flux; raw values and reasons remain in the source table. Zero ASPNAT capacity makes the two model branches identical. The NAA coefficient describes effective removal from the modeled matrix pool and is not equated with neuronal ASPA activity or a specific transporter.

## Figure S4. Local sensitivity to the perturbation size

![Figure S4. Local sensitivity to the perturbation size](../figures/S4.png)

The normalized centered sensitivity is [F(p(1+h))−F(p(1−h))]/[2hF(p)], with h=0.01 and 0.005. F is the absolute AAT change in panel A and its relative percentage in panel B. Both effective and matched ping-pong AAT use first-order export. Every endpoint is independently integrated and accepted through the native runner. Thermodynamically dependent quantities are recalculated by Antimony assignment rules. Overlapping points show agreement of the two finite-difference steps, not statistical precision. Parameter names denote model parameters, not measured control coefficients in tissue.

## Figure S5. Effects of imposed parameter dependencies

![Figure S5. Effects of imposed parameter dependencies](../figures/S5.png)

Each of five dependency scenarios contains 1,000 parameter vectors evaluated with the effective AAT/first-order-export formulation and with the ping-pong AAT/bilateral-exchange formulation. The top and bottom rows show these formulations separately. The paired-flux panels show every OFF/ON pair and a dotted identity line. The remaining panels show empirical cumulative distributions of absolute and relative AAT changes. Relative axes are logarithmic. Scenario A imposes an inverse OAA/acetyl-CoA dependency. Scenario B adds a positive OAA/export dependency. Transformed scenarios alter selected marginal distributions through clipped scores. Rank-preserved scenarios retain each original sampled marginal exactly. The construction is shared across formulations, giving 10,000 paired calculations. All pass the numerical gates. These dependencies are imposed sensitivity assumptions, not measured correlations. Colors and symbols identify design scenarios, not experimental groups. Exact realized rank correlations and all vectors are supplied in the source tables. Absolute rates use the same reference-protein convention as R4.

## Figure S6. Product-removal controls and microscopic AAT nonidentifiability

![Figure S6. Product-removal controls and microscopic AAT nonidentifiability](../figures/S6.png)

A compares native OFF/ON AAT rates for ASPNAT and two generic aspartate sinks across three OAA values and three export coefficients. The linear and saturable sinks are matched to the freshly integrated original ON ASPNAT flux at its corresponding aspartate concentration. Their parameters are then fixed across the structural controls. The dotted identity line marks zero AAT change. B compares the additional sink flux with the absolute AAT response. The dotted line marks complete conversion of added sink flux into additional AAT throughput. Points below it also displace existing aspartate export. C and D show nine positive microscopic ping-pong realizations with the same apparent capacities, affinities and equilibrium constant. The free forward and reverse residence fractions each take values 0.1, 0.5 and 0.9. C uses first-order export and D uses bilateral exchange. Heatmap color and first-line cell numbers show the absolute AAT difference. The second line gives the corresponding relative change. Every microscopic case is matched to the same native original OFF point. All 27 sink comparisons and 18 microscopic comparisons passed the numerical gates. These are structural sensitivity scenarios, not identified neuronal elementary constants. Absolute rates are nmol/min/mg reference protein under the assumed volume convention.

## Figure S7. Native trajectories are compared at a common horizon within each configuration

![Figure S7. Native trajectories are compared at a common horizon within each configuration](../figures/S7.png)

The finite-OAA setting in panels A and C is CS multiplier 1, MDH share 0.25, NAD+/NADH 300 and supply multiplier 1. Both branches share a 4000-min final comparison time. The compartment setting in panels B and D is external/matrix volume ratio 5, alpha-KG return multiplier 1 and external NAA clearance 0.005/min. Its three placement branches share a 12500-min comparison time. All curves start from the prescribed original initial concentrations. AAT flux axes are logarithmic and all plotted AAT fluxes are positive. Time uses a symmetric-log display with a linear region up to 0.01 min, preserving the initial zero-time sample. Panel D is the total amount of NAA in the two modeled reaction compartments. The plotted trajectories were independently regenerated through the native models and checked against the qualified production endpoints. Tissue observation and labeling models are separate analyses.

## Figure S8. NAA carbon withdrawal and incremental replacement are distinct quantities

![Figure S8. NAA carbon withdrawal and incremental replacement are distinct quantities](../figures/S8.png)

(A) The fresh canonical OFF and ON reference states partition gross C4 output between competing Asp loss and the C4 moiety of NAA loss. (B) ON-state ASPNAT incorporates one C2 acetyl moiety and one C4 aspartyl moiety per NAA. Values are carbon-atom rates, not NAA molecule rates. (C) Gross NAA C4 flow is 0.316645 nmol C/min/mg. Reduced competing Asp C4 output offsets 0.142331, leaving 0.174314 nmol C/min/mg of incremental OAA-derived C4 demand in this reference closure. No alpha-KG-to-OAA return reaction is represented, so no recycling credit is assigned. This explicit zero-return assumption is required when interpreting the increment as a replacement requirement. (D) All 160 finite-OAA pairs compare gross NAA C4 incorporation with the signed change in explicit OAA replenishment, four times the change in finite OAA input plus MDH flux. The dashed line marks equality of these two quantities. Reduced CS use and displaced Asp loss can offset gross NAA withdrawal. Colors identify MDH share. Black-edged diamonds are the fixed-input controls. Full native carbon ledgers retain signed reversible fluxes and include acetate-derived carbon in citrate formation. These balances do not assign ATP yield to unresolved alpha-KG removal.