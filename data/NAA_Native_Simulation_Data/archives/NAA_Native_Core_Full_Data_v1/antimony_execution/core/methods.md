# Native core simulations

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
