# NAA synthesis, reservoir and labeling analysis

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

Each pair reports AAT ON and OFF, their signed difference, ASPNAT flux, ASPNAT/AAT, all modeled concentrations, reaction-quotient displacement, inhibition and residuals. The aspartate partition is checked from the independently reported native fluxes and concentrations. A relative effect is interpreted only when absolute OFF AAT is at least one percent of a freshly simulated original-reference OFF flux. The unfiltered ratio and its low-denominator flag are retained. Neither eligibility nor case selection depends on effect sign.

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

1. Moreno A, Ross BD, Blüml S. Direct determination of the N-acetyl-L-aspartate synthesis rate in the human brain by 13C MRS and [1-13C]glucose infusion. Journal of Neurochemistry. 2001;77:347–350. https://doi.org/10.1046/j.1471-4159.2001.t01-1-00282.x
2. Choi IY, Gruetter R. Dynamic or inert metabolism? Turnover of N-acetyl aspartate and glutathione from D-[1-13C]glucose in the rat brain in vivo. Journal of Neurochemistry. 2004;91:778–787. https://doi.org/10.1111/j.1471-4159.2004.02716.x
3. Xu S, Yang J, Shen J. Measuring N-acetyl aspartate synthesis in vivo using proton magnetic resonance spectroscopy. Journal of Neuroscience Methods. 2008;172:8–12. https://doi.org/10.1016/j.jneumeth.2008.04.001
4. Patel TB, Clark JB. Synthesis of N-acetyl-L-aspartate by rat brain mitochondria and its involvement in mitochondrial/cytosolic carbon transport. Biochemical Journal. 1979;184:539–546. https://doi.org/10.1042/bj1840539
5. Madhavarao CN, Chinopoulos C, Chandrasekaran K, Namboodiri MAA. Characterization of the N-acetylaspartate biosynthetic enzyme from rat brain. Journal of Neurochemistry. 2003;86:824–835. https://doi.org/10.1046/j.1471-4159.2003.01905.x
