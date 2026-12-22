# Conditional effects of N-acetylaspartate synthesis on mitochondrial aspartate aminotransferase flux

Reproducibility package: Narayanan Puthillathu

Correspondence: puthillathu.1@osu.edu

Keywords: N-acetylaspartate, NAT8L, aspartate aminotransferase, Antimony, Tellurium, compartmental modeling

# Abstract

N-acetylaspartate (NAA) synthesis consumes aspartate and acetyl-CoA, but its effect on net mitochondrial aspartate aminotransferase (AAT/GOT2) throughput depends on substrate supply, competing removal and compartment coupling. We tested these dependencies by executing the submitted Antimony model and explicit Antimony extensions through Tellurium and native libRoadRunner. The reference model reproduced an AAT increase from 0.140953 to 0.184531 nmol min⁻¹ mg⁻¹ reference protein when aspartate N-acetyltransferase (ASPNAT) was enabled, a difference of 0.043578 and a relative increase of 30.92%. This reference uses an assumed 1 µL mg⁻¹ matrix volume and an effective ASPNAT capacity of 29. Separate assay-capacity transfer sensitivities reduced the increase to approximately 2.52–2.81%, without identifying a neuronal capacity. Complete reversible ping-pong and bilateral transport comparators were matched at their OFF states, and absolute effects were reported alongside denominator-qualified percentages. The uncertainty analysis comprised 25,000 paired calculations from reused parameter vectors and prescribed dependence scenarios. Finite OAA supply could eliminate additional steady AAT throughput, whereas explicit compartment coupling permitted both positive and negative responses. A preparation-specific observation model separated matrix NAA, tissue amount and precursor-dependent labeling. Central synthesis/pool calibration did not reproduce the reported acetyl-label time-constant band, although three of four distinct aspartyl curves were compatible. These calculations establish conditional behavior of specified reaction networks. They do not establish the physiological magnitude of an ASPNAT-dependent GOT2 effect, a net ATP benefit or a chronic disease mechanism.

# 1. Introduction

NAA synthesis links aspartate and acetyl-CoA metabolism. Biochemical studies of brain preparations established synthesis from these substrates and supported a role for NAA-derived acetate in lipid synthesis (D’Adamo and Yatsu, 1966; D’Adamo et al., 1968; Patel and Clark, 1979). Molecular identification of NAT8L and characterization of ASPNAT activity provided a basis for testing specific kinetic hypotheses (Madhavarao et al., 2003; Ariyannur et al., 2010; Wiame et al., 2010). A possible immediate effect of synthesis is removal of an AAT product. The forward AAT reaction converts glutamate and oxaloacetate (OAA) into aspartate and alpha-ketoglutarate. Removing aspartate can change its reaction quotient and net rate, even when downstream NAA use is outside the modeled system.

This effect needs a quantitative interpretation that distinguishes reaction-network bookkeeping from an established biological function. Adding an irreversible aspartate sink changes the steady-state balance. An increase in net AAT throughput need not equal the added sink flux because competing aspartate export can decrease. Furthermore, the magnitude depends on the selected capacities and imposed boundary concentrations. Tissue NAA concentration, synthesis rate, isotope exchange and net GOT2 throughput are different observables. AAT isotope exchange can occur without an equivalent net interconversion (Kimmich et al., 2002), so labeling alone cannot identify the proposed net flux effect.

Localization is a separate uncertainty. Mitochondrial and fractionation studies support a mitochondrial contribution to NAA synthesis, but fraction purity and the interpretation of endogenous staining limit the strength of a matrix-localization claim (Ariyannur et al., 2008; Lu et al., 2004; Arun et al., 2009). Recombinant NAT8L studies reported association with the endoplasmic reticulum, including observations in primary neurons, and subsequent work examined determinants of that localization (Wiame et al., 2010; Tahay et al., 2012). These observations are not resolved by a favorable simulation. We therefore treat matrix ASPNAT as a model premise and compare a separately specified extra-mitochondrial topology without proposing pathological relocalization.

The purpose of this study is to determine which conclusions follow from the reduced node, how the conclusions change when its assumptions change, and which quantities remain unidentified. Larger models already describe integrated mitochondrial energetics, neuronal redox responses and neuron–astrocyte metabolism (Wu et al., 2007; Berndt et al., 2015; Aubert and Costalat, 2005). The present model isolates the aspartate-removal question. It does not replace those systems or calculate their respiratory, electrical or intercellular processes. All results reported here are newly calculated from native Antimony sources, including explicit comparisons of mechanism, transport, capacity, OAA supply, compartment amounts and tissue observation.

# 2. Methods

## 2.1. Native model source and execution

The authoritative core is the NAA_ReliefValve Antimony listing in the submitted supplementary material. The exact listing is preserved. Its line wrapping left mathematical assignments and reaction declarations incomplete for the established parser. A separate executable copy joins those statements and removes comments without changing any of the 294 mathematical, numerical or identifier tokens. The original and runnable source hashes and the token comparison accompany the code. Original initial concentrations are 0.050 mM aspartate, 0.050 mM alpha-ketoglutarate and 0.010 mM NAA in both branches. OFF sets ASPNAT capacity to zero; ON retains the stated capacity.

All biological rate laws and state evolution are defined by actual Antimony files loaded with Tellurium loada. The established environment used Python 3.11.14, Tellurium 2.2.11.1, Antimony 3.1.0 and libRoadRunner 2.8.0. Native RoadRunner CVODE performed production integration. Python selected designs, queried native rates, performed outer scalar conditioning and summarized results. SciPy was used for scalar root finding and sampling statistics in the core design, not for biological ODE integration. The approach separates a human-readable reaction specification from its numerical execution (Smith et al., 2009; Medley et al., 2018). No withdrawn SciPy trajectory or calculated endpoint was used as a result or fitting target.

## 2.2. Core balances, units and parameter status

The core contains dynamic matrix aspartate, alpha-ketoglutarate and NAA. Glutamate, OAA, acetyl-CoA and CoASH are clamped. A reversible effective AAT law produces aspartate and alpha-ketoglutarate. ASPNAT consumes aspartate and acetyl-CoA, forms NAA and CoASH, and includes empirical NAA and CoASH inhibition factors. Aspartate, alpha-ketoglutarate and NAA have first-order removal terms. The full equations and all variant definitions appear in the Supplementary Information and the native source files.

\[
V_m\frac{d[Asp]}{dt}=J_{AAT}-J_{ASPNAT}-J_{export}.
\]
\[
V_m\frac{d[\alpha KG]}{dt}=J_{AAT}-J_{\alpha KG,out},\qquad
V_m\frac{d[NAA]}{dt}=J_{ASPNAT}-J_{NAA,out}.
\]

Concentrations are mM and time is minutes. In the original normalized compartment, the explicitly assumed volume of 1 µL per mg reference protein makes 1 mM min⁻¹ numerically equivalent to 1 nmol min⁻¹ mg⁻¹. This convention does not make the reference protein identical to assay protein or to a measured mitochondrial-protein fraction per gram of tissue. Table 1 distinguishes transferred parameters, assumptions and conditional calibration. Initial conditions are model inputs, not measured neuronal pools. The reference matrix aspartate concentration is a model output and is not justified by substituting a whole-tissue measurement.

**Table 1. Reference parameters and their status**

| Parameter or boundary | Reference value | Status and interpretation |
| --- | --- | --- |
| AAT effective forward capacity | 1,615 nmol min⁻¹ mg⁻¹ | Inherited composite capacity. Not a jointly measured neuronal forward branch. |
| AAT Glu / OAA affinity | 8.9 / 0.050 mM | Transferred effective parameters from the submitted model. |
| AAT Asp / alpha-ketoglutarate affinity | 2.0 / 0.64 mM | Transferred effective parameters. Mechanistic reinterpretation applies only to the complete comparator. |
| Forward AAT equilibrium constant | 6.6 | Adopted concentration-quotient convention. Not remeasured under matched neuronal conditions. |
| ASPNAT reference capacity | 29 nmol min⁻¹ mg⁻¹ | Selected effective reference setting. Separate assay transfers use 23/60 and 27/60. |
| ASPNAT Asp / acetyl-CoA affinity | 0.580 / 0.058 mM | Transferred substrate-saturation scales (Madhavarao et al., 2003). |
| NAA / CoASH inhibition scale | 0.850 / 0.420 mM | Reported IC50 values used in empirical factors, not mechanistic binding constants. |
| Clamped Glu / OAA | 10 / 0.000160 mM | Assumed reference boundaries. OAA becomes dynamic in the supply extension. |
| Clamped acetyl-CoA / CoASH | 0.014 / 0.026 mM | Assumed reference boundaries. |
| Asp export / alpha-ketoglutarate removal | 1 / 2 min⁻¹ | Assumed first-order removal coefficients. |
| Effective matrix NAA removal | 0.01 min⁻¹ | Assumed core loss. Transfer is specified separately in conserving extensions. |
| Reference matrix volume / temperature | 1 µL mg⁻¹ / 310.15 K | Assumed unit conversion and thermodynamic reporting convention. |
| Initial Asp / alpha-ketoglutarate / NAA | 0.050 / 0.050 / 0.010 mM | Original source initial concentrations in both branches; OFF changes capacity only. |

All capacity units refer to the model reference-protein denominator unless explicitly identified as assay protein. The full source and variant specification is in the Supplementary Information.

At steady state the added synthesis flux partitions between changed AAT throughput and changed competing export. We report this identity directly.

\[
\Delta J_{AAT}=J_{ASPNAT,on}+\Delta J_{export}.
\]

The reaction quotient is evaluated using the simultaneous metabolite concentrations. With concentrations treated as activities, the reported conditional reaction Gibbs energy is RT ln(Q/Keq) at 310.15 K. The aspartate reversal concentration changes with alpha-ketoglutarate. It is not a single horizontal threshold applicable to both branches.

\[
\frac{Q}{K_{eq}}=\frac{[Asp][\alpha KG]}{K_{eq}[Glu][OAA]},\qquad
[Asp]_{reversal}=\frac{K_{eq}[Glu][OAA]}{[\alpha KG]}.
\]

## 2.3. Kinetic and transport comparisons

The original product-denominator AAT equation is described as an effective reversible law. A complete reversible two-half-reaction ping-pong comparator was derived from two enzyme forms and two complexes. Its apparent constants obey a squared forward/reverse capacity relation. The full rate law and capacity relation were changed together. Nine positive microscopic realizations test nonuniqueness of the apparent-parameter description. Each comparator was matched using native rates at the freshly calculated OFF state, with the matched parameters then fixed for ON. No desired relative increase was a matching target.

First-order aspartate export is a phenomenological approximation. A bilateral, saturable aspartate/glutamate exchange law adds both membrane faces, fixed pH and voltage terms, and a fixed calcium activity multiplier. The carrier literature motivates these dependencies, but the transferred affinity scales come from different preparations and orientations (Palmieri et al., 2001; Sluse et al., 1991). The comparator is not a fitted neuronal AGC1 mechanism. Requests that require a nonpositive capacity to match a positive OFF export direction are retained as design-infeasible. Generic linear and saturable aspartate sinks were also matched to the newly calculated reference ASPNAT flux to test which behavior is shared by product-removal routes.

## 2.4. Capacity, rate conditioning and uncertainty

The reference ASPNAT capacity of 29 is retained as an effective historical model setting. Madhavarao et al. (2003) reported apparent maxima of 23 and 27 nmol h⁻¹ mg⁻¹ assay protein from separate substrate titrations in a partially purified rat-brain preparation. We converted these to 23/60 and 27/60 per minute and used them in eight separate sensitivity comparisons across four AAT/transport combinations. Equating the assay and reference-protein denominators, and assigning a single-substrate apparent maximum to the multiplicative model law, are additional assumptions. These cases do not establish a physiological correction to 29.

Rate-conditioned comparisons prescribed OFF AAT throughput and NAA synthesis while retaining the freshly calculated reference OFF product concentrations. OAA and removal parameters set the OFF throughput, and ASPNAT capacity set the requested synthesis. Both full branches were then integrated. The tissue-rate design crossed five OFF throughputs, four assumed reference-protein normalizations, three human tissue synthesis rates and three NAA-removal settings in two AAT formulations, for 360 requests. The human benchmark of 9.2 ± 3.9 nmol min⁻¹ g⁻¹ is a tissue synthesis measurement (Moreno et al., 2001), not a mitochondrial-protein normalization. An additional 72 cases used the scale of isolated-mitochondrial aspartate and NAA efflux measurements. The reported central values of 54 and 8.6 nmol min⁻¹ mg⁻¹ came from different pyruvate conditions (Patel and Clark, 1979), so this is an explicitly labeled counterfactual rather than an observed OFF/ON pair.

The deterministic suite included 4,090 requests covering reference matching, microscopic families, transport boundaries, OAA/export and OAA/acetyl-CoA grids, generic sinks, capacity variation, graded removal, rate conditioning and local sensitivity. The retained sequence of 5,000 original parameter vectors was rerun in three formulations, giving 15,000 paired calculations. Only the input vectors were recovered from the earlier design. Five dependence scenarios applied to 1,000 shared Latin-hypercube variates in two formulations supplied another 10,000 pairs. Raw imposed dependencies and rank-permuted variants were kept separate because only the latter preserve the sampled marginal distributions exactly. These are assumed dependence structures, not measured biological correlations.

The uncertainty ranges were OAA 0.05–0.5 µM, acetyl-CoA 5–50 µM, aspartate export 0.3–3 min⁻¹, alpha-ketoglutarate removal 1–4 min⁻¹, ASPNAT capacity 5–100, NAA inhibition scale 0.5–1.5 mM, CoA inhibition scale 0.2–0.8 mM, AAT Keq 5–8, AAT OAA affinity 0.03–0.1 mM and NAA removal 0.005–0.02 min⁻¹. OAA, acetyl-CoA, capacity and NAA removal were sampled logarithmically; other marginals were linear. The capacity prior excludes both low assay-transfer cases. Centered local sensitivities used ±1% and ±0.5% perturbations with native recomputation of dependent parameters.

## 2.5. OAA supply, compartment amounts and carbon accounting

The finite OAA extension replaces the OAA clamp with an amount input, reversible redox-dependent effective malate dehydrogenase (MDH), and citrate synthase (CS) competition. Malate, the NAD ratio and acetyl-CoA remain imposed boundaries. Thus, supply has a finite kinetic capacity under maintained boundary substrates; the model is not a closed preparation with a finite substrate inventory. Forty supply calibrations match only the native OFF demand. Four supply multipliers, four MDH shares and four CS settings, with the stated redox grid and redundant zero-MDH cases removed, give 160 paired conditions.

A separate six-pool model explicitly transfers NAA and aspartate between matrix and external compartments and includes external GOT1 and a phenomenological alpha-ketoglutarate return. Thirty-two configurations combine four volume ratios, four return strengths and two external NAA-clearance settings. Each has its own OFF, matrix-ASPNAT and external-ASPNAT branches, producing 64 matched comparisons. Total enzyme amount capacities remain fixed when volume changes. The shared runner restores declared concentrations after changing native compartment volume. Two additional native models reconstruct the documented historical OAA and compartment equations. They are labeled reconstructions, not recovered historical executables.

Every extension reports amount balances and signed carbon boundary fluxes. Gross ASPNAT use counts the four-carbon aspartate moiety and the two-carbon acetyl moiety separately. Net replacement demand depends on changes in competing exports and the assumed return of withdrawn carbon. Alpha-ketoglutarate removal is not an implemented return pathway to OAA. ATP or glutamate-oxidation proxies are therefore not calculated.

## 2.6. Tissue NAA and precursor-aware observation model

A distinct serial-reservoir model preserves the core matrix dynamics while adding amount-conserving transfer to an observation reservoir and subsequent clearance. It is separate from the GOT1-containing cytoplasmic model. Native simulation produced 1,215 matrix ON/OFF pairs using 135 unique OFF systems. Crossing five external residence times, five reference-protein normalizations and four external volumes yielded 121,500 fixed assumption mappings. These rows are repeated mappings of simulated conditions, not independent observations.

Native Antimony isotope states propagate prescribed precursor enrichment and passive label through the serial pools. A one-pool Antimony observation model was fit to the resulting normalized simulated enrichment curves using 229 equally spaced, equally weighted points over 19, 72 and 240 h, with the asymptotic plateau fixed at one and a scalar fitted time constant. Enrichment is normalized to its asymptote, so the fixed plateau does not mean absolute 100% carbon-13 labeling. The preparation-specific comparison uses the 19-h precursor-aware fit. Model t63 and the fitted labeling time constant are reported separately. This calculation fits one model to another; measured time-course data were not refit.

Preparation-specific benchmarks retain their source and denominator. Choi and Gruetter (2004) reported rat acetyl and aspartyl synthesis estimates of 0.7 ± 0.1 and 0.6 ± 0.1 µmol g⁻¹ h⁻¹, an 8 µmol g⁻¹ NAA pool, and labeling time constants of 14 ± 2 and 13 ± 2 h. A prescribed 1-h aspartate-precursor time constant was tested with additional 0, 0.5, 2 and 6 h inputs. Moreno et al. (2001) supplies a human rate-only benchmark. Xu et al. (2008) supplies a rat synthesis benchmark with a transferred pool assumption and a proton NAA-plus-NAAG measurement limitation; it does not supply an independent matched labeling time constant. Reported bands are descriptive study estimates, not biological acceptance thresholds. Analyst-selected ±10% and ±20% pool bands are identified separately.

## 2.7. Numerical acceptance and reproducibility

Production used native CVODE with relative tolerance 10⁻¹⁰ and a concentration absolute tolerance of 10⁻¹³ mM, converted to an explicit native amount-tolerance vector using each species volume. Numerical acceptance required finite states and rates, concentrations no lower than −10⁻¹² mM, absolute concentration derivatives no greater than 10⁻⁹ mM min⁻¹, scaled derivatives no greater than 10⁻⁷ min⁻¹, and native amount-balance consistency. All branches within a comparison share the same tested horizon. A fresh native continuation at tenfold tighter tolerances must retain the endpoint within the stated state and rate bounds. One uniform tighter retry is permitted and recorded. Physiological matrix settling uses a declared minimum horizon to resolve trace OFF pools, without changing the equations.

Selected stationary states were checked with native NLEQ2. The original early transient was checked with native Runge–Kutta 4/5, and representative reservoir and tracer trajectories were checked with native RK4 and step refinement. These checks assess specified numerical solutions; they do not prove global stability or physiological validity. Native Antimony-generated SBML for all 13 active models had zero semantic errors and reproduced the checked 20-min trajectories after reload. The sources lack complete SBML unit annotations, so unit warnings remain. The manual concentration, time, volume and reference-protein conventions are documented rather than described as fully encoded unit validation.

Absolute OFF and ON rates and their difference are primary outcomes. A percentage is reportable only for a numerically accepted pair with positive OFF AAT flux at least 1% of the freshly calculated reference OFF flux, approximately 0.001410 nmol min⁻¹ mg⁻¹. Raw ratios and reasons for unreportable values are retained. Response sign and size are never numerical acceptance criteria. The zero-export and zero-NAA-removal limits are saved as finite-time diagnostics without assigning a steady state from visual flattening.

# 3. Results

## 3.1. Reference reproduction and the role of capacity

Native execution reproduced the reference AAT increase from 0.140953 to 0.184531 nmol min⁻¹ mg⁻¹, a difference of 0.043578 and a relative increase of 30.92%. Matrix aspartate decreased from 0.140953 to 0.105370 mM, while alpha-ketoglutarate increased from 0.070476 to 0.092266 mM. ON NAA reached 7.916116 mM and synthesis was 0.079161 nmol min⁻¹ mg⁻¹. The ASPNAT flux was larger than the extra AAT flux because competing aspartate export decreased by 0.035583. Approximately 55.05% of the added sink was supplied by additional AAT throughput and 44.95% by displaced export.

The simultaneous Q/Keq decreased from 0.940706 to 0.920649. Under the stated activity convention, the conditional reaction Gibbs energy changed from −0.1576 to −0.2132 kJ mol⁻¹. Both branches remained forward-directed. Their reversal aspartate concentrations differ because their alpha-ketoglutarate pools differ. Dense early native trajectories and the independent short transient check support the initial behavior shown in Figure S1.

Substantial NAA synthesis at the reference pool is mathematically consistent with the assumed inhibition law. At 7.916 mM, the NAA inhibition factor 1/(1+NAA/0.85) is approximately 0.097, not zero. Multiplying this inhibition by the substrate terms, CoASH factor and the selected capacity still gives the reported flux. This explanation describes the equation; it does not establish the correct in vivo inhibition mechanism at that concentration.

The four OFF-matched kinetic/transport reference combinations gave relative increases from 30.876% to 30.919%. In contrast, the two transferred assay capacities gave approximately 2.52% and 2.81%, with absolute differences near 0.00355 and 0.00396 nmol min⁻¹ mg⁻¹ (Figure R1). This comparison establishes sensitivity to capacity and denominator assumptions. It cannot determine which effective capacity applies in neurons.

## 3.2. Boundary conditions, sink controls and rate conditioning

The deterministic suite yielded 4,039 accepted pairs from 4,090 requests, with 51 retained as design-infeasible. The 8,078 native branch attempts for accepted pairs completed without solver exceptions or retries.

All 2,883 OAA/export grid pairs passed numerical acceptance. Across the three formulations, absolute AAT differences ranged from 0.008958 to 0.127814 nmol min⁻¹ mg⁻¹, while relative values ranged from 2.71% to 407.55% (Figure R2). The 30% contour is a descriptive response level. It is not a physiological boundary. Larger percentages at weak export must be read with the corresponding absolute rates. The separate OAA/acetyl-CoA grid and graded perturbations preserve this distinction (Figures S2 and S3).

The generic sinks show that part of the response belongs to aspartate removal itself. Matching sink flux at the reference point does not make the three substrate-response laws identical away from that point. The microscopic-family comparison similarly distinguishes thermodynamic consistency from unique kinetic identification (Figure S6). Of 72 AGC boundary requests, 24 could not match positive OFF export with a positive bilateral capacity under the imposed electrochemical direction. These requests were retained as infeasible instead of assigning an unphysical capacity. The 16 affinity-corner comparisons were completed.

Tissue-rate conditioning accepted 333 of 360 requests. The other 27 required more NAA synthesis than native production could sustain at nonnegative aspartate. Accepted absolute differences ranged from 0.004336 to 2.153279 nmol min⁻¹ mg⁻¹. Relative values ranged from 0.0145% to 833.33%, emphasizing the dependence on both the imposed OFF throughput and the assumed tissue normalization (Figure R3). These broad ranges are sensitivity results, not physiological intervals. Parameters outside inherited sensitivity bands remain flagged, and those bands are not empirical validation ranges.

All 72 isolated-efflux-scale comparisons were accepted. Their absolute differences were 0.462105–0.793526 nmol min⁻¹ mg⁻¹ and relative increases were 0.811–1.556%. Because the experimental aspartate and NAA efflux values came from different substrate conditions, these results cannot be called a validated physiological baseline. They show how prescribing a much larger throughput scale changes the percentage interpretation.

## 3.3. Uncertainty and local sensitivity

All 25,000 uncertainty pairs were accepted without native solver exceptions or retries. For the shared 5,000-vector design, the median relative increases were 20.95%, 20.93% and 20.89% in the effective/linear, ping-pong/linear and ping-pong/bilateral formulations, respectively. Figure R4 reports the distributions of both absolute and relative effects, together with scenario exceedance fractions. Those fractions describe the selected prior and are not confidence statements about biological populations. In particular, the prior’s lower capacity bound is above both assay-transfer settings in Figure R1.

For the effective/linear formulation, the middle half of relative changes spanned 12.50–35.05%, and the corresponding absolute-change distribution had a median of 0.037184 and middle-half range of 0.023397–0.058502 nmol min⁻¹ mg⁻¹. Of the 5,000 prescribed vectors, 31.26% produced a relative increase above 30%.

The five dependence scenarios are compared separately in Figure S5. Raw correlated transforms change some sampled marginals, whereas the rank-permuted designs preserve them. Reporting both prevents a change in marginal distributions from being attributed entirely to dependence. Centered local sensitivities were stable to reducing the perturbation from ±1% to ±0.5% (Figure S4). Positive local sensitivity of an absolute difference need not imply the same sign for its percentage, because the OFF denominator can also change.

## 3.4. Finite OAA supply and compartment coupling limit generalization

All 160 finite-OAA comparisons were accepted. The absolute AAT change ranged from floating-point zero to 0.048372 nmol min⁻¹ mg⁻¹, with a maximum relative change of 35.65% (Figure R5). The zero-MDH, zero-CS fixed-input control is especially informative. At steady state, its OAA balance constrains net AAT to the supplied input, so adding ASPNAT cannot increase AAT throughput. Product removal can change pools and competing export while the supply constraint fixes the flux. The result shows why a clamped OAA model cannot establish a general increase in throughput.

The 64 conserved-compartment comparisons included both signs. Across the specified placements, return strengths, volumes and clearances, AAT differences ranged from −0.058450 to +0.046977 nmol min⁻¹ mg⁻¹, or −54.71% to +87.18% relative to each configuration’s own OFF baseline (Figure R6). Matrix placement increased AAT in all 32 tested configurations. External placement produced eight numerical zeros when alpha-ketoglutarate return was removed and 24 negative responses at the tested return multipliers of 0.1, 1 and 4. All endpoint AAT fluxes remained forward-directed; the sign change concerns the ON-minus-OFF response. Lower matrix aspartate alone is insufficient to predict that response because alpha-ketoglutarate return, external GOT1 and the simultaneous reaction quotient also change. Comparable native trajectories use a common final horizon for every branch in a selected configuration (Figure S7).

The historical extension equations were also executed as explicit native reconstructions. Their numerical results are separated from the corrected finite-supply and conserved-transfer models. Two historical groups required the uniform tighter retry after trace-negative states failed the first attempt. Their original rate floors were retained and disclosed. The corrected extension groups required no retries. The full extension set contains 194 groups, 421 branches and 227 accepted comparisons. All 40 OFF-supply matches, 21 representative trajectory checks and 16 selected native algebraic checks passed.

## 3.5. Synthesis, pool size and labeling constrain different quantities

All 1,215 physiological matrix pairs, 125 label-grid curves and 38 physical reservoir trajectories passed their declared numerical checks. The 121,500 fixed assumption mappings produced 432 acetyl and 596 aspartyl matches when source-specific synthesis and fitted-label-time bands were combined with the analyst-selected ±20% pool band. These corresponded to 108 and 149 distinct matrix conditions. The counts include repeated observation mappings and do not estimate the probability of physiological compatibility.

Exact calibration to the central rat synthesis rate and 8.0 µmol g⁻¹ pool gave 972 positive-external-residence mappings per moiety. Each set represents only four distinct native labeling curves. None of the four acetyl curves matched the reported 12–16 h fitted-time-constant band. Three of the four aspartyl curves matched the 11–15 h band, accounting for 729 of 972 mappings (Figure R7). The other 243 central-calibration cases per moiety required a nonpositive external residence time and were retained as infeasible. Agreement or disagreement depends on the specified precursor input and observation fit. A tissue pool divided by synthesis is not automatically the same observable as a fitted labeling time constant in a serial model.

The human benchmark provided 11,880 rate-compatible mappings representing 594 matrix conditions, with no matched human pool or labeling constraint imposed. The Xu comparison was treated as rate-plus-transferred-pool mapping without a matched labeling-time observation. Its unavailable time-constant test is reported as not applicable, not as zero successful validation. These analyses leave tissue normalization and matrix versus extra-matrix NAA concentrations unidentified. Calibration to dependent estimates from one experiment does not supply independent validation.

## 3.6. Carbon withdrawal replaces energetic proxies

ASPNAT synthesis at the original reference moves 0.316645 nmol carbon atoms min⁻¹ mg⁻¹ through the four-carbon aspartate moiety and 0.158322 through the two-carbon acetyl moiety. These gross flows are distinct from additional AAT throughput and from the signed change in boundary replacement demand (Figure S8). The amount-conserving models cancel internal transfer terms exactly when compartments are summed. The explicit carbon ledgers close to the stated numerical tolerance.

No model here resolves the oxidation of removed alpha-ketoglutarate back to OAA, respiratory coupling or ATP synthesis. Consequently, carbon accounting cannot be converted into a net energetic advantage. AAT and ASPNAT rates are reported without transformed ATP axes. Conclusions about a low energetic cost, enhanced glutamate oxidation or a benefit near CS saturation require a larger model and matched experimental constraints.

# 4. Discussion

## 4.1. What the reduced node establishes

The native calculations support a limited mechanistic statement. Under the original clamped boundaries and selected capacities, consuming matrix aspartate shifts the simultaneous AAT reaction quotient and increases net forward AAT throughput. The mass-balance identity explains why the effect is shared by other aspartate sinks and why increased AAT supplies only part of the NAA synthesis flux. The thermodynamic representation adds a state-dependent measure of direction and displacement from equilibrium. It does not turn an assumed irreversible sink into evidence for a unique physiological role of NAA.

Similarity of OFF-matched reference responses across the tested kinetic formulations is a useful local structural check. It does not identify the underlying enzyme mechanism or prove robustness to all substrate, inhibitor and transport regimes. The complete ping-pong derivation is needed because a first-power Haldane relation in an effective law and a squared relation in a mechanistic apparent-constant law refer to different equations. Likewise, the bilateral carrier uses a correct declared electrochemical sign while retaining assumed boundary conditions and transferred affinities. Its infeasible OFF matches are informative limitations of the requested scenarios, not numerical failures to be hidden.

## 4.2. Physiological magnitude remains unresolved

The largest uncertainty is not whether the reference number can be reproduced. It is which quantities and normalizations belong to a particular biological preparation. The 29-per-minute ASPNAT setting is much larger than the hourly partially purified assay capacities used in the separate transfer test, but the protein denominators and apparent saturation measurements differ. We therefore do not diagnose a historical unit error solely from that numerical difference. Nor do we relabel an assumed conversion as measured neuronal capacity. A useful physiological calibration requires preparation-matched enzyme capacity, net flux and compartment amounts.

The original NAA pool of about 7.9 mM is an internal model concentration. A whole-tissue NAA amount cannot validate it without matrix volume and cellular compartment fractions. The serial-reservoir comparisons make this missing mapping explicit. Their acetyl-label disagreement after central rate/pool calibration also shows that matching a pool and a synthesis estimate does not ensure an appropriate labeling curve. Conversely, the aspartyl matches depend on a prescribed precursor response and repeated mappings. Neither outcome establishes the true distribution of NAA among compartments.

## 4.3. Supply and topology determine what can be inferred

Finite OAA supply provides a direct counterexample to a universal throughput increase. When the input and competing OAA demands fix AAT flux, an extra product sink changes allocation rather than creating supply. The CS and redox-dependent MDH scenarios broaden this test while retaining external substrate maintenance. They do not establish a closed mitochondrial steady state or the energetic cost of holding those boundaries fixed.

Compartment comparisons also change the available inference. Equal total enzyme amount, explicit volumes and conserved NAA transfer allow a transparent placement comparison. External synthesis can lower matrix aspartate while alpha-ketoglutarate feedback moves net AAT in the opposite direction. The result is a property of the specified coupling, not evidence that NAT8L normally changes location or that a particular disease follows this route. Matrix localization remains an experimental premise requiring independent evidence. The model external compartment must also remain distinct from the tissue observation reservoir, which serves a different purpose.

Citrate synthase consumes OAA and acetyl-CoA to form citrate; it is not an aspartate-clearing enzyme. ATP citrate lyase cleaves cytosolic citrate to acetyl-CoA and OAA; it does not directly consume matrix acetyl-CoA in the way an ASPNAT matrix reaction does. These distinctions matter when interpreting carbon transfer. Both the aspartyl C4 and acetyl C2 components of NAA must be counted. Whether either returns to the relevant compartment, and at what energetic cost, is outside the present explicit pathways.

## 4.4. Testable predictions and limits

The reference model predicts that acute loss of ASPNAT, with all other boundaries fixed, raises matrix aspartate and competing first-order aspartate export while reducing net AAT throughput and its alpha-ketoglutarate product pool. This is a paired conditional prediction. It is not a chronic knockout phenotype, and zero “relief” when ASPNAT is absent simply reflects identical model branches. Under export restriction, accumulating aspartate raises reverse mass-action pressure. A larger relative ON/OFF difference does not by itself imply a larger absolute benefit.

A suitable experimental test would combine acute perturbation and rescue with compartment-resolved aspartate, alpha-ketoglutarate, OAA and NAA measurements under controlled substrate and carrier conditions. Flux analysis must distinguish net AAT conversion from isotope exchange. Tests of the localization premise require endogenous protein evidence with compartment controls. Tests of a physiological energetic consequence require oxygen consumption, ATP-linked flux and explicit carbon replacement, interpreted in an integrated model rather than inferred from the present node alone.

Effective NAA removal remains a phenomenological parameter. Changing it from 0.01 to 0.004 min⁻¹ leaves 40% of the reference activity, a 60% reduction. That arithmetic is not a calibration of ASPA deficiency, an identified NAA transporter or a neuronal disease state. We do not identify a simulated high pool with a specific clinical tissue concentration. The model does not address chronic compensation, neuron–oligodendrocyte exchange, whole-cell ATP balance or evolutionary conservation of ASPNAT.

# 5. Conclusions

Executing the submitted reaction specification and explicit extensions through Antimony/Tellurium reproduces the reference response while defining its limits. The effect is conditional on capacity, throughput normalization, OAA supply, competing aspartate removal and compartment feedback. Absolute fluxes, matched baselines, amount balances and precursor-aware observation models expose limitations that a single relative “relief” value cannot resolve. The work provides reproducible tests of the stated networks and a set of experimentally distinguishable assumptions. It does not establish an in vivo effect size or a net energetic benefit of NAA synthesis.

# Author contributions

NP, JRM, BSS and AMN conceived the study. NP developed the computational model and performed the simulations. NP, JRM, BSS and AMN interpreted the results and wrote or edited the manuscript. AMN and BSS provided funding. This contribution statement is retained from the submitted manuscript; approval of this revised draft remains for the authors.

# Funding

This work was supported by NIH R61NS136652 to BSS and APG-70-13835 to AMN.

# Data and code availability

The accompanying Supplementary Code contains the native Antimony sources, native-generated SBML, simulation and qualification drivers, fixed inputs, version records and a portable launcher. It contains simulation code only. The numerical results and figure source tables identify the accepted native run associated with each figure. Plotting code and figure assets are supplied separately with the reporting material. The exact submitted core listing and its formatting-only normalization are preserved. Historical reconstructions, failed qualification attempts and interrupted service executions are identified separately from accepted production. No public repository accession or DOI is claimed; public deposition remains to be completed before journal submission.

# Disclaimer

The opinions and assertions expressed herein are those of the authors and do not necessarily reflect the official policy or position of the Uniformed Services University or the Department of Defense.

# References

Ariyannur, P.S., Madhavarao, C.N., Namboodiri, A.M. (2008). N-acetylaspartate synthesis in the brain. Mitochondria vs. microsomes. Brain Research 1227, 34–41.

Ariyannur, P.S., Moffett, J.R., Manickam, P., Pattabiraman, N., Arun, P., Nitta, A., et al. (2010). Methamphetamine-induced neuronal protein NAT8L is the NAA biosynthetic enzyme. Implications for specialized acetyl coenzyme A metabolism in the CNS. Brain Research 1335, 1–13.

Arun, P., Moffett, J.R., Namboodiri, A.M. (2009). Evidence for mitochondrial and cytoplasmic N-acetylaspartate synthesis in SH-SY5Y neuroblastoma cells. Neurochemistry International 55, 219–225.

Aubert, A., Costalat, R. (2005). Interaction between astrocytes and neurons studied using a mathematical model of compartmentalized energy metabolism. Journal of Cerebral Blood Flow and Metabolism 25, 1476–1490. https://doi.org/10.1038/sj.jcbfm.9600144

Berndt, N., Kann, O., Holzhütter, H.G. (2015). Physiology-based kinetic modeling of neuronal energy metabolism unravels the molecular basis of NAD(P)H fluorescence transients. Journal of Cerebral Blood Flow and Metabolism 35, 1494–1506. https://doi.org/10.1038/jcbfm.2015.70

Choi, I.Y., Gruetter, R. (2004). Dynamic or inert metabolism? Turnover of N-acetyl aspartate and glutathione from D-[1-13C]glucose in the rat brain in vivo. Journal of Neurochemistry 91, 778–787. https://doi.org/10.1111/j.1471-4159.2004.02716.x

D'Adamo, A.F., Jr., Gidez, L.I., Yatsu, F.M. (1968). Acetyl transport mechanisms. Involvement of N-acetyl aspartic acid in de novo fatty acid biosynthesis in the developing rat brain. Experimental Brain Research 5, 267–273.

D'Adamo, A.F., Jr., Yatsu, F.M. (1966). Acetate metabolism in the nervous system. N-acetyl-L-aspartic acid and the biosynthesis of brain lipids. Journal of Neurochemistry 13, 961–965.

Kimmich, G.A., Roussie, J.A., Randles, J. (2002). Aspartate aminotransferase isotope exchange reactions. Implications for glutamate/glutamine shuttle hypothesis. American Journal of Physiology Cell Physiology 282, C1404–C1413. https://doi.org/10.1152/ajpcell.00487.2001

Lu, Z.H., Chakraborty, G., Ledeen, R.W., Yahya, D., Wu, G. (2004). N-Acetylaspartate synthase is bimodally expressed in microsomes and mitochondria of brain. Molecular Brain Research 122, 71–78. https://doi.org/10.1016/j.molbrainres.2003.12.002

Madhavarao, C.N., Chinopoulos, C., Chandrasekaran, K., Namboodiri, M.A.A. (2003). Characterization of the N-acetylaspartate biosynthetic enzyme from rat brain. Journal of Neurochemistry 86, 824–835. https://doi.org/10.1046/j.1471-4159.2003.01905.x

Medley, J.K., Choi, K., König, M., Smith, L., Gu, S., Hellerstein, J., Sealfon, S.C., Sauro, H.M. (2018). Tellurium notebooks: An environment for reproducible dynamical modeling in systems biology. PLoS Computational Biology 14, e1006220. https://doi.org/10.1371/journal.pcbi.1006220

Moreno, A., Ross, B.D., Blüml, S. (2001). Direct determination of the N-acetyl-L-aspartate synthesis rate in the human brain by 13C MRS and [1-13C]glucose infusion. Journal of Neurochemistry 77, 347–350. https://doi.org/10.1046/j.1471-4159.2001.t01-1-00282.x

Palmieri, L., Pardo, B., Lasorsa, F.M., del Arco, A., Kobayashi, K., Iijima, M., et al. (2001). Citrin and aralar1 are Ca2+-stimulated aspartate/glutamate transporters in mitochondria. EMBO Journal 20, 5060–5069. https://doi.org/10.1093/emboj/20.18.5060

Patel, T.B., Clark, J.B. (1979). Synthesis of N-acetyl-L-aspartate by rat brain mitochondria and its involvement in mitochondrial/cytosolic carbon transport. Biochemical Journal 184, 539–546. https://doi.org/10.1042/bj1840539

Sluse, F.E., Evens, A., Dierks, T., Duyckaerts, C., Sluse-Goffart, C.M., Krämer, R. (1991). Kinetic study of the aspartate/glutamate carrier in intact rat heart mitochondria and comparison with a reconstituted system. Biochimica et Biophysica Acta 1058, 329–338. https://doi.org/10.1016/S0005-2728(05)80128-8

Smith, L.P., Bergmann, F.T., Chandran, D., Sauro, H.M. (2009). Antimony: a modular model definition language. Bioinformatics 25, 2452–2454. https://doi.org/10.1093/bioinformatics/btp401

Tahay, G., Wiame, E., Tyteca, D., Courtoy, P.J., Van Schaftingen, E. (2012). Determinants of the enzymatic activity and the subcellular localization of aspartate N-acetyltransferase. Biochemical Journal 441, 105–112. https://doi.org/10.1042/BJ20111179

Wiame, E., Tyteca, D., Pierrot, N., Collard, F., Amyere, M., Noel, G., et al. (2010). Molecular identification of aspartate N-acetyltransferase and its mutation in hypoacetylaspartia. Biochemical Journal 425, 127–136. https://doi.org/10.1042/BJ20091024

Wu, F., Yang, F., Vinnakota, K.C., Beard, D.A. (2007). Computer modeling of mitochondrial tricarboxylic acid cycle, oxidative phosphorylation, metabolite transport, and electrophysiology. Journal of Biological Chemistry 282, 24525–24537. https://doi.org/10.1074/jbc.M701024200

Xu, S., Yang, J., Shen, J. (2008). Measuring N-acetyl aspartate synthesis in vivo using proton magnetic resonance spectroscopy. Journal of Neuroscience Methods 172, 8–12. https://doi.org/10.1016/j.jneumeth.2008.04.001




# Figures

## Figure R1. Capacity transfer changes the size of the reference response

![Figure R1. Capacity transfer changes the size of the reference response](../figures/R1.png)

Each point is a deterministic native Antimony comparison, not a biological replicate. Four AAT/transport formulations share the freshly calculated OFF flux of 0.140953 nmol min−1 mg−1 reference protein. The reference capacity is 29. The two lower capacities are 23/60 and 27/60, converted from separate apparent hourly maxima in partially purified rat-brain assay protein (Madhavarao et al., 2003). Assigning those values to the reference-protein denominator and to a multiplicative two-substrate law are additional sensitivity assumptions. The cases do not identify a neuronal Vmax. Panels A and B show the absolute and relative changes. The four formulations give nearly overlapping points; their separate values are retained in the source table. The original uncertainty prior of 5–100 excludes both lower cases.

## Figure R2. OAA supply assumptions and export setting determine the response

![Figure R2. OAA supply assumptions and export setting determine the response](../figures/R2.png)

The 31 × 31 grids span clamped OAA from 0.01 to 10 µM and a reference first-order export setting from 0.05 to 5 min−1. Each of three formulations is matched only at its own freshly calculated OFF state. For the bilateral exchanger, the horizontal coordinate is the reference setting used to match OFF export, not a first-order coefficient in the bilateral law. The top row shows absolute AAT ON-minus-OFF differences on a shared scale. The bottom row shows relative differences on a shared logarithmic color scale. White contours mark 30%; circles mark the original reference coordinates. All 2,883 pairs pass the numerical gate and the prespecified denominator criterion. These maps describe assumed boundary conditions, not measured physiological distributions.

## Figure R3. Rate conditioning separates throughput from percentage change

![Figure R3. Rate conditioning separates throughput from percentage change](../figures/R3.png)

Panels A and B summarize 333 accepted conditions out of 360 prescribed tissue-rate mappings. Points show medians and vertical segments show the full deterministic scenario range, not confidence intervals. OFF AAT throughput, assumed reference protein per gram of tissue (3, 10, 30 or 100 mg g−1), tissue NAA synthesis (5.3, 9.2 or 13.1 nmol min−1 g−1) and effective NAA removal (0.001, 0.01 or 0.1 min−1) define the design. The 27 infeasible requests exceed native production at nonnegative Asp and are retained in the source table. ON-minus-OFF change is not a fitting target. Panel C shows the central isolated-efflux-scale case with OFF throughput 54 and NAA synthesis 8.6 nmol min−1 mg−1 over four removal settings. Those two reported efflux values were measured under different pyruvate conditions; this panel is an assay-scale counterfactual, not an observed OFF/ON experiment or a measurement of net GOT2. All fluxes use the explicitly assumed reference-protein normalization.

## Figure R4. Distributions across the original independent parameter design

![Figure R4. Distributions across the original independent parameter design](../figures/R4.png)

The same 5,000 frozen ten-parameter vectors are evaluated in three formulations. These are 15,000 paired native Antimony calculations. A shows cumulative distributions of the shared OFF throughput and the formulation-specific ON throughput. B shows the absolute ON-minus-OFF AAT change. C shows the relative change with a logarithmic horizontal scale so that the complete range is retained. D shows the percentage of parameter vectors exceeding prespecified relative-response thresholds. All 5,000 pairs in each formulation passed the same numerical and continuation criteria. The sampled ASPNAT capacity prior is 5 to 100 under the stated effective matrix-volume convention. It excludes the separate low assay-transfer capacity cases of 23/60 and 27/60. The vectors are modeled scenarios, not biological replicates or experimental confidence intervals. Absolute rates are nmol/min/mg reference protein under the assumed 1 microlitre/mg matrix-volume convention. No empirical neuronal protein-to-tissue conversion is implied.

## Figure R5. Finite OAA supply changes the conditional AAT response

![Figure R5. Finite OAA supply changes the conditional AAT response](../figures/R5.png)

(A) Paired AAT amount fluxes and (C) OAA concentrations for CS multiplier 1, calibrated MDH demand share 0.25 and NAD+/NADH 300. Each supply multiplier has its own OFF state. Calibration at supply multiplier 1 uses a newly executed canonical OFF state. Supply parameters are frozen between OFF and ON. (B) All 160 finite-OAA comparisons. Colors identify MDH share. Small horizontal offsets separate scenarios and have no quantitative meaning. Black-edged diamonds mark the four zero-MDH, zero-CS fixed-input controls. (D) The selected slice partitions the AAT increment into additional MDH supply and reduced CS consumption. The constant OAA input is unchanged within every pair. All 320 branches passed the native residual, volume-aware amount balance and continuation criteria. There are 156 positive increments and four numerical zeros under a declared 1e-9 nmol/min/mg zero band. The finite supply design does not establish a physiological redox state or a neuronal flux magnitude. Amount flux units use mg of the common reference protein.

## Figure R6. The placement effect depends on the modeled alpha-KG return

![Figure R6. The placement effect depends on the modeled alpha-KG return](../figures/R6.png)

(A) Absolute matrix AAT fluxes for OFF, matrix ASPNAT and external ASPNAT at external/matrix volume ratio 5 and external NAA clearance 0.005/min. Each return setting has its own common OFF state. (B) All 64 matched comparisons from 32 configurations. Matrix placement increases AAT flux in all 32 tested configurations. External placement gives eight numerical zeros when alpha-KG return is removed and 24 negative responses at tested return multipliers 0.1, 1 and 4. A negative response denotes lower forward AAT flux, not reversal of the AAT reaction. (C) External-placement effects across volume ratios at return multiplier 1, with two specified clearance coefficients. Total enzyme amount capacities and amount conductances are fixed across volume changes. (D) Matrix Asp and alpha-KG at return multiplier 1 for the setting in panel A. Lower Asp alone does not determine the direction of the AAT response. All 96 branches passed the native acceptance and shared-horizon criteria. The external compartment is the specified cytoplasmic reaction model. It is not the tissue observation reservoir. Amount flux units use the common reference-protein denominator.

## Figure R7. Central rate and pool constraints on modeled NAA labeling

![Figure R7. Central rate and pool constraints on modeled NAA labeling](../figures/R7.png)

The two panels use the central acetyl (A, 0.70 µmol/g/h) and aspartyl (B, 0.60 µmol/g/h) synthesis estimates and the 8.0 µmol/g pool used in the Choi and Gruetter rat-brain kinetic analysis. For each matrix residence time, external residence is determined by the calibrated total pool/production ratio. Points summarize four distinct native two-reservoir labeling curves per moiety. Each curve represents 243 parameter mappings, giving 972 positive-external-residence mappings per panel. Lines connect the ordered residence-time settings. A separate native one-pool observation model was fit to each native two-pool curve over 0–19 h using 229 equally spaced points, equal weights and a fixed normalized plateau. The assumed precursor input is a step for the acetyl comparison and a first-order 1 h input for the aspartyl comparison. Enrichment is normalized to its asymptote, not to absolute 100% carbon-13 labeling. The plotted fitted time constant is distinct from the two-pool time to 63.2% labeling. No measured time-course points were fitted or plotted. Olive bands show the reported descriptive fitted-time-constant intervals, 14 ± 2 h for acetyl and 13 ± 2 h for aspartyl labeling. Dashed lines show the reported central values. Zero of four distinct acetyl timing curves and three of four aspartyl curves fall inside these bands, corresponding to 0/972 and 729/972 mappings. The additional 243 cases per moiety have a 16.67 h matrix residence and require nonpositive external residence under the central rate/pool calibration. They remain recorded as incompatible and have no valid curve to plot here. Broader rate/pool sensitivity bands admit additional conditional mappings in the full analysis. The source rate, pool and labeling estimates are dependent results from one experiment. This figure is a model-to-model observation comparison under stated precursor and compartment assumptions, not independent physiological validation. The human benchmark is rate-only, and the separate Xu rat preparation has no matched fitted-tau constraint in this comparison. Their observation status is documented in the accompanying source table.
