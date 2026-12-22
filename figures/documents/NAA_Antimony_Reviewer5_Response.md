# Response to Reviewer 5

## 1. Mass balance and structural origin of the result

**ISSUE**

The additional irreversible aspartate sink may make the direction of the response a consequence of the chosen topology rather than an independent biological finding.

**RESPONSE**

We agree that adding an irreversible aspartate sink can make part of the response a consequence of the selected topology. The revised Methods explicitly derives ΔJ_AAT = J_ASPNAT + ΔJ_export for the core steady state. In the newly executed native reference, synthesis is 0.079161 nmol min⁻¹ mg⁻¹ while extra AAT is 0.043578 and export falls by 0.035583. Thus approximately 55.05% of synthesis is supplied by added AAT and 44.95% by displaced export. Native generic linear and saturable sink controls distinguish this shared product-removal behavior from the specific ASPNAT law. The Introduction, Results 3.1–3.2 and Discussion 4.1 now describe a conditional network effect, without claiming an independently established physiological function. See Figure S6 and Supplementary Sections S4–S5.

## 2. Added value of the thermodynamic interpretation

**ISSUE**

Separate sink flux from AAT displacement from equilibrium and explain what the thermodynamic framing contributes.

**RESPONSE**

The revised analysis reports simultaneous Q/Keq, net AAT, ASPNAT and competing export separately. In the native reference, Q/Keq changes from 0.940706 to 0.920649 and conditional RT ln(Q/Keq) changes from −0.1576 to −0.2132 kJ mol⁻¹ under the stated concentration-as-activity convention. These quantities describe reaction direction and displacement from equilibrium. They do not measure an ATP benefit or uniquely identify NAA synthesis as the source of a generic sink response. The aspartate reversal concentration is calculated from the concurrent alpha-ketoglutarate pool rather than held at a common value. The added value and its limit are stated in Methods 2.2, Results 3.1 and Discussion 4.1. Figure S1 and Table S3 supply the new native evidence.

## 3. Physiological scale and normalization

**ISSUE**

Justify AAT and ASPNAT capacities against measurements and reconcile mitochondrial-protein, tissue and concentration units.

**RESPONSE**

We replaced the blanket physiological interpretation with an explicit parameter-status and unit audit. Table 1 identifies the effective AAT capacity, transferred affinities, assumed boundaries, selected ASPNAT capacity and reference volume. A numerical equality between mM min⁻¹ and nmol min⁻¹ mg⁻¹ follows only from the stated 1 µL mg⁻¹ reference-volume convention. It does not identify assay protein, mitochondrial protein or a protein-to-tissue conversion. Separate native sensitivity cases use 23/60 and 27/60 from the hourly partially purified rat-brain assay maxima, with the denominator and multiplicative-law transfer assumptions disclosed. These give approximately 2.52–2.81% at the matched reference. Tissue synthesis, isolated efflux and enzyme capacity are kept as different estimands. Methods 2.2–2.4, Figure R1 and Supplementary Table S4 document the distinction. Physiological normalization remains unidentified.

## 4. Additional baseline simulations constrained by measured rates

**ISSUE**

Rerun with physiologically defensible AAT throughput and NAA synthesis, and report absolute changes even if relative relief becomes small.

**RESPONSE**

We completed native rate-conditioned simulations and reported absolute changes. Of 360 tissue-rate requests, 333 are feasible and numerically accepted; 27 exceed native production at nonnegative Asp. The design prescribes OFF throughput and NAA synthesis, then integrates both branches. The response itself is not fitted. Accepted differences span 0.004336–2.153279 nmol min⁻¹ mg⁻¹ across the broad assumed normalizations and throughputs. A separate 72-case isolated-efflux-scale comparison gives 0.462105–0.793526 and approximately 0.811–1.556%. The central reported aspartate and NAA effluxes came from different pyruvate conditions, so that comparison is labeled an assay-scale counterfactual. Figure R3 shows both absolute and relative consequences. The revision does not call these scenarios a validated neuronal baseline, because matched net GOT2 flux and protein normalization are unavailable. See Methods 2.4 and Results 3.2.

## 5. NAA compartment, clearance and turnover

**ISSUE**

The approximately 7.9 mM pool, rapid accumulation and slow measured brain turnover require a consistent compartmental explanation.

**RESPONSE**

We added a native amount-conserving matrix-to-external NAA reservoir, passive isotope states and a separate precursor-aware observation model. Matrix concentration, tissue amount, residence time, t63 and fitted labeling time constant are distinguished. The full design includes 1,215 matrix pairs, 121,500 assumption mappings and 125 unique label-grid settings. Central rat rate/pool calibration yields four unique timing curves per moiety, represented by 972 positive-residence mappings. No acetyl curve matches the reported 12–16 h band; three aspartyl curves match 11–15 h. The remaining 243 central cases per moiety require nonpositive external residence. Figure R7 displays distinct curves rather than repeated mappings. These results constrain the specified observation model but leave compartment NAA and normalization unresolved. See Methods 2.6, Results 3.5 and Supplementary Sections S7–S8.

## 6. ASPNAT inhibition at high NAA

**ISSUE**

Explain substantial synthesis at approximately 7.9 mM NAA when the stated NAA IC50 is 0.85 mM.

**RESPONSE**

The revised text evaluates the actual inhibition factor instead of treating IC50 as a shutdown threshold. At native reference NAA of 7.916 mM, 1/(1+NAA/0.85) is approximately 0.097. The original capacity of 29, substrate terms and CoASH factor still yield synthesis of 0.079161 nmol min⁻¹ mg⁻¹. This is mathematically consistent with the assumed multiplicative empirical law. It does not establish that this law describes neuronal inhibition at high NAA. Madhavarao et al. (2003), Figure 8 and Table 1b, is cited for the reported inhibition scales, and the distinction between IC50 and a mechanistic binding constant is explicit. The low-capacity transfer comparisons show how strongly the flux changes when capacity changes. See Results 3.1, Figure R1 and Supplementary Table S4.

## 7. Carbon withdrawal and the energetic cost of NAA synthesis

**ISSUE**

Account for the OAA-derived four-carbon moiety as well as acetyl-CoA, and assess the implications for anaplerosis and the claim of low cost.

**RESPONSE**

We removed the low-cost energetic interpretation and replaced the ATP proxies with explicit amount and carbon ledgers. NAA synthesis carries both the C4 aspartate moiety and the C2 acetyl moiety. At the native reference their gross carbon-atom rates are 0.316645 and 0.158322 nmol min⁻¹ mg⁻¹, respectively. These are not the incremental AAT requirement because competing export also changes. Figure S8 separates gross synthesis-associated flow from the signed change in explicit boundary demand and any conditional return assumption. Intercompartment transfers cancel in the total amount ledger. Alpha-ketoglutarate removal is not an implemented return to OAA, so the model does not calculate replacement anaplerosis, full TCA cycling or net ATP. Results 3.6, Discussion 4.3 and Supplementary Section S6 state these limits.

## 8. OAA supply and competition with citrate synthase

**ISSUE**

The clamped OAA pool supplies substrate indefinitely and prevents competition with citrate synthase from affecting AAT.

**RESPONSE**

We implemented and executed an explicit Antimony finite-OAA extension. OAA becomes dynamic and receives a finite input plus reversible redox-dependent effective MDH supply, with citrate synthase competing for OAA. Supply capacities are matched only to the newly simulated OFF demand and then fixed for ON. The 160-pair design varies supply, MDH share, CS capacity and redox boundaries. All pairs passed numerical acceptance. Changes range from floating-point zero to 0.048372 nmol min⁻¹ mg⁻¹. The zero-MDH, zero-CS fixed-input control forces steady AAT to equal supply and eliminates extra throughput despite the added product sink. Figure R5 makes this counterexample explicit. Maintained malate/redox/acetyl-CoA boundaries mean this is finite kinetic supply, not a closed finite-substrate preparation. See Methods 2.5 and Results 3.4.

## 9. Dynamic OAA fluxes and numerical acceptance

**ISSUE**

Explain the subphysiological dynamic-OAA result, stiff-solver fallback, rejected runs and acceptance criteria.

**RESPONSE**

The historical dynamic-OAA equations were reconstructed explicitly in Antimony and kept separate from the new redox-dependent supply model. Their unusual equilibrium scale is explained from the full historical MDH expression, including its affinity factors; its named coefficient is not silently reinterpreted as the new transformed equilibrium constant. All production uses native CVODE with common horizons, residual and amount-balance gates, trace-negative allowance and tighter continuation. A uniform tighter retry is recorded rather than an undocumented fallback. One historical OAA first attempt failed the nonnegative gate because its preserved rate floor generated a tiny long-time negative NAA trace; the tighter retry passed. Failed source/API qualification and interrupted service runs remain distinct from biological scenarios. Supplementary Sections S3 and S6 give the exact criteria and chronology. No sign-based filtering is used.

## 10. Two-compartment model specification

**ISSUE**

Fully describe the model underlying Figure 9, including exchanges, volumes, initial conditions and its relationship to the core model.

**RESPONSE**

The revised six-pool model is fully specified in native Antimony and Supplementary Section S6. It contains matrix and external Asp, alpha-ketoglutarate and NAA, fixed local substrate boundaries, external GOT1, aspartate exchange/removal, explicit conserved matrix-to-external NAA transfer, external clearance and a phenomenological alpha-ketoglutarate return. Matrix initial pools retain 0.05, 0.05 and 0.01 mM; external pools begin at 1.5, 0.05 and 3.5 mM. Thirty-two configurations vary external-to-matrix volume, return strength and clearance, with OFF, matrix and external ASPNAT in each. Total enzyme amount capacities remain fixed when volumes change. The native reaction engine handles amount-to-concentration conversion. Figures R6 and S7 use each configuration’s own OFF baseline and common horizon. Historical nonconserving NAA loss is a separately labeled reconstruction.

## 11. Lower matrix aspartate with lower AAT flux

**ISSUE**

Explain why extra-mitochondrial ASPNAT lowers matrix aspartate but reduces AAT throughput.

**RESPONSE**

We now explain the sign using both AAT products and explicit coupling. A lower matrix Asp concentration alone cannot determine net AAT because alpha-ketoglutarate changes simultaneously and contributes to the reverse mass-action term. External GOT1 and the prescribed alpha-ketoglutarate return can therefore reverse the matrix flux response. Native controls vary return from zero through stronger coupling and preserve equal total ASPNAT capacity in each placement. Across the corrected compartment grid, AAT changes span −0.058450 to +0.046977 nmol min⁻¹ mg⁻¹ relative to each own OFF baseline. Figure R6 reports the signed absolute difference, and Figure S7 supplies comparable trajectories. This mechanism is specific to the declared phenomenological coupling, not evidence that matrix Asp alone predicts GOT2 in cells or that NAT8L relocalizes in disease. See Results 3.4 and Discussion 4.3.

## 12. Figure 9 baseline and textual inconsistencies

**ISSUE**

Reconcile 53.3% versus 30.9%, the cytoplasmic-aspartate statement, the panel citation and the identity of the flux reduced by 17.8%.

**RESPONSE**

The old 53.3% and 30.9% values arose in different model configurations and cannot share an unnamed baseline. The revised manuscript retains the newly reproduced 30.917% core result and reports every compartment comparison against its own native OFF state. The historical six-pool equations are explicitly reconstructed, while the new conserved-transfer/volume model is reported separately. AAT, external GOT1, aspartate export and ASPNAT are named individually in the tables and captions, so a percentage reduction is not assigned to an ambiguous flux. Cytoplasmic-aspartate claims and panel references have been rewritten from the new paired records. Figure R6 and the source tables replace the prior Figure 9 summary; Figure S7 supplies trajectories. No old 17.8% statement is carried forward as a universal consequence of extra-mitochondrial ASPNAT.

## 13. Figure 9 time courses and convergence

**ISSUE**

Explain the 2000 versus 4000 min endpoints and demonstrate convergence for every branch.

**RESPONSE**

We removed comparisons that rely on unequal plotted endpoints. All branches in a configuration advance through the same native horizon sequence, and a fresh tenfold-tighter continuation must preserve their states and rates. The final accepted endpoint is common to OFF, matrix and external branches. Representative plotting trajectories use that same configuration, declared initial state and final common horizon. All 21 extension trajectory comparisons and 16 selected corrected-model NLEQ2 checks passed. Native endpoint time is checked explicitly. Earlier 2,000-versus-4,000-min plotting choices are not used as evidence of convergence. Figures R6 and S7, the per-branch residual fields and Supplementary Sections S3/S6 provide the replacement evidence. A stationary algebraic match is described as a numerical check, without claiming global dynamical stability.

## 14. AGC1 restriction and ASPNAT loss

**ISSUE**

Correct the direction of aspartate mass action, the interpretation of higher relative relief with AGC1 restriction, and the zero-relief result under ASPNAT loss.

**RESPONSE**

The direction of the aspartate mass-action effect is corrected. Restricting export allows Asp to accumulate and raises the reverse reaction pressure at fixed other concentrations; it does not itself pull AAT forward. A larger relative ON/OFF increase under restricted export can reflect a smaller OFF denominator, so Figure S3 reports both absolute branches and a logarithmic, denominator-qualified percentage. ASPNAT loss is defined as capacity zero. Under the same remaining parameters, the nominal ON and OFF systems then coincide, making the computed difference zero by construction. That equality is not a demonstration of no biological consequence of enzyme loss. The model’s conditional loss prediction is increased matrix Asp/export and decreased net AAT relative to the reference ON state. See Discussion 4.4 and Supplementary Sections S4–S5.

## 15. Effective NAA clearance and ASPA deficiency

**ISSUE**

Reconcile inconsistent reduction factors, unidentified export, neuronal ASPA interpretation, Canavan disease and the 13.7 mM comparison.

**RESPONSE**

The revised text calls the coefficient effective NAA removal from the modeled matrix. In the serial reservoir it becomes an explicitly declared transfer, and external clearance is a separate parameter. Neither is identified with neuronal ASPA activity or an established mitochondrial NAA transporter. The arithmetic is stated consistently: 0.01 to 0.004 min⁻¹ leaves 40% of reference, a 60% reduction. Graded removal replaces categorical disease interpretation. Zero external clearance is a finite-horizon accumulation case, not an assigned finite steady state. We removed the identification of a model high-NAA pool with a specific 13.7 mM clinical comparison and do not call these runs a Canavan disease model. See Figure S3, Methods 2.5–2.6, Discussion 4.4 and Supplementary Section S7.

## 16. Large ratios at small denominators

**ISSUE**

Prevent 400–600% relief values from dominating interpretation when the ASPNAT-off flux approaches zero.

**RESPONSE**

Absolute AAT OFF, ON and signed difference are now the primary outcomes. Percentages are reportable only after numerical acceptance and when positive OFF AAT is at least 1% of the newly calculated reference OFF rate, approximately 0.001410 nmol min⁻¹ mg⁻¹. No constant is added to the denominator. Raw ratios, threshold, eligibility and omission reason remain in the output tables. Figure R2 places absolute maps above relative maps; Figure R3 compares imposed throughput with both absolute and relative response; Figure S3 uses a logarithmic export-response axis. A large remaining percentage is explicitly a scenario ratio, not a large physiological benefit. This reporting convention is not a biological significance threshold. See Methods 2.7 and Results 3.2.

## 17. AAT mechanism and the Haldane relation

**ISSUE**

Verify the complete rate law and whether the capacity ratio appears to the first or second power for a ping-pong mechanism.

**RESPONSE**

We derived and implemented the complete reversible two-half-reaction ping-pong comparator in native Antimony. For the stated true apparent constants, detailed balance gives Keq = (Vf/Vr)² KpKq/(KaKb). The original product-denominator equation instead has an internally consistent first-power capacity relation and is now labeled an effective law. Replacing only Vr in that original equation would change its equilibrium incorrectly; the full comparator law and relation were replaced together. Nine positive microscopic realizations expose remaining nonidentifiability. The qualification includes limiting rates, equilibrium/reversal, recovery of apparent constants and 270 independent stationary linear-system comparisons, within 458 passed kinetic checks. Native OFF matching does not fit an ON percentage. Supplementary Section S5 gives the complete derivation, with Figure S6 and Figure R1 showing the new comparisons.

## 18. Saturable and glutamate-dependent AGC1 exchange

**ISSUE**

Justify the first-order approximation and test a more realistic exchanger.

**RESPONSE**

A native bilateral transport comparator now includes both aspartate and glutamate on each membrane face, saturable terms and a declared electrochemical equilibrium. The forward cycle transfers Asp outward and Glu plus a proton inward, with matrix-minus-external voltage stated explicitly. The calcium term is a fixed assumed activity multiplier, not a fitted calcium-response curve. Affinity scales are traced to intact and reconstituted preparations with orientation limitations, rather than presented as a jointly measured neuronal set. The design includes 72 boundary requests and 16 affinity corners. Twenty-four boundary matches require the wrong direction for a positive export capacity and are retained as infeasible. Figures R1/R2 and Supplementary Section S5 provide the full law and native checks. The first-order reference remains a phenomenological approximation.

## 19. Matrix aspartate concentration

**ISSUE**

Justify the approximately 100–140 micromolar matrix aspartate reference.

**RESPONSE**

The approximately 100–140 µM matrix Asp values are now identified as outputs of an assumed reference configuration. A whole-tissue Asp measurement is not substituted as a matrix measurement. Table 1 and Supplementary Table S4 state the missing compartment and protein normalization. Rate-conditioning comparisons preserve the freshly simulated OFF product pools only as an explicit design choice, while OAA/export maps and compartment controls examine sensitivity to the surrounding assumptions. The revised manuscript does not claim that the reference matrix concentration is independently validated. A physiological magnitude requires preparation-matched matrix pools, volume, transport and net flux measurements. See Methods 2.2, Discussion 4.2 and the physical unit statements in Figures R2/R3.

## 20. Energetic indices and conclusions beyond the model

**ISSUE**

Qualify claims about glutamate oxidation, ATP yield, ASPNAT conservation and citrate-synthase saturation.

**RESPONSE**

The revised manuscript removes numerical ATP-yield proxies and claims of demonstrated glutamate oxidation or net energetic benefit. Alpha-ketoglutarate removal is unresolved and is not an explicit TCA return to OAA. The finite-OAA model includes CS competition but does not establish a benefit near CS saturation or calculate the energetic cost of maintaining clamped substrates. Conservation of ASPNAT cannot establish selection for this specific model mechanism. Carbon flow is reported as gross C4 and C2 use and signed boundary demand, without converting those quantities into oxidative ATP. Figure S8 replaces the repetitive energetic panels. The Abstract, Results 3.6, Discussion 4.3–4.4 and Conclusions all restrict the inference to conditional effects in the stated network.

## 21. Predictions and scope of subsequent studies

**ISSUE**

Correct the predicted effect of ASPNAT loss and ensure that all experimental predictions follow from the simulations.

**RESPONSE**

Experimental predictions are now stated as paired conditional predictions. With the original boundaries fixed, loss of ASPNAT raises matrix Asp and competing first-order export and lowers net AAT and its alpha-ketoglutarate product pool relative to ON. The revision does not predict chronic knockout physiology, a complete shuttle response or a measured ATP benefit. Proposed tests combine acute perturbation and rescue with compartment-resolved metabolite measurements and net flux analysis under controlled substrate and carrier conditions. AAT isotope exchange is distinguished from net interconversion, citing Kimmich et al. (2002). Localization and an energetic consequence require their own independent measurements. The finite-supply counterexample and compartment sign changes further limit generalization. See Discussion 4.4 and Figures R5–R7.

## 22. Citrate synthase and ATP citrate lyase

**ISSUE**

Correct the descriptions of aspartate clearance and the fate of mitochondrial acetyl-CoA.

**RESPONSE**

The biochemical descriptions are corrected in Discussion 4.3. Citrate synthase consumes OAA and acetyl-CoA to make citrate; it is not an aspartate-clearing enzyme. ATP citrate lyase cleaves cytosolic citrate into acetyl-CoA and OAA, so it is not represented as directly consuming matrix acetyl-CoA in the same compartment as the modeled ASPNAT reaction. The finite-OAA equations show CS competition explicitly. Carbon accounting distinguishes the two acetyl carbons from the four aspartyl carbons and records the maintained boundary substrates. The model does not resolve complete citrate transport, ATP citrate lyase flux or downstream return. See Methods 2.5 and Supplementary Section S6.

## 23. Assumed, measured and fitted parameters

**ISSUE**

Resolve the assertion that all parameters were selected a priori when capacity and clearance were chosen against model behavior or data.

**RESPONSE**

We removed the assertion that every parameter was independently selected a priori. The main parameter table separates transferred effective constants, imposed boundaries, selected reference capacities/removal, conditional OFF matching, synthesis conditioning and observation calibration. The capacity 29 and removal 0.01 min⁻¹ are described as effective historical reference settings; the present audit does not establish the exact history of their original selection. New comparator capacity scales are matched only to freshly simulated OFF rates, and new rate-conditioned ASPNAT capacities are calibrated to the requested synthesis, never to a desired relative increase. Tissue normalization and external residence solved from central rate/pool anchors are labeled calibrated and are not counted again as independent tests. See Table 1, Methods 2.3–2.6 and Supplementary Sections S2/S4/S7.

## 24. Global uncertainty and correlated sampling

**ISSUE**

Report ranges, distributions, sample sizes and magnitude distributions in the main text.

**RESPONSE**

The main Methods now gives all ten uncertainty ranges, linear versus logarithmic sampling choices and the sample structure. The retained 5,000 input vectors were rerun through three native formulations, giving 15,000 pairs. Five prescribed dependence scenarios use 1,000 shared Latin-hypercube variates in two formulations, giving another 10,000. All 25,000 pairs passed. The native independent-design medians are approximately 20.95%, 20.93% and 20.89%; Figure R4 shows absolute/relative distributions and exceedance fractions. Figure S5 separates raw correlated transforms from rank-permuted designs that preserve the marginals. These are sensitivity scenarios, not measured correlations or independent biological samples. The capacity prior 5–100 excludes the assay-transfer cases. See Methods 2.4, Results 3.3 and Supplementary Section S4.

## 25. Local sensitivity calculation

**ISSUE**

State the perturbation size and numerical method.

**RESPONSE**

Local sensitivity is now defined as a centered normalized finite difference, [F(p(1+h))−F(p(1−h))]/[2hF(p)]. We used h = 0.01 and 0.005, corresponding to ±1% and ±0.5%, for ten parameters in the effective and matched ping-pong formulations. Every perturbed endpoint was independently integrated and passed through the native convergence protocol. Antimony assignment rules recalculated thermodynamically dependent quantities. Figure S4 distinguishes sensitivity of the absolute AAT difference from sensitivity of its percentage, since changes in the OFF denominator can affect the latter. Agreement between step sizes is a numerical robustness check, not a confidence interval or a measured tissue control coefficient. See Methods 2.4 and Supplementary Section S4.

## 26. Balance of the localization evidence

**ISSUE**

Include recombinant ER-localization studies and moderate the claim of convincing matrix localization.

**RESPONSE**

The Introduction now includes the recombinant ER-localization evidence from Wiame et al. (2010) and Tahay et al. (2012), alongside endogenous/fractionation and metabolic studies supporting a mitochondrial contribution. It acknowledges preparation purity, endogenous staining beyond a mitochondrial marker, tagging/overexpression context and the limits of inferring a matrix site. The manuscript no longer describes the matrix-localization case as conclusive. Matrix ASPNAT is a declared model premise; the external-placement calculation is a structural comparison and is not evidence of pathological relocalization. These distinctions carry through Discussion 4.3 and the figure captions. No favorable simulated rate is used to resolve the localization evidence.

## 27. Author name and typographical corrections

**ISSUE**

Standardize the first author's name, remove the double parenthesis and remove the struck-through word in the Figure 4 legend.

**RESPONSE**

The author line is standardized to Narayanan Puthillathu, matching the submitted author identity, and the manuscript has been rebuilt as a clean revision without inherited tracked deletions. The double parenthesis and struck-through legend text are removed. Figure legends are regenerated from the native data, with consistent enzyme names, units and revised panel identifiers. The preserved source document remains available as historical evidence, while the revised Word files contain clean text and editable native equations. The publication contribution and funding statements are retained, with author approval of this new draft left for the authors rather than asserted without evidence.

## 28. Figure 2 equilibrium threshold

**ISSUE**

The common approximately 115 micromolar threshold appears to imply reverse flux in the off state.

**RESPONSE**

The common approximately 115 µM Asp line is removed. The correct instantaneous reversal concentration is Keq[Glu][OAA]/[alpha-ketoglutarate], so OFF and ON have different boundaries and each changes during the transient. Figure S1C instead plots the simultaneous Q/Keq, with unity marking zero driving force under the adopted convention. At the native accepted reference endpoints, OFF and ON ratios are 0.940706 and 0.920649, respectively, both below unity and consistent with forward AAT. The new source table retains the state-specific reversal concentration for checking. See Methods 2.2, Results 3.1 and Supplementary Section S5.

## 29. Figure 2 early transients

**ISSUE**

Determine whether the initial behavior is a plotting artifact.

**RESPONSE**

The original early transient was rerun from the declared Antimony initial concentrations and saved on a dense logarithmically resolved native CVODE grid. Figure S1A–B shows the first 0.1 min directly. A separately configured native Runge–Kutta 4/5 calculation checks that interval with small explicit output steps and verified final native time. The accepted short comparison supports the early response rather than an interpolation artifact. Earlier unsuitable native RK45 configurations are retained as failed qualification attempts and are not presented as passing checks. The dense long trajectories extend to 10,000 min, while the accepted plateau comparison has its separately documented common horizon. See Supplementary Sections S3–S4.

## 30. Figure 3 NAA export label

**ISSUE**

An export parameter is shown despite the statement that no transporter was modeled.

**RESPONSE**

The core coefficient is now consistently labeled effective NAA removal. The original Antimony reaction identifier J_NAA_export is preserved for source identity but is not treated as proof of an identified transporter. The explicit serial-reservoir and conserved-compartment extensions define matrix-to-external transfer as a native reaction and define external clearance separately. Their interpretations are stated at the point of use. Figure S1D, Figure S3E–F and the reservoir methods replace the ambiguous export label. The revision does not claim that the mitochondrial transporter has been molecularly identified or that the effective core loss is direct mitochondrial ASPA activity.

## 31. Figures 4A and 7 capacity units

**ISSUE**

Define the 0–100 capacity scale and make it consistent with percent-of-reference titration.

**RESPONSE**

The capacity axis is made explicit in two complementary ways. Figure R1 labels the assigned absolute capacities of 0.383333, 0.45 and 29 nmol min⁻¹ mg⁻¹ reference protein and states the assay-denominator transfer assumptions. Figure S3A–B expresses the original 0–100 absolute model-capacity titration as percent of the reference value 29, so 100% means 29 and the upper sampled absolute setting corresponds to approximately 345%. The labels therefore no longer confuse an absolute 0–100 scale with percent activity. Deterministic formulation points are not shown as biological replicates or statistical error bars. See Methods 2.4 and the full figure captions.

## 32. Figure 4B contour, color scale and text

**ISSUE**

Explain the white contour and reconcile the map with the stated relief value and sampled ranges.

**RESPONSE**

The replacement OAA/export maps in Figure R2 have a labeled white 30% contour and common scales across three formulations. The top row reports absolute ON-minus-OFF flux and the lower row reports relative change on a logarithmic scale. Reference coordinates are marked at OAA 0.16 µM and export setting 1 min⁻¹. The sampled ranges are OAA 0.01–10 µM and reference export 0.05–5 min⁻¹, stated in both Methods and caption. For the bilateral model, the export coordinate denotes the first-order reference setting used for OFF matching, not a coefficient in the bilateral law. All plotted values come from the accepted native grid. The contour is a descriptive response level, not a physiological boundary.

## 33. Figure 5 physical units

**ISSUE**

Replace model units and ensure that heat maps and representative curves use consistent coordinates and references.

**RESPONSE**

The heat maps use explicit OAA and acetyl-CoA concentrations in µM, time in minutes, rates in nmol min⁻¹ mg⁻¹ reference protein and removal coefficients in min⁻¹. Figures R2 and S2 mark the same original reference coordinates used by the corresponding trajectories and capacity comparisons. OFF/ON maps share their declared color scales, and paired differences have their own labeled scales. The assumed 1 µL mg⁻¹ conversion is stated in Methods 2.2 and the captions. This physical convention does not establish an assay-to-tissue normalization. Exact plotted coordinates and values are supplied as figure source CSVs, so the maps and representative curves can be checked without inferring values from colors.

## 34. Figures 6F and 9D large relative effects

**ISSUE**

The export sweeps are dominated by near-zero denominators.

**RESPONSE**

The former export panels have been replaced by plots that pair absolute branch rates or absolute differences with the relative response. Figure R2 places absolute and relative maps together. Figure S3C–D shows the export titration and uses a logarithmic percentage axis, with the prespecified OFF-denominator rule retained. Figures R6/S7 use each compartment configuration’s own OFF baseline and common horizon. Raw ratios remain in source tables with their denominator status. We do not interpret a large percentage near a small OFF rate as a correspondingly large energetic or physiological benefit. See Methods 2.7 and Results 3.2/3.4.

## 35. Figure 8 redundancy

**ISSUE**

Several energetic panels repeat the same flux on transformed axes.

**RESPONSE**

The redundant energetic panels have been removed. Figure S8 reports distinct quantities: gross C4 aspartate use, gross C2 acetyl use, the signed change in explicit boundary replacement demand and the implications of declared carbon-return assumptions. These are tied to native amount and carbon identities. No repeated AAT curve is displayed under multiple ATP-conversion axes, and unresolved alpha-ketoglutarate removal is not assigned oxidative ATP yield. Results 3.6 and Discussion 4.3 explain why the available model supports carbon bookkeeping but not a net energetic advantage.

## 36. Figure 9 presentation

**ISSUE**

Show a consistent baseline, correct panel references and complete comparable trajectories.

**RESPONSE**

The new compartment figures use a consistent within-configuration comparison. Every volume/return/clearance setting has its own OFF, matrix-ASPNAT and external-ASPNAT branches. Figure R6 identifies the placement and reports signed absolute change; Figure S7 shows complete comparable native trajectories with one common final horizon in each selected configuration. The source tables include all pools, rates and native residuals, and all 21 representative trajectory checks passed. Captions distinguish the corrected conserving model from the historical nonconserving reconstruction. Panel references and flux names in the text were rewritten against the new figures rather than preserved from the old numbering.

## 37. Figure 10 categorical conditions and labels

**ISSUE**

Remove connecting lines and resolve the ASPA multiplier discrepancy.

**RESPONSE**

The categorical disease-style plot is replaced by continuous graded parameter titrations in Figure S3. The curves connect actual sampled values of one continuous parameter, not unrelated biological categories. Effective NAA removal, first-order aspartate export and ASPNAT capacity are named separately. The text consistently states that 0.004/0.01 leaves 40% and represents a 60% reduction. These parameter changes are not labeled ASPA deficiency or Canavan disease, and zero clearance remains a finite-time diagnostic. Capacity is displayed as percent of the explicit reference setting. See Discussion 4.4 and Supplementary Table S6.

## 38. Main text parameter table

**ISSUE**

Provide a readable table of the parameters needed to understand and reproduce the model.

**RESPONSE**

The revised main manuscript includes a readable Table 1 with the core AAT capacity and affinities, equilibrium convention, ASPNAT capacity and substrate/inhibition scales, clamped boundaries, removal coefficients, reference volume, temperature and initial conditions. Each row states whether it is a transferred effective parameter, an assumption or a selected reference setting. The table distinguishes nmol min⁻¹ mg⁻¹ reference protein from assay protein. Supplementary Sections S4–S7 add transport, MDH, CS, compartment, observation and tracer settings, with complete native files supplied separately. The table does not claim that these values form one jointly measured neuronal parameter set.

## 39. Prior models of mitochondrial and brain metabolism

**ISSUE**

Position the reduced model relative to Beard-group, Berndt–Kann–Holzhutter and Aubert–Costalat models.

**RESPONSE**

The Introduction positions this reduced aspartate node alongside the Beard-group integrated mitochondrial model of Wu et al. (2007), the physiology-based neuronal energy model of Berndt, Kann and Holzhütter (2015), and the compartmentalized neuron–astrocyte model of Aubert and Costalat (2005). Those models address integrated TCA/oxidative phosphorylation/electrophysiology, neuronal redox responses or cell-type metabolic exchange. The present study isolates conditional aspartate-removal effects and does not calculate those broader systems. This comparison is also reflected in the Discussion and limitations, preventing the small node from being presented as a general replacement for existing brain metabolic models.

## 40. Transport and localization references

**ISSUE**

Add the requested primary AGC1 and NAT8L studies.

**RESPONSE**

The revised source list includes primary AGC exchange/calcium work by Palmieri et al. (2001) and preparation-specific transport kinetics by Sluse et al. (1991), with the reconstitution/orientation caveat described in the supplement. NAT8L molecular identification and ER-localization studies by Wiame et al. (2010) and Tahay et al. (2012) are discussed alongside Ariyannur et al. (2008, 2010), Arun et al. (2009) and Lu et al. (2004). Citation placement now separates evidence for transport dependencies, enzyme identification, localization and assay kinetics. The carrier comparator still uses assumed boundaries and a fixed calcium multiplier, so the citations do not imply that the full neuronal parameter set has been measured.

## 41. Misplaced citations and duplicate references

**ISSUE**

Correct Ariyannur 2010a/b, unsupported OAA/equilibrium citations, indirect cancer references and the duplicate Rodrigues entry.

**RESPONSE**

The reference list and in-text uses have been rebuilt around the claims retained in the revised manuscript. The NAT8L-identification citation is the appropriate Ariyannur et al. (2010) paper, with no ambiguous a/b suffix left for an uncited companion. The assumed OAA boundary is not supported by an unrelated tissue or cancer citation. The AAT equilibrium convention is distinguished from matched-condition experimental determination and the relevant thermodynamic source is identified in the supplement. Indirect cancer references are removed from claims about neuronal net AAT or energy balance. The duplicate Rodrigues entry is not carried into the new bibliography. Localization and transport studies are cited for their actual preparations and findings. Native software and source provenance are documented separately.

## 42. Complete mathematical description

**ISSUE**

Provide every rate law, parameter, unit conversion and initial condition, including the dynamic-OAA and two-compartment variants.

**RESPONSE**

The revised supplement provides the core balances, effective AAT and ASPNAT laws, complete ping-pong microscopic construction, bilateral electrochemical exchange, finite redox-dependent OAA/CS model, conserved six-pool model, historical reconstructions, tissue mapping, passive isotope model and observation fit. Every section states units, volumes, initial pools, parameter roles, calibration rules and maintained boundaries. The exact formatting-only runnable core listing is included, and all 13 active Antimony sources plus their native-generated SBML exports accompany the simulation archive. Native volume semantics and amount tolerances are tested. SBML semantic/reload checks passed, but incomplete unit annotations and warnings are disclosed. This is a complete executable specification of the stated experiments, without claiming full physiological parameter identification.

## 43. Public model and reproducible figures

**ISSUE**

Deposit the implementation and a standard model description, provide figure regeneration and correct the software availability statement.

**RESPONSE**

The implementation has been rebuilt around native Antimony/Tellurium and packaged with a portable launcher, exact input vectors, environment/version records, model hashes and native qualification checks. Simulation code is separate from plotting code, as requested. Reporting material includes figure-source CSVs, captions and PNG/PDF/SVG assets with mappings to accepted native runs. The original listing and formatting-only repair are preserved, and no withdrawn SciPy production dependency is needed. Native SBML exports for all active models provide a standard model representation, with the unit-annotation limitation stated. The software availability statement no longer claims a public accession that does not exist. Public repository/DOI deposition remains outstanding before journal submission; no journal submission or public deposit is represented as completed.

## 44. Overall scientific adequacy

**ISSUE**

Address the reviewer checklist on figures, references and replication.

**RESPONSE**

All six committed simulation packages have been executed through the native project workflow, and the revised main text, supplement, figures and this issue-by-issue response are based on the new outputs. The numerical report distinguishes feasible designs, accepted native integrations, retries, historical reconstructions, interrupted infrastructure runs and unavailable observation tests. Figures emphasize absolute fluxes, matched baselines, capacity dependence, finite supply, compartment conservation and distinct labeling curves. The references and claims have been narrowed to their actual support. Remaining physiological uncertainties, particularly localization, normalization, compartment pools and independent net GOT2 validation, are stated as unresolved. The package supports replication of the specified computations; it does not certify a physiological mechanism or journal acceptance. Public deposition and author approval of the revised manuscript remain separate publication steps.