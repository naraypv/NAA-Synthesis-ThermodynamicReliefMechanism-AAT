# Native Antimony extension methods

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
