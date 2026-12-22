# Native reversible AAT and AGC comparators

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
