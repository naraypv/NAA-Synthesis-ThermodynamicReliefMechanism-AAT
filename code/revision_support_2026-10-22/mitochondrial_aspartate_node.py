# Author: Narayanan Puthillathu
"""Kinetic simulations of the mitochondrial aspartate–NAA node.

The core model integrates aspartate, alpha-ketoglutarate and NAA, with
fixed glutamate, oxaloacetate, acetyl-CoA and CoA concentrations. NAT8L
identifies ASPNAT in the parameter and function names. The module also
provides parameter sweeps, uncertainty analyses and structural extensions.

Concentrations are in mM and time is in minutes. Flux values are numerically
equal to nmol/min/mg under the assumed effective volume of 1 microlitre/mg.
Default capacities and boundary concentrations are model reference values.
Energetic indices are algebraic projections, not additional dynamic states.
"""

import numpy as np
from scipy.integrate import solve_ivp
from types import SimpleNamespace
RELIEF_FORMULA = '(v_AAT(+NAT8L) - v_AAT(-NAT8L)) / v_AAT(-NAT8L) * 100'
STEADY_STATE_DERIV_TOL = 1e-09
STEADY_STATE_DT_MIN = 1000.0
STEADY_STATE_T_MAX_MIN = 1000000.0

def compute_relief_pct(v_on, v_off, eps=1e-12):
    """Relative AAT relief using the ASPNAT-off flux as denominator."""
    v_on_arr = np.asarray(v_on, dtype=float)
    v_off_arr = np.asarray(v_off, dtype=float)
    denom = np.abs(v_off_arr)
    relief = np.where(denom > eps, (v_on_arr - v_off_arr) / denom * 100.0, 0.0)
    return float(relief) if relief.ndim == 0 else relief

def max_abs_derivative(ode_func, y, *ode_args):
    dydt = np.asarray(ode_func(0.0, np.asarray(y, dtype=float), *ode_args), dtype=float)
    return float(np.max(np.abs(dydt)))

def integrate_to_steady_state(ode_func, y0, ode_args=(), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=STEADY_STATE_DT_MIN, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13):
    """Integrate in chunks until derivative residual falls below threshold."""
    current_y = np.asarray(y0, dtype=float)
    current_t = 0.0
    segments = 0
    total_nfev = 0
    total_njev = 0
    total_nlu = 0
    total_step_count = 0
    converged = False
    failed = False
    failure_message = ''
    t_segments = []
    y_segments = []
    residual = max_abs_derivative(ode_func, current_y, *ode_args)
    while current_t < t_max - 1e-12:
        dt = min(float(t_chunk), float(t_max - current_t))
        seg = solve_ivp(ode_func, (0.0, dt), current_y, args=ode_args, method=method, rtol=rtol, atol=atol)
        segments += 1
        total_nfev += getattr(seg, 'nfev', 0)
        total_njev += getattr(seg, 'njev', 0)
        total_nlu += getattr(seg, 'nlu', 0)
        total_step_count += max(len(seg.t) - 1, 0)
        if len(seg.t) == 0 or seg.y.shape[1] == 0:
            failed = True
            failure_message = 'Empty solver segment returned.'
            break
        seg_t = seg.t + current_t
        if not t_segments:
            t_segments.append(seg_t)
            y_segments.append(seg.y)
        else:
            t_segments.append(seg_t[1:])
            y_segments.append(seg.y[:, 1:])
        current_t = float(seg_t[-1])
        current_y = np.asarray(seg.y[:, -1], dtype=float)
        if not seg.success:
            failed = True
            failure_message = seg.message
            break
        residual = max_abs_derivative(ode_func, current_y, *ode_args)
        if residual < deriv_tol:
            converged = True
            break
    t = np.concatenate(t_segments) if t_segments else np.asarray([0.0], dtype=float)
    y = np.concatenate(y_segments, axis=1) if y_segments else current_y[:, None]
    metadata = {'steady_state_success': bool(converged and (not failed)), 'final_residual': float(residual), 'derivative_tolerance': float(deriv_tol), 'segment_dt_min': float(t_chunk), 'max_total_time_min': float(t_max), 'total_time_min': float(current_t), 'segments': int(segments), 'step_count': int(total_step_count), 'nfev': int(total_nfev), 'njev': int(total_njev), 'nlu': int(total_nlu), 'failure_message': failure_message}
    sol = SimpleNamespace(t=t, y=y, success=bool(converged and (not failed)), message='steady state reached' if converged and (not failed) else failure_message or 'steady state tolerance not reached', nfev=total_nfev, njev=total_njev, nlu=total_nlu, solver_metadata=metadata)
    return sol

def numerical_jacobian(ode_func, y, *ode_args, rel_eps=1e-08):
    y = np.asarray(y, dtype=float)
    jac = np.zeros((len(y), len(y)))
    for i in range(len(y)):
        step = rel_eps * max(1.0, abs(y[i]))
        delta = np.zeros_like(y)
        delta[i] = step
        f_plus = np.asarray(ode_func(0.0, y + delta, *ode_args), dtype=float)
        f_minus = np.asarray(ode_func(0.0, y - delta, *ode_args), dtype=float)
        jac[:, i] = (f_plus - f_minus) / (2.0 * step)
    return jac

def serialize_eigenvalues(values):
    return [{'real': float(np.real(value)), 'imag': float(np.imag(value))} for value in values]

def to_builtin(value):
    if isinstance(value, dict):
        return {k: to_builtin(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [to_builtin(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    if isinstance(value, np.bool_):
        return bool(value)
    return value
CORE_STOICHIOMETRIC_MATRIX = {'species': ['Asp', 'aKG', 'NAA'], 'reactions': ['AAT', 'NAT8L', 'Asp_export', 'aKG_removal', 'NAA_export'], 'matrix': [[1, -1, -1, 0, 0], [1, 0, 0, -1, 0], [0, 1, 0, 0, -1]]}
PARAMS = {'Vmax_AAT_f': 1615.0, 'Km_AAT_Glu': 8.9, 'Km_AAT_OAA': 0.05, 'Km_AAT_Asp': 2.0, 'Km_AAT_aKG': 0.64, 'Keq_AAT': 6.6, 'Vmax_NAT8L': 29.0, 'Km_NAT8L_Asp': 0.58, 'Km_NAT8L_AcCoA': 0.058, 'IC50_NAA': 0.85, 'IC50_CoA': 0.42, 'Glu': 10.0, 'OAA': 0.00016, 'AcCoA': 0.014, 'CoA': 0.026, 'k_Asp_export': 1.0, 'k_aKG_removal': 2.0, 'k_NAA_export': 0.01}
INIT = {'Asp': 0.05, 'aKG': 0.05, 'NAA': 0.01}

def v_AAT(Asp, aKG, p):
    """Reversible ping-pong bi-bi for AAT (GOT2). Clamped Glu, OAA."""
    Vf = p['Vmax_AAT_f']
    Ka, Kb = (p['Km_AAT_Glu'], p['Km_AAT_OAA'])
    Kp, Kq = (p['Km_AAT_aKG'], p['Km_AAT_Asp'])
    Keq = p['Keq_AAT']
    Glu, OAA = (p['Glu'], p['OAA'])
    Vr = Vf * Kp * Kq / (Ka * Kb * Keq)
    num = Vf * Glu * OAA / (Ka * Kb) - Vr * max(Asp, 0) * max(aKG, 0) / (Kp * Kq)
    denom = (1.0 + Glu / Ka + max(Asp, 0) / Kq) * (1.0 + OAA / Kb + max(aKG, 0) / Kp)
    return num / max(denom, 1e-15)

def v_NAT8L(Asp, p):
    """Irreversible bi-substrate with product inhibition. Clamped AcCoA, CoA."""
    Vmax = p['Vmax_NAT8L']
    AcCoA, CoA = (p['AcCoA'], p['CoA'])
    sat_Asp = max(Asp, 0) / (p['Km_NAT8L_Asp'] + max(Asp, 0))
    sat_AcCoA = AcCoA / (p['Km_NAT8L_AcCoA'] + AcCoA)
    return Vmax * sat_Asp * sat_AcCoA

def v_NAT8L_full(Asp, NAA, p):
    """NAT8L with product inhibition terms."""
    base = v_NAT8L(Asp, p)
    inh_NAA = 1.0 / (1.0 + max(NAA, 0) / p['IC50_NAA'])
    inh_CoA = 1.0 / (1.0 + p['CoA'] / p['IC50_CoA'])
    return base * inh_NAA * inh_CoA

def odes(t, y, p, nat8l_on=True):
    """Clamped-boundary ODE: dynamic [Asp], [aKG], [NAA]."""
    Asp, aKG, NAA = [max(yi, 0) for yi in y]
    J_AAT = v_AAT(Asp, aKG, p)
    J_NAT8L = v_NAT8L_full(Asp, NAA, p) if nat8l_on else 0.0
    J_Asp_export = p['k_Asp_export'] * Asp
    J_aKG_removal = p['k_aKG_removal'] * aKG
    J_NAA_export = p['k_NAA_export'] * NAA
    dAsp = J_AAT - J_NAT8L - J_Asp_export
    daKG = J_AAT - J_aKG_removal
    dNAA = J_NAT8L - J_NAA_export
    return [dAsp, daKG, dNAA]

def run(p, init, nat8l_on=True, t_end=1000, n_pts=5000):
    """Integrate to steady state.

    Uses chunked LSODA integration with strict derivative-residual checks.
    t_end retained as chunk length for backwards-compatible call sites.
    """
    y0 = [init['Asp'], init['aKG'], init['NAA']]
    sol = integrate_to_steady_state(odes, y0, ode_args=(p, nat8l_on), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=float(t_end), t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
    sol.solver_metadata.update({'nat8l_on': bool(nat8l_on), 'init_state': to_builtin(init), 'parameter_vector': to_builtin(p)})
    return sol

def steady_state(sol, p, nat8l_on=True):
    """Extract SS concentrations and fluxes."""
    Asp, aKG, NAA = (sol.y[0, -1], sol.y[1, -1], sol.y[2, -1])
    J_AAT = v_AAT(Asp, aKG, p)
    J_NAT8L = v_NAT8L_full(Asp, NAA, p) if nat8l_on else 0.0
    concs = {'Asp': Asp, 'aKG': aKG, 'NAA': NAA}
    fluxes = {'v_AAT': J_AAT, 'v_NAT8L': J_NAT8L, 'v_Asp_export': p['k_Asp_export'] * Asp, 'Asp_total_removal': J_NAT8L + p['k_Asp_export'] * Asp}
    return (concs, fluxes)

def asp_threshold(aKG, p):
    """Max [Asp] for forward AAT flux (Gamma < Keq)."""
    return p['Keq_AAT'] * p['Glu'] * p['OAA'] / max(aKG, 1e-12)
ENERGETIC_PARAMS = {'R_cyto_baseline': 1000.0, 'R_mito_baseline': 10.0, 'J_gly_NADH': 15.6, 'f_MAS_baseline': 0.93, 'PO_NADH': 2.5, 'PO_FADH2': 1.5, 'ATP_per_glucose': 32.0, 'ATP_per_aKG_to_OAA': 7.5, 'ATP_per_AAT_turnover': 10.0, 'v_PDH_ref': 15.6, 'v_CS_ref': 14.5}

def compute_energetic_indices(v_aat, v_nat8l, p, ep=None):
    """
    Compute algebraic energetic indices from steady-state fluxes.

    The indices use selected stoichiometric and reference-flux scaling.
    They do not integrate ATP, redox or acetyl-CoA pool dynamics.

    Parameters
    ----------
    v_aat : float or array
        AAT (GOT2) net forward flux (nmol/min/mg)
    v_nat8l : float or array
        NAT8L flux (nmol/min/mg)
    p : dict
        Model parameters (for AcCoA, CoA values)
    ep : dict, optional
        Energetic parameters (defaults to ENERGETIC_PARAMS)

    Returns
    -------
    dict of energetic indices
    """
    if ep is None:
        ep = ENERGETIC_PARAMS
    J_MAS_baseline = ep['f_MAS_baseline'] * ep['J_gly_NADH']
    J_ATP_baseline = ep['J_gly_NADH'] / 2.0 * ep['ATP_per_glucose']
    mas_support_fraction = np.where(J_MAS_baseline > 0, v_aat / J_MAS_baseline, 0.0)
    R_cyto = ep['R_cyto_baseline'] * (1.0 + mas_support_fraction * 0.01)
    mito_nadh_from_aat = v_aat * 2.0
    R_mito = ep['R_mito_baseline']
    atp_from_aat = v_aat * ep['ATP_per_AAT_turnover']
    atp_fraction_pct = atp_from_aat / J_ATP_baseline * 100.0
    atp_from_mas_only = v_aat * ep['PO_NADH']
    mas_dependent_atp_pct = atp_from_mas_only / J_ATP_baseline * 100.0
    accoa = p['AcCoA']
    coa = p['CoA']
    accoa_coa_ratio = accoa / np.maximum(coa, 1e-12)
    accoa_drain_pct = v_nat8l / ep['v_PDH_ref'] * 100.0
    accoa_fraction_vs_cs = v_nat8l / (ep['v_CS_ref'] + v_nat8l) * 100.0
    accoa_eff = accoa * (1.0 - v_nat8l / (ep['v_CS_ref'] + v_nat8l + 1e-12))
    accoa_coa_ratio_eff = accoa_eff / np.maximum(coa + (accoa - accoa_eff), 1e-12)
    return {'R_cyto_NAD': R_cyto, 'mas_support_fraction': mas_support_fraction, 'mito_nadh_flux': mito_nadh_from_aat, 'atp_from_aat': atp_from_aat, 'atp_fraction_pct': atp_fraction_pct, 'mas_dependent_atp_pct': mas_dependent_atp_pct, 'accoa_coa_ratio': accoa_coa_ratio, 'accoa_coa_ratio_eff': accoa_coa_ratio_eff, 'accoa_drain_pct': accoa_drain_pct, 'accoa_fraction_vs_cs': accoa_fraction_vs_cs}

def sim1_nat8l_onoff():
    sol_on = run(PARAMS, INIT, nat8l_on=True)
    c_on, f_on = steady_state(sol_on, PARAMS, True)
    sol_off = run(PARAMS, INIT, nat8l_on=False)
    c_off, f_off = steady_state(sol_off, PARAMS, False)
    thresh_on = asp_threshold(c_on['aKG'], PARAMS)
    thresh_off = asp_threshold(c_off['aKG'], PARAMS)
    aat_relief = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
    asp_change = (c_off['Asp'] - c_on['Asp']) / c_on['Asp'] * 100
    return (c_on, f_on, c_off, f_off)

def sim2_aralar_nat8l_interaction():
    """Vary Aralar export rate; compare AAT flux with/without NAT8L."""
    k_exports = np.linspace(0.01, 5.0, 50)
    aat_on, aat_off, asp_on, asp_off, nat8l_f = ([] for _ in range(5))
    for k in k_exports:
        p = PARAMS.copy()
        p['k_Asp_export'] = k
        sol = run(p, INIT, True, t_end=1000)
        c, f = steady_state(sol, p, True)
        aat_on.append(f['v_AAT'])
        asp_on.append(c['Asp'])
        nat8l_f.append(f['v_NAT8L'])
        sol = run(p, INIT, False, t_end=1000)
        c, f = steady_state(sol, p, False)
        aat_off.append(f['v_AAT'])
        asp_off.append(c['Asp'])
    aat_on, aat_off = (np.array(aat_on), np.array(aat_off))
    asp_on, asp_off = (np.array(asp_on), np.array(asp_off))
    nat8l_f = np.array(nat8l_f)
    relief = compute_relief_pct(aat_on, aat_off)
    return (k_exports, aat_on, aat_off, relief, nat8l_f)

def sim3_oaa_dose_response():
    """Vary [OAA] and show how the relief effect depends on OAA availability."""
    oaa_range = np.logspace(-5, -2, 50)
    aat_on, aat_off, relief, asp_on, asp_off = ([] for _ in range(5))
    for oaa in oaa_range:
        p = PARAMS.copy()
        p['OAA'] = oaa
        sol = run(p, INIT, True, t_end=1000)
        c, f = steady_state(sol, p, True)
        aat_on.append(f['v_AAT'])
        asp_on.append(c['Asp'])
        sol = run(p, INIT, False, t_end=1000)
        c, f = steady_state(sol, p, False)
        aat_off.append(f['v_AAT'])
        asp_off.append(c['Asp'])
    aat_on, aat_off = (np.array(aat_on), np.array(aat_off))
    asp_on, asp_off = (np.array(asp_on), np.array(asp_off))
    relief = compute_relief_pct(aat_on, aat_off)
    return (oaa_range, aat_on, aat_off, relief)

def sim4_accoa_dose_response():
    """Vary [AcCoA] and show NAT8L vs export competition."""
    accoa_range = np.linspace(0.001, 0.1, 50)
    aat_on, aat_off, nat8l_f, relief = ([] for _ in range(4))
    for accoa in accoa_range:
        p = PARAMS.copy()
        p['AcCoA'] = accoa
        sol = run(p, INIT, True, t_end=1000)
        c, f = steady_state(sol, p, True)
        aat_on.append(f['v_AAT'])
        nat8l_f.append(f['v_NAT8L'])
        sol = run(p, INIT, False, t_end=1000)
        _, f = steady_state(sol, p, False)
        aat_off.append(f['v_AAT'])
    aat_on, aat_off = (np.array(aat_on), np.array(aat_off))
    nat8l_f = np.array(nat8l_f)
    relief = compute_relief_pct(aat_on, aat_off)
    return (accoa_range, aat_on, aat_off, relief, nat8l_f)

def sim5_sensitivity():
    """Scaled sensitivity: 1% perturbation of each parameter."""
    sol_ref = run(PARAMS, INIT, True, t_end=1000)
    _, f_ref = steady_state(sol_ref, PARAMS, True)
    c_ref, _ = steady_state(sol_ref, PARAMS, True)
    delta = 0.01
    keys = ['Vmax_AAT_f', 'Km_AAT_Glu', 'Km_AAT_OAA', 'Km_AAT_Asp', 'Km_AAT_aKG', 'Keq_AAT', 'Vmax_NAT8L', 'Km_NAT8L_Asp', 'Km_NAT8L_AcCoA', 'IC50_NAA', 'IC50_CoA', 'Glu', 'OAA', 'AcCoA', 'k_Asp_export', 'k_aKG_removal', 'k_NAA_export']
    sens = {}
    outputs = ['v_AAT', 'v_NAT8L']
    for k in keys:
        p = PARAMS.copy()
        p[k] = PARAMS[k] * (1 + delta)
        sol = run(p, INIT, True, t_end=1000)
        _, f = steady_state(sol, p, True)
        s = {}
        for o in outputs:
            ref_val = f_ref[o]
            if abs(ref_val) > 1e-15:
                s[o] = (f[o] - ref_val) / ref_val / delta
            else:
                s[o] = 0.0
        sens[k] = s
    return sens

def sim6_nat8l_titration():
    """Titrate NAT8L capacity from 0 to 300% of the reference value."""
    fracs = np.linspace(0, 3.0, 60)
    aat_f, nat8l_f, asp_ss, akg_ss, naa_ss = ([] for _ in range(5))
    for frac in fracs:
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = PARAMS['Vmax_NAT8L'] * frac
        sol = run(p, INIT, nat8l_on=frac > 0, t_end=1000)
        c, f = steady_state(sol, p, frac > 0)
        aat_f.append(f['v_AAT'])
        nat8l_f.append(f['v_NAT8L'])
        asp_ss.append(c['Asp'])
        akg_ss.append(c['aKG'])
        naa_ss.append(c['NAA'])
    aat_f = np.array(aat_f)
    nat8l_f = np.array(nat8l_f)
    asp_ss = np.array(asp_ss)
    naa_ss = np.array(naa_ss)
    return (fracs, aat_f, nat8l_f, asp_ss, naa_ss)

def sim7_oaa_aralar_heatmap():
    """Compute relative relief over the OAA and AGC1 export grid."""
    oaa_vals = np.logspace(-5, -2.0, 25)
    k_exp_vals = np.linspace(0.05, 5.0, 25)
    relief_map = np.zeros((len(oaa_vals), len(k_exp_vals)))
    for i, oaa in enumerate(oaa_vals):
        for j, k_exp in enumerate(k_exp_vals):
            p = PARAMS.copy()
            p['OAA'] = oaa
            p['k_Asp_export'] = k_exp
            sol_on = run(p, INIT, True, t_end=1000)
            _, f_on = steady_state(sol_on, p, True)
            sol_off = run(p, INIT, False, t_end=1000)
            _, f_off = steady_state(sol_off, p, False)
            relief_map[i, j] = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
    return (oaa_vals, k_exp_vals, relief_map)

def sim8_phase_plane():
    """Compute trajectories and local stability at selected NAT8L capacities."""
    levels = [0, 5, 10, 20, 29, 50, 100]
    time_min = None
    trajectories = []
    for vmax in levels:
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = vmax
        nat8l_on = vmax > 0
        sol = run(p, INIT, nat8l_on=nat8l_on, t_end=1000)
        steady_state_vector = sol.y[:, -1]
        jacobian = numerical_jacobian(odes, steady_state_vector, p, nat8l_on)
        eigvals = np.linalg.eigvals(jacobian)
        if time_min is None:
            time_min = sol.t.copy()
        trajectories.append({'vmax_nat8l': float(vmax), 'nat8l_on': nat8l_on, 'asp_uM': sol.y[0] * 1000, 'akg_uM': sol.y[1] * 1000, 'naa_mM': sol.y[2].copy(), 'steady_state': {'Asp_uM': float(sol.y[0, -1] * 1000), 'aKG_uM': float(sol.y[1, -1] * 1000), 'NAA_mM': float(sol.y[2, -1])}, 'steady_state_residual_max_abs': max_abs_derivative(odes, steady_state_vector, p, nat8l_on), 'jacobian_eigenvalues': serialize_eigenvalues(eigvals)})
    asp_thresh = np.linspace(0.001, 0.5, 100)
    akg_thresh = PARAMS['Keq_AAT'] * PARAMS['Glu'] * PARAMS['OAA'] / asp_thresh
    valid = akg_thresh < 0.5
    return {'time_min': time_min, 'solver': {'method': 'LSODA', 't_end_min': 1000, 'n_points': 5000, 'rtol': 1e-10, 'atol': 1e-13}, 'initial_conditions_mM': INIT.copy(), 'parameter_vector': PARAMS.copy(), 'varied_parameter': 'Vmax_NAT8L', 'stoichiometric_matrix': CORE_STOICHIOMETRIC_MATRIX, 'reversal_boundary': {'asp_uM': asp_thresh[valid] * 1000, 'akg_uM': akg_thresh[valid] * 1000}, 'trajectories': trajectories}

def sim9_energetic_ratios():
    """Compute energetic indices across NAT8L titration and OAA sweep."""
    fracs = np.linspace(0, 3.0, 60)
    aat_f = np.zeros(len(fracs))
    nat8l_f = np.zeros(len(fracs))
    for i, frac in enumerate(fracs):
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = PARAMS['Vmax_NAT8L'] * frac
        sol = run(p, INIT, nat8l_on=frac > 0, t_end=1000)
        c, f = steady_state(sol, p, frac > 0)
        aat_f[i] = f['v_AAT']
        nat8l_f[i] = f['v_NAT8L']
    ei_titration = compute_energetic_indices(aat_f, nat8l_f, PARAMS)
    oaa_range = np.logspace(-5, -2, 50)
    aat_oaa_on = np.zeros(len(oaa_range))
    aat_oaa_off = np.zeros(len(oaa_range))
    nat8l_oaa = np.zeros(len(oaa_range))
    for i, oaa in enumerate(oaa_range):
        p = PARAMS.copy()
        p['OAA'] = oaa
        sol = run(p, INIT, True, t_end=1000)
        c, f = steady_state(sol, p, True)
        aat_oaa_on[i] = f['v_AAT']
        nat8l_oaa[i] = f['v_NAT8L']
        sol = run(p, INIT, False, t_end=1000)
        _, f_off = steady_state(sol, p, False)
        aat_oaa_off[i] = f_off['v_AAT']
    ei_oaa_on = compute_energetic_indices(aat_oaa_on, nat8l_oaa, PARAMS)
    ei_oaa_off = compute_energetic_indices(aat_oaa_off, np.zeros_like(aat_oaa_off), PARAMS)
    idx_100 = np.argmin(np.abs(fracs - 1.0))
    return (fracs, ei_titration, oaa_range, ei_oaa_on, ei_oaa_off)

def sim10_energetic_comparison():
    """Compact comparison of energetic indices with and without NAT8L."""
    sol_on = run(PARAMS, INIT, nat8l_on=True, t_end=1000)
    c_on, f_on = steady_state(sol_on, PARAMS, True)
    ei_on = compute_energetic_indices(f_on['v_AAT'], f_on['v_NAT8L'], PARAMS)
    sol_off = run(PARAMS, INIT, nat8l_on=False, t_end=1000)
    c_off, f_off = steady_state(sol_off, PARAMS, False)
    ei_off = compute_energetic_indices(f_off['v_AAT'], 0.0, PARAMS)
    return (ei_on, ei_off, f_on, f_off)

def sim11_global_uncertainty(N=5000, seed=42):
    """Latin-hypercube sampling over the specified parameter ranges.
    """
    from scipy.stats import qmc
    param_ranges = [('OAA', 'OAA', 5e-05, 0.0005, 'log'), ('AcCoA', 'AcCoA', 0.005, 0.05, 'log'), ('k_export', 'k_Asp_export', 0.3, 3.0, 'lin'), ('k_aKG', 'k_aKG_removal', 1.0, 4.0, 'lin'), ('V_NAT8L', 'Vmax_NAT8L', 5.0, 100.0, 'log'), ('IC50_NAA', 'IC50_NAA', 0.5, 1.5, 'lin'), ('IC50_CoA', 'IC50_CoA', 0.2, 0.8, 'lin'), ('Keq', 'Keq_AAT', 5.0, 8.0, 'lin'), ('Km_AAT_OAA', 'Km_AAT_OAA', 0.03, 0.1, 'lin'), ('k_NAA', 'k_NAA_export', 0.005, 0.02, 'log')]
    n_params = len(param_ranges)
    sampler = qmc.LatinHypercube(d=n_params, seed=seed)
    samples = sampler.random(n=N)
    reliefs = np.zeros(N)
    aat_on_arr = np.zeros(N)
    aat_off_arr = np.zeros(N)
    asp_on_arr = np.zeros(N)
    naa_on_arr = np.zeros(N)
    gamma_ratio_on = np.zeros(N)
    gamma_ratio_off = np.zeros(N)
    convergence_on = []
    convergence_off = []
    parameter_sets = []
    for i in range(N):
        p = PARAMS.copy()
        for j, (name, key, lo, hi, scale) in enumerate(param_ranges):
            u = samples[i, j]
            if scale == 'log':
                val = lo * (hi / lo) ** u
            else:
                val = lo + (hi - lo) * u
            p[key] = val
        try:
            sol_on = run(p, INIT, nat8l_on=True, t_end=1000, n_pts=500)
            c_on, f_on = steady_state(sol_on, p, True)
            sol_off = run(p, INIT, nat8l_on=False, t_end=1000, n_pts=500)
            c_off, f_off = steady_state(sol_off, p, False)
            parameter_sets.append(to_builtin(p))
            convergence_on.append(to_builtin(sol_on.solver_metadata))
            convergence_off.append(to_builtin(sol_off.solver_metadata))
            if not sol_on.solver_metadata['steady_state_success'] or not sol_off.solver_metadata['steady_state_success']:
                reliefs[i] = np.nan
                continue
            reliefs[i] = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
            aat_on_arr[i] = f_on['v_AAT']
            aat_off_arr[i] = f_off['v_AAT']
            asp_on_arr[i] = c_on['Asp']
            naa_on_arr[i] = c_on['NAA']
            G_on = c_on['Asp'] * c_on['aKG'] / (p['Glu'] * p['OAA'])
            G_off = c_off['Asp'] * c_off['aKG'] / (p['Glu'] * p['OAA'])
            gamma_ratio_on[i] = G_on / p['Keq_AAT']
            gamma_ratio_off[i] = G_off / p['Keq_AAT']
        except Exception:
            parameter_sets.append(to_builtin(p))
            convergence_on.append({'steady_state_success': False, 'failure_message': 'exception'})
            convergence_off.append({'steady_state_success': False, 'failure_message': 'exception'})
            reliefs[i] = np.nan
    valid = ~np.isnan(reliefs)
    r = reliefs[valid]
    q25, q75 = np.percentile(r, [25, 75])
    return {'reliefs': reliefs, 'median': float(np.median(r)), 'iqr': [float(q25), float(q75)], 'p_gt_10': float(np.mean(r > 10)), 'p_gt_20': float(np.mean(r > 20)), 'p_gt_30': float(np.mean(r > 30)), 'aat_on': aat_on_arr, 'aat_off': aat_off_arr, 'asp_on': asp_on_arr, 'naa_on': naa_on_arr, 'gamma_ratio_on': gamma_ratio_on, 'gamma_ratio_off': gamma_ratio_off, 'parameter_sets': parameter_sets, 'convergence_on': convergence_on, 'convergence_off': convergence_off}

def sim12_mm_aralar_check():
    """Compare first-order vs Michaelis-Menten Aralar1 transport."""

    def odes_mm_aralar(t, y, p, nat8l_on, Km_aralar, Vmax_aralar):
        """ODE with Michaelis-Menten Aralar1 instead of first-order."""
        Asp, aKG, NAA = [max(yi, 0) for yi in y]
        J_AAT = v_AAT(Asp, aKG, p)
        J_NAT8L = v_NAT8L_full(Asp, NAA, p) if nat8l_on else 0.0
        J_Asp_export = Vmax_aralar * Asp / (Km_aralar + Asp)
        J_aKG_removal = p['k_aKG_removal'] * aKG
        J_NAA_export = p['k_NAA_export'] * NAA
        dAsp = J_AAT - J_NAT8L - J_Asp_export
        daKG = J_AAT - J_aKG_removal
        dNAA = J_NAT8L - J_NAA_export
        return [dAsp, daKG, dNAA]
    Km_values = [0.5, 2.0]
    results = {}
    sol_on = run(PARAMS, INIT, nat8l_on=True)
    c_on_fo, f_on_fo = steady_state(sol_on, PARAMS, True)
    sol_off = run(PARAMS, INIT, nat8l_on=False)
    c_off_fo, f_off_fo = steady_state(sol_off, PARAMS, False)
    relief_fo = compute_relief_pct(f_on_fo['v_AAT'], f_off_fo['v_AAT'])
    results['first_order'] = {'Asp_on': c_on_fo['Asp'], 'v_AAT_on': f_on_fo['v_AAT'], 'Asp_off': c_off_fo['Asp'], 'v_AAT_off': f_off_fo['v_AAT'], 'relief': relief_fo}
    for Km in Km_values:
        Asp_ref = c_on_fo['Asp']
        flux_ref = PARAMS['k_Asp_export'] * Asp_ref
        Vmax_aralar = flux_ref * (Km + Asp_ref) / Asp_ref
        y0 = [INIT['Asp'], INIT['aKG'], INIT['NAA']]
        sol_on = integrate_to_steady_state(odes_mm_aralar, y0, ode_args=(PARAMS, True, Km, Vmax_aralar), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
        Asp_on = sol_on.y[0, -1]
        aKG_on = sol_on.y[1, -1]
        NAA_on = sol_on.y[2, -1]
        vAAT_on = v_AAT(Asp_on, aKG_on, PARAMS)
        sol_off = integrate_to_steady_state(odes_mm_aralar, y0, ode_args=(PARAMS, False, Km, Vmax_aralar), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
        Asp_off = sol_off.y[0, -1]
        aKG_off = sol_off.y[1, -1]
        vAAT_off = v_AAT(Asp_off, aKG_off, PARAMS)
        relief_mm = compute_relief_pct(vAAT_on, vAAT_off)
        results[f'Km_{Km}'] = {'Km': Km, 'Vmax': Vmax_aralar, 'Asp_on': Asp_on, 'v_AAT_on': vAAT_on, 'Asp_off': Asp_off, 'v_AAT_off': vAAT_off, 'relief': relief_mm}
    return results

def sim13_low_affinity_akg():
    """Re-run baseline with low-affinity αKG kinetic parameters."""
    configs = {'high_affinity': {'Km_AAT_aKG': 0.64, 'Vmax_AAT_f': 1615.0}, 'low_affinity': {'Km_AAT_aKG': 3.92, 'Vmax_AAT_f': 1615.0}}
    results = {}
    for name, overrides in configs.items():
        p = PARAMS.copy()
        p.update(overrides)
        sol_on = run(p, INIT, nat8l_on=True)
        c_on, f_on = steady_state(sol_on, p, True)
        sol_off = run(p, INIT, nat8l_on=False)
        c_off, f_off = steady_state(sol_off, p, False)
        G_on = c_on['Asp'] * c_on['aKG'] / (p['Glu'] * p['OAA'])
        relief = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
        results[name] = {'Asp_on': c_on['Asp'] * 1000, 'aKG_on': c_on['aKG'] * 1000, 'NAA_on': c_on['NAA'], 'v_AAT_on': f_on['v_AAT'], 'v_NAT8L_on': f_on['v_NAT8L'], 'Gamma_Keq': G_on / p['Keq_AAT'], 'relief': relief}
    return results

def sim14_vnat8l_credibility():
    """Sweep NAT8L capacity from 2.25 to 90 nmol/min/mg."""
    vnat8l_range = np.logspace(np.log10(2.25), np.log10(90), 40)
    reliefs = np.zeros(len(vnat8l_range))
    aat_on_arr = np.zeros(len(vnat8l_range))
    asp_on_arr = np.zeros(len(vnat8l_range))
    naa_on_arr = np.zeros(len(vnat8l_range))
    for i, vnat in enumerate(vnat8l_range):
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = vnat
        sol_on = run(p, INIT, nat8l_on=True)
        c_on, f_on = steady_state(sol_on, p, True)
        sol_off = run(p, INIT, nat8l_on=False)
        _, f_off = steady_state(sol_off, p, False)
        reliefs[i] = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
        aat_on_arr[i] = f_on['v_AAT']
        asp_on_arr[i] = c_on['Asp'] * 1000
        naa_on_arr[i] = c_on['NAA']
    return (vnat8l_range, reliefs, aat_on_arr, asp_on_arr, naa_on_arr)

def sim15_dynamic_oaa():
    """Extend model with dynamic OAA: add MDH2 (reversible) and CS (irreversible)."""
    OAA_PARAMS = {'Vf_MDH': 50.0, 'Km_Mal_MDH': 0.2, 'Km_OAA_MDH': 0.02, 'Keq_MDH': 1e-05, 'Vmax_CS': 14.5, 'Km_OAA_CS': 0.005, 'Km_AcCoA_CS': 0.01, 'Malate': 0.3}

    def odes_dynamic_oaa(t, y, p, op, nat8l_on):
        """4-species ODE: [Asp, aKG, NAA, OAA]."""
        Asp, aKG, NAA, OAA = [max(yi, 1e-15) for yi in y]
        p_dyn = p.copy()
        p_dyn['OAA'] = OAA
        J_AAT = v_AAT(Asp, aKG, p_dyn)
        J_NAT8L = v_NAT8L_full(Asp, NAA, p_dyn) if nat8l_on else 0.0
        J_Asp_export = p['k_Asp_export'] * Asp
        J_aKG_removal = p['k_aKG_removal'] * aKG
        J_NAA_export = p['k_NAA_export'] * NAA
        Mal = op['Malate']
        J_MDH = op['Vf_MDH'] * (Mal / op['Km_Mal_MDH'] - OAA / (op['Km_OAA_MDH'] * op['Keq_MDH'])) / (1 + Mal / op['Km_Mal_MDH'] + OAA / op['Km_OAA_MDH'])
        AcCoA = p['AcCoA']
        J_CS = op['Vmax_CS'] * OAA * AcCoA / ((op['Km_OAA_CS'] + OAA) * (op['Km_AcCoA_CS'] + AcCoA))
        dAsp = J_AAT - J_NAT8L - J_Asp_export
        daKG = J_AAT - J_aKG_removal
        dNAA = J_NAT8L - J_NAA_export
        dOAA = J_MDH - J_CS - J_AAT
        return [dAsp, daKG, dNAA, dOAA]
    op = OAA_PARAMS.copy()
    y0 = [INIT['Asp'], INIT['aKG'], INIT['NAA'], 0.00016]

    def integrate_dynamic_branch(nat8l_on):
        """Use LSODA first, then fall back to stiff solvers if needed."""
        solver_attempts = [('LSODA', STEADY_STATE_T_MAX_MIN), ('BDF', max(STEADY_STATE_T_MAX_MIN, 2000.0)), ('Radau', max(STEADY_STATE_T_MAX_MIN, 2000.0))]
        branch_label = 'ON' if nat8l_on else 'OFF'
        last_sol = None
        for attempt_idx, (method, t_max) in enumerate(solver_attempts):
            sol = integrate_to_steady_state(odes_dynamic_oaa, y0, ode_args=(PARAMS, op, nat8l_on), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=t_max, method=method, rtol=1e-10, atol=1e-14)
            metadata = dict(sol.solver_metadata)
            metadata['primary_solver'] = solver_attempts[0][0]
            metadata['solver_method'] = method
            metadata['solver_attempt'] = attempt_idx + 1
            metadata['solver_fallback_used'] = attempt_idx > 0
            sol.solver_metadata = metadata
            last_sol = sol
            if sol.success:
                return sol
        return last_sol
    sol_on = integrate_dynamic_branch(True)
    sol_off = integrate_dynamic_branch(False)
    Asp_on, aKG_on, NAA_on, OAA_on = [sol_on.y[i, -1] for i in range(4)]
    Asp_off, aKG_off, NAA_off, OAA_off = [sol_off.y[i, -1] for i in range(4)]
    p_on = PARAMS.copy()
    p_on['OAA'] = OAA_on
    vAAT_on = v_AAT(Asp_on, aKG_on, p_on)
    p_off = PARAMS.copy()
    p_off['OAA'] = OAA_off
    vAAT_off = v_AAT(Asp_off, aKG_off, p_off)
    relief_dyn = compute_relief_pct(vAAT_on, vAAT_off)
    sol_clamp_on = run(PARAMS, INIT, nat8l_on=True)
    _, f_clamp_on = steady_state(sol_clamp_on, PARAMS, True)
    sol_clamp_off = run(PARAMS, INIT, nat8l_on=False)
    _, f_clamp_off = steady_state(sol_clamp_off, PARAMS, False)
    relief_clamp = compute_relief_pct(f_clamp_on['v_AAT'], f_clamp_off['v_AAT'])
    return {'dynamic': {'Asp_on': Asp_on, 'OAA_on': OAA_on, 'vAAT_on': vAAT_on, 'Asp_off': Asp_off, 'OAA_off': OAA_off, 'vAAT_off': vAAT_off, 'relief': relief_dyn, 'integration_on': to_builtin(sol_on.solver_metadata), 'integration_off': to_builtin(sol_off.solver_metadata)}, 'clamped': {'relief': relief_clamp}}

def sim16_two_compartment():
    """Two-compartment model: mitochondrial ASPNAT vs simulated extra-mitochondrial sink."""
    TC_PARAMS = {'k_aralar': 1.0, 'Vmax_GOT1_f': 500.0, 'Km_GOT1_Asp': 2.0, 'Km_GOT1_aKG': 0.64, 'Km_GOT1_Glu': 8.9, 'Km_GOT1_OAA': 0.05, 'Keq_GOT1': 6.6, 'Glu_c': 10.0, 'OAA_c': 0.01, 'AcCoA_c': 0.014, 'CoA_c': 0.026, 'k_aKG_exchange': 0.5, 'k_Asp_c_consumption': 0.1, 'k_NAA_c_export': 0.005}

    def odes_two_compartment(t, y, p, tp, nat8l_on, nat8l_location='mito'):
        """6-species ODE: [Asp_m, aKG_m, NAA_m, Asp_c, aKG_c, NAA_c]."""
        Asp_m, aKG_m, NAA_m, Asp_c, aKG_c, NAA_c = [max(yi, 0) for yi in y]
        J_AAT = v_AAT(Asp_m, aKG_m, p)
        if nat8l_on and nat8l_location == 'mito':
            J_NAT8L_m = v_NAT8L_full(Asp_m, NAA_m, p)
        else:
            J_NAT8L_m = 0.0
        J_aralar = tp['k_aralar'] * Asp_m
        J_aKG_m_removal = p['k_aKG_removal'] * aKG_m
        J_NAA_m_export = p['k_NAA_export'] * NAA_m
        Vf_c = tp['Vmax_GOT1_f']
        Ka, Kb = (tp['Km_GOT1_Glu'], tp['Km_GOT1_OAA'])
        Kp, Kq = (tp['Km_GOT1_aKG'], tp['Km_GOT1_Asp'])
        Keq_c = tp['Keq_GOT1']
        Glu_c, OAA_c = (tp['Glu_c'], tp['OAA_c'])
        Vr_c = Vf_c * Kp * Kq / (Ka * Kb * Keq_c)
        num_c = Vf_c * Glu_c * OAA_c / (Ka * Kb) - Vr_c * Asp_c * aKG_c / (Kp * Kq)
        den_c = (1 + Glu_c / Ka + Asp_c / Kq) * (1 + OAA_c / Kb + aKG_c / Kp)
        J_GOT1 = num_c / max(den_c, 1e-15)
        if nat8l_on and nat8l_location == 'cyto':
            sat_Asp_c = Asp_c / (p['Km_NAT8L_Asp'] + Asp_c)
            sat_AcCoA_c = tp['AcCoA_c'] / (p['Km_NAT8L_AcCoA'] + tp['AcCoA_c'])
            inh_NAA_c = 1.0 / (1.0 + NAA_c / p['IC50_NAA'])
            inh_CoA_c = 1.0 / (1.0 + tp['CoA_c'] / p['IC50_CoA'])
            J_NAT8L_c = p['Vmax_NAT8L'] * sat_Asp_c * sat_AcCoA_c * inh_NAA_c * inh_CoA_c
        else:
            J_NAT8L_c = 0.0
        J_aKG_exchange = tp['k_aKG_exchange'] * aKG_c
        J_Asp_c_consumption = tp['k_Asp_c_consumption'] * Asp_c
        J_NAA_c_export = tp['k_NAA_c_export'] * NAA_c
        dAsp_m = J_AAT - J_NAT8L_m - J_aralar
        daKG_m = J_AAT - J_aKG_m_removal + J_aKG_exchange
        dNAA_m = J_NAT8L_m - J_NAA_m_export
        dAsp_c = J_aralar + J_GOT1 - J_NAT8L_c - J_Asp_c_consumption
        daKG_c = J_GOT1 - J_aKG_exchange
        dNAA_c = J_NAT8L_c - J_NAA_c_export
        return [dAsp_m, daKG_m, dNAA_m, dAsp_c, daKG_c, dNAA_c]
    tp = TC_PARAMS.copy()
    y0 = [0.05, 0.05, 0.01, 1.5, 0.05, 3.5]
    t_eval = np.linspace(0, 2000, 10000)
    results = {}
    for location in ['mito', 'cyto']:
        sol_on = integrate_to_steady_state(odes_two_compartment, y0, ode_args=(PARAMS, tp, True, location), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
        sol_off = integrate_to_steady_state(odes_two_compartment, y0, ode_args=(PARAMS, tp, False, location), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
        Asp_m_on, aKG_m_on = (sol_on.y[0, -1], sol_on.y[1, -1])
        Asp_m_off, aKG_m_off = (sol_off.y[0, -1], sol_off.y[1, -1])
        vAAT_on = v_AAT(Asp_m_on, aKG_m_on, PARAMS)
        vAAT_off = v_AAT(Asp_m_off, aKG_m_off, PARAMS)
        relief = compute_relief_pct(vAAT_on, vAAT_off)
        results[location] = {'Asp_m_on': Asp_m_on, 'aKG_m_on': aKG_m_on, 'NAA_m_on': sol_on.y[2, -1], 'Asp_c_on': sol_on.y[3, -1], 'NAA_c_on': sol_on.y[5, -1], 'vAAT_on': vAAT_on, 'vAAT_off': vAAT_off, 'relief': relief, 'sol_on': sol_on, 'sol_off': sol_off, 'integration_on': to_builtin(sol_on.solver_metadata), 'integration_off': to_builtin(sol_off.solver_metadata)}
    k_aralar_vals = np.linspace(0.1, 5.0, 30)
    relief_mito_arr = np.zeros(len(k_aralar_vals))
    relief_cyto_arr = np.zeros(len(k_aralar_vals))
    for idx, k_ar in enumerate(k_aralar_vals):
        tp_var = TC_PARAMS.copy()
        tp_var['k_aralar'] = k_ar
        for loc_idx, location in enumerate(['mito', 'cyto']):
            s_on = integrate_to_steady_state(odes_two_compartment, y0, ode_args=(PARAMS, tp_var, True, location), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
            s_off = integrate_to_steady_state(odes_two_compartment, y0, ode_args=(PARAMS, tp_var, False, location), deriv_tol=STEADY_STATE_DERIV_TOL, t_chunk=1000.0, t_max=STEADY_STATE_T_MAX_MIN, method='LSODA', rtol=1e-10, atol=1e-13)
            if not s_on.solver_metadata['steady_state_success'] or not s_off.solver_metadata['steady_state_success']:
                r = np.nan
            else:
                v_on = v_AAT(s_on.y[0, -1], s_on.y[1, -1], PARAMS)
                v_off = v_AAT(s_off.y[0, -1], s_off.y[1, -1], PARAMS)
                r = compute_relief_pct(v_on, v_off)
            if loc_idx == 0:
                relief_mito_arr[idx] = r
            else:
                relief_cyto_arr[idx] = r
    results['aralar_sweep'] = {'k_aralar_min_inv': k_aralar_vals, 'relief_mito_pct': relief_mito_arr, 'relief_cyto_pct': relief_cyto_arr}
    return results

def serialize_sim16_results(tc_results):
    """Extract numerical trajectories and fluxes from the two-compartment run."""
    payload = {}
    for location in ['mito', 'cyto']:
        location_results = tc_results[location]
        sol_on = location_results['sol_on']
        sol_off = location_results['sol_off']
        payload[location] = {'vAAT_on': location_results['vAAT_on'], 'vAAT_off': location_results['vAAT_off'], 'relief': location_results['relief'], 'Asp_m_on': location_results['Asp_m_on'], 'aKG_m_on': location_results['aKG_m_on'], 'Asp_c_on': location_results['Asp_c_on'], 'NAA_m_on': location_results['NAA_m_on'], 'NAA_c_on': location_results['NAA_c_on'], 'timecourse': {'t_on_min': sol_on.t, 'Asp_m_on_uM': sol_on.y[0] * 1000, 'Asp_c_on_uM': sol_on.y[3] * 1000, 't_off_min': sol_off.t, 'Asp_m_off_uM': sol_off.y[0] * 1000, 'Asp_c_off_uM': sol_off.y[3] * 1000}, 'integration_on': location_results['integration_on'], 'integration_off': location_results['integration_off']}
    payload['aralar_sweep'] = tc_results['aralar_sweep']
    return payload

def sim17_flux_justification():
    """Compute baseline fluxes implied by the first-order removal coefficients."""
    sol = run(PARAMS, INIT, nat8l_on=True)
    c, f = steady_state(sol, PARAMS, True)
    Asp_ss = c['Asp']
    aKG_ss = c['aKG']
    J_aralar = PARAMS['k_Asp_export'] * Asp_ss
    J_aKGDH = PARAMS['k_aKG_removal'] * aKG_ss
    j_naa_val = PARAMS['k_NAA_export'] * c['NAA']
    return {'k_export': PARAMS['k_Asp_export'], 'k_aKG': PARAMS['k_aKG_removal'], 'J_aralar': J_aralar, 'J_aKGDH': J_aKGDH, 'Asp_ss': Asp_ss, 'aKG_ss': aKG_ss, 'integration': to_builtin(sol.solver_metadata)}

def sim18_oaa_accoa_decoupling():
    """Separate substrate-supported NAT8L flux from relative AAT relief."""
    oaa_vals = np.logspace(-5, -2.0, 31)
    accoa_vals = np.logspace(-3, -1.0, 31)
    shape = (len(oaa_vals), len(accoa_vals))
    nat8l_flux = np.zeros(shape)
    naa_export = np.zeros(shape)
    asp_export_on = np.zeros(shape)
    asp_export_off = np.zeros(shape)
    residual_asp_export_pct = np.zeros(shape)
    aat_on = np.zeros(shape)
    aat_off = np.zeros(shape)
    absolute_aat_gain = np.zeros(shape)
    relative_relief = np.zeros(shape)

    def evaluate_point(oaa, accoa):
        p = PARAMS.copy()
        p['OAA'] = oaa
        p['AcCoA'] = accoa
        sol_on = run(p, INIT, True, t_end=1000)
        c_on, f_on = steady_state(sol_on, p, True)
        sol_off = run(p, INIT, False, t_end=1000)
        _, f_off = steady_state(sol_off, p, False)
        residual_pct = f_on['v_Asp_export'] / f_off['v_Asp_export'] * 100.0 if abs(f_off['v_Asp_export']) > 1e-12 else np.nan
        return {'v_NAT8L': f_on['v_NAT8L'], 'v_NAA_export': p['k_NAA_export'] * c_on['NAA'], 'v_Asp_export_on': f_on['v_Asp_export'], 'v_Asp_export_off': f_off['v_Asp_export'], 'residual_asp_export_pct': residual_pct, 'v_AAT_on': f_on['v_AAT'], 'v_AAT_off': f_off['v_AAT'], 'absolute_aat_gain': f_on['v_AAT'] - f_off['v_AAT'], 'relative_relief': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']), 'Asp_on_uM': c_on['Asp'] * 1000.0, 'NAA_on_mM': c_on['NAA']}
    for i, oaa in enumerate(oaa_vals):
        for j, accoa in enumerate(accoa_vals):
            point = evaluate_point(oaa, accoa)
            nat8l_flux[i, j] = point['v_NAT8L']
            naa_export[i, j] = point['v_NAA_export']
            asp_export_on[i, j] = point['v_Asp_export_on']
            asp_export_off[i, j] = point['v_Asp_export_off']
            residual_asp_export_pct[i, j] = point['residual_asp_export_pct']
            aat_on[i, j] = point['v_AAT_on']
            aat_off[i, j] = point['v_AAT_off']
            absolute_aat_gain[i, j] = point['absolute_aat_gain']
            relative_relief[i, j] = point['relative_relief']
    summary_points = []
    for oaa_nm in [10.0, 160.0, 10000.0]:
        for accoa_um in [1.0, 14.0, 100.0]:
            point = evaluate_point(oaa_nm / 1000000.0, accoa_um / 1000.0)
            point.update({'OAA_nM': oaa_nm, 'AcCoA_uM': accoa_um})
            summary_points.append(point)
    return {'oaa_nM': oaa_vals * 1000000.0, 'accoa_uM': accoa_vals * 1000.0, 'nat8l_flux': nat8l_flux, 'naa_export_proxy': naa_export, 'asp_export_on': asp_export_on, 'asp_export_off': asp_export_off, 'residual_asp_export_pct': residual_asp_export_pct, 'aat_on': aat_on, 'aat_off': aat_off, 'absolute_aat_gain': absolute_aat_gain, 'relative_relief': relative_relief, 'summary_points': summary_points}

def run_all_simulations():
    """Run all 18 analyses and return the results and full LHS sample outputs."""
    results = {}
    c_on, f_on, c_off, f_off = sim1_nat8l_onoff()
    results['sim1'] = {'concs_on': c_on, 'fluxes_on': f_on, 'concs_off': c_off, 'fluxes_off': f_off, 'relief_pct': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])}
    k_exp, aat_on, aat_off, rel2, nat8l_f2 = sim2_aralar_nat8l_interaction()
    results['sim2'] = {'k_export': k_exp, 'aat_on': aat_on, 'aat_off': aat_off, 'nat8l_flux': nat8l_f2, 'relief': rel2}
    oaa_r, aat_on3, aat_off3, rel3 = sim3_oaa_dose_response()
    results['sim3'] = {'oaa_nM': oaa_r * 1000000.0, 'aat_on': aat_on3, 'aat_off': aat_off3, 'relief': rel3}
    accoa_r, aat_on4, aat_off4, rel4, nat_f4 = sim4_accoa_dose_response()
    results['sim4'] = {'accoa_uM': accoa_r * 1000, 'aat_on': aat_on4, 'aat_off': aat_off4, 'nat8l_flux': nat_f4, 'relief': rel4}
    sens = sim5_sensitivity()
    results['sim5'] = sens
    fr6, aat6, nat6, asp6, naa6 = sim6_nat8l_titration()
    results['sim6'] = {'nat8l_pct': fr6 * 100, 'aat_flux': aat6, 'nat8l_flux': nat6, 'asp_ss_uM': asp6 * 1000, 'naa_ss_mM': naa6}
    oaa_v, k_v, rmap = sim7_oaa_aralar_heatmap()
    results['sim7'] = {'oaa_nM': oaa_v * 1000000.0, 'k_export': k_v, 'relief_map': rmap}
    results['sim8'] = sim8_phase_plane()
    fracs9, ei_tit, oaa9, ei_oaa_on, ei_oaa_off = sim9_energetic_ratios()
    results['sim9'] = {'nat8l_pct': fracs9 * 100, 'mas_support_pct': ei_tit['mas_support_fraction'] * 100, 'atp_from_aat': ei_tit['atp_from_aat'], 'accoa_drain_pct': ei_tit['accoa_drain_pct'], 'accoa_coa_eff': ei_tit['accoa_coa_ratio_eff']}
    ei_on10, ei_off10, f_on10, f_off10 = sim10_energetic_comparison()
    results['sim10'] = {'on': ei_on10, 'off': ei_off10, 'fluxes_on': f_on10, 'fluxes_off': f_off10}
    lhs_results = sim11_global_uncertainty(N=5000)
    valid_lhs = lhs_results['reliefs'][~np.isnan(lhs_results['reliefs'])]
    results['sim11'] = {'median_relief': lhs_results['median'], 'iqr': lhs_results['iqr'], 'p_gt_10': lhs_results['p_gt_10'], 'p_gt_20': lhs_results['p_gt_20'], 'p_gt_30': lhs_results['p_gt_30'], 'n_valid': int(len(valid_lhs)), 'negative_count': int(np.sum(valid_lhs < 0)), 'parameter_sets': lhs_results['parameter_sets'], 'convergence_on': lhs_results['convergence_on'], 'convergence_off': lhs_results['convergence_off']}
    mm_results = sim12_mm_aralar_check()
    results['sim12'] = mm_results
    akg_results = sim13_low_affinity_akg()
    results['sim13'] = akg_results
    vnat_range, vnat_reliefs, vnat_aat, vnat_asp, vnat_naa = sim14_vnat8l_credibility()
    results['sim14'] = {'vnat8l_range': vnat_range, 'reliefs': vnat_reliefs, 'aat_on': vnat_aat, 'asp_on_uM': vnat_asp, 'naa_on_mM': vnat_naa}
    dyn_oaa_results = sim15_dynamic_oaa()
    results['sim15'] = dyn_oaa_results
    tc_results = sim16_two_compartment()
    results['sim16'] = serialize_sim16_results(tc_results)
    flux_results = sim17_flux_justification()
    results['sim17'] = flux_results
    decoupling_results = sim18_oaa_accoa_decoupling()
    results['sim18'] = decoupling_results
    results['sim9'].update({'titration_indices': ei_tit, 'oaa_nM': oaa9 * 1000000.0, 'oaa_on': ei_oaa_on, 'oaa_off': ei_oaa_off})
    return (results, lhs_results)
