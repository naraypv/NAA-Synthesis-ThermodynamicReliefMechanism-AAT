# Author: Narayanan Puthillathu
"""Parameter perturbations of the mitochondrial aspartate model.

Concentrations are in mM and time is in minutes. NAA removal is an
assumed effective clearance process. Energetic quantities are flux-based
indices rather than a complete ATP balance.
"""

import numpy as np
from mitochondrial_aspartate_node import (
    INIT,
    PARAMS,
    compute_energetic_indices,
    compute_relief_pct,
    run,
    steady_state,
    to_builtin,
)


def deficiency_conditions():
    """Compare baseline, ASPNAT loss, reduced NAA clearance, and reduced export."""
    arms = []
    p = PARAMS.copy()
    sol_on = run(p, INIT, nat8l_on=True, t_end=1000)
    sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
    c_on, f_on = steady_state(sol_on, p, True)
    c_off, f_off = steady_state(sol_off, p, False)
    arms.append({
        'label': 'Baseline',
        'asp_uM': c_on['Asp'] * 1000,
        'naa_mM': c_on['NAA'],
        'aat_on': f_on['v_AAT'],
        'aat_off': f_off['v_AAT'],
        'relief_pct': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']),
        'v_nat8l': f_on['v_NAT8L'],
        'convergence_on': sol_on.solver_metadata,
        'convergence_off': sol_off.solver_metadata,
    })
    p = PARAMS.copy()
    p['Vmax_NAT8L'] = 0.0
    sol_on = run(p, INIT, nat8l_on=False, t_end=1000)
    c_arm, f_arm = steady_state(sol_on, p, False)
    p_wt = PARAMS.copy()
    sol_off_wt = run(p_wt, INIT, nat8l_on=False, t_end=1000)
    c_off_wt, f_off_wt = steady_state(sol_off_wt, p_wt, False)
    arms.append({
        'label': 'ASPNAT loss',
        'asp_uM': c_arm['Asp'] * 1000,
        'naa_mM': c_arm['NAA'],
        'aat_on': f_arm['v_AAT'],
        'aat_off': f_off_wt['v_AAT'],
        'relief_pct': compute_relief_pct(f_arm['v_AAT'], f_off_wt['v_AAT']),
        'v_nat8l': 0.0,
        'convergence_on': sol_on.solver_metadata,
        'convergence_off': sol_off_wt.solver_metadata,
    })
    p = PARAMS.copy()
    p['k_NAA_export'] = 0.004
    sol_on = run(p, INIT, nat8l_on=True, t_end=1000)
    sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
    c_on, f_on = steady_state(sol_on, p, True)
    c_off, f_off = steady_state(sol_off, p, False)
    arms.append({
        'label': 'Reduced NAA clearance (0.004 min^-1)',
        'asp_uM': c_on['Asp'] * 1000,
        'naa_mM': c_on['NAA'],
        'aat_on': f_on['v_AAT'],
        'aat_off': f_off['v_AAT'],
        'relief_pct': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']),
        'v_nat8l': f_on['v_NAT8L'],
        'convergence_on': sol_on.solver_metadata,
        'convergence_off': sol_off.solver_metadata,
    })
    aralar_fracs = [1.0, 0.5, 0.26, 0.13]
    aralar_results = []
    for frac in aralar_fracs:
        p = PARAMS.copy()
        p['k_Asp_export'] = PARAMS['k_Asp_export'] * frac
        sol_on = run(p, INIT, nat8l_on=True, t_end=1000)
        sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
        c_on, f_on = steady_state(sol_on, p, True)
        c_off, f_off = steady_state(sol_off, p, False)
        aralar_results.append({
            'frac': frac,
            'asp_uM': c_on['Asp'] * 1000,
            'naa_mM': c_on['NAA'],
            'aat_on': f_on['v_AAT'],
            'aat_off': f_off['v_AAT'],
            'relief_pct': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']),
            'convergence_on': sol_on.solver_metadata,
            'convergence_off': sol_off.solver_metadata,
        })
    aralar_loss_frac = 0.5
    p_arl = PARAMS.copy()
    p_arl['k_Asp_export'] = PARAMS['k_Asp_export'] * aralar_loss_frac
    sol_arl_on = run(p_arl, INIT, nat8l_on=True, t_end=1000)
    sol_arl_off = run(p_arl, INIT, nat8l_on=False, t_end=1000)
    c_arl_on, f_arl_on = steady_state(sol_arl_on, p_arl, True)
    _, f_arl_off = steady_state(sol_arl_off, p_arl, False)
    aralar_loss_summary = {
        'label': 'Reduced AGC1 export (0.5 min^-1)',
        'asp_uM': c_arl_on['Asp'] * 1000,
        'naa_mM': c_arl_on['NAA'],
        'aat_on': f_arl_on['v_AAT'],
        'aat_off': f_arl_off['v_AAT'],
        'relief_pct': compute_relief_pct(f_arl_on['v_AAT'], f_arl_off['v_AAT']),
        'v_nat8l': f_arl_on['v_NAT8L'],
        'convergence_on': sol_arl_on.solver_metadata,
        'convergence_off': sol_arl_off.solver_metadata,
    }
    arms_4 = arms + [aralar_loss_summary]
    for row in arms_4 + aralar_results:
        row['aat_difference'] = row['aat_on'] - row['aat_off']
    return to_builtin({'arms': arms_4, 'aralar_sweep': aralar_results})


def acetyl_coa_capacity_grid():
    """Vary acetyl-CoA concentration and ASPNAT capacity independently."""
    accoa_vals_uM = [1.0, 5.0, 14.0, 50.0, 100.0]
    vmax_fracs = [0.0, 0.05, 0.2, 0.5, 1.0, 1.5, 2.0]
    relief_map = np.zeros((len(accoa_vals_uM), len(vmax_fracs)))
    naa_map = np.zeros_like(relief_map)
    aat_on_map = np.zeros_like(relief_map)
    aat_off_map = np.zeros_like(relief_map)
    for i, accoa_uM in enumerate(accoa_vals_uM):
        for j, frac in enumerate(vmax_fracs):
            p = PARAMS.copy()
            p['AcCoA'] = accoa_uM / 1000.0
            p['Vmax_NAT8L'] = PARAMS['Vmax_NAT8L'] * frac
            sol_on = run(p, INIT, nat8l_on=frac > 0, t_end=1000)
            sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
            c_on, f_on = steady_state(sol_on, p, frac > 0)
            _, f_off = steady_state(sol_off, p, False)
            relief_map[i, j] = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
            naa_map[i, j] = c_on['NAA']
            aat_on_map[i, j] = f_on['v_AAT']
            aat_off_map[i, j] = f_off['v_AAT']
    return to_builtin({
        'acetyl_coa_uM': accoa_vals_uM,
        'capacity_fractions': vmax_fracs,
        'relief_percent': relief_map,
        'naa_mM': naa_map,
        'aat_on': aat_on_map,
        'aat_off': aat_off_map,
        'aat_difference': aat_on_map - aat_off_map,
    })


def capacity_sensitivity():
    """Vary AAT capacity, ASPNAT capacity, and the AGC1 export coefficient."""
    fracs = [0.05, 0.2, 0.5, 1.0, 1.5, 2.0]
    targets = {
        'AAT Vmax (Vmax_AAT_f)': 'Vmax_AAT_f',
        'NAT8L Vmax (Vmax_NAT8L)': 'Vmax_NAT8L',
        'AGC1 export (k_Asp_export)': 'k_Asp_export',
    }
    sens = {k: [] for k in targets}
    for f in fracs:
        for label, key in targets.items():
            p = PARAMS.copy()
            p[key] = PARAMS[key] * f
            sol_on = run(p, INIT, nat8l_on=True, t_end=1000)
            sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
            c_on, f_on = steady_state(sol_on, p, True)
            _, f_off = steady_state(sol_off, p, False)
            r = compute_relief_pct(f_on['v_AAT'], f_off['v_AAT'])
            sens[label].append(r)
    mean_slopes = {}
    for label, vals in sens.items():
        cc = []
        for i in range(len(fracs) - 1):
            if fracs[i + 1] != fracs[i] and vals[i + 1] != 0:
                cc.append((vals[i + 1] - vals[i]) / (np.log(fracs[i + 1]) - np.log(fracs[i])))
        mean_slopes[label] = np.mean(cc) if cc else None
    return to_builtin({
        'capacity_fractions': fracs,
        'relief_percent': sens,
        'mean_relief_log_slope': mean_slopes,
    })


def capacity_clearance_titration():
    """Titrate ASPNAT capacity with baseline and reduced NAA clearance."""
    fracs = np.linspace(0, 3.0, 60)
    aat_f, naa_ss, asp_ss, relief_f = ([], [], [], [])
    for frac in fracs:
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = PARAMS['Vmax_NAT8L'] * frac
        sol_on = run(p, INIT, nat8l_on=frac > 0, t_end=1000)
        sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
        c_on, f_on = steady_state(sol_on, p, frac > 0)
        _, f_off = steady_state(sol_off, p, False)
        aat_f.append(f_on['v_AAT'])
        naa_ss.append(c_on['NAA'])
        asp_ss.append(c_on['Asp'] * 1000)
        relief_f.append(compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']))
    aat_f = np.array(aat_f)
    naa_ss = np.array(naa_ss)
    asp_ss = np.array(asp_ss)
    relief_f = np.array(relief_f)
    aat_asp, naa_asp, relief_asp = ([], [], [])
    for frac in fracs:
        p = PARAMS.copy()
        p['Vmax_NAT8L'] = PARAMS['Vmax_NAT8L'] * frac
        p['k_NAA_export'] = 0.004
        sol_on = run(p, INIT, nat8l_on=frac > 0, t_end=1000)
        sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
        c_on, f_on = steady_state(sol_on, p, frac > 0)
        _, f_off = steady_state(sol_off, p, False)
        aat_asp.append(f_on['v_AAT'])
        naa_asp.append(c_on['NAA'])
        relief_asp.append(compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']))
    return to_builtin({
        'capacity_fractions': fracs,
        'baseline_clearance': {
            'aat_on': aat_f,
            'naa_mM': naa_ss,
            'asp_uM': asp_ss,
            'relief_percent': relief_f,
        },
        'reduced_clearance': {
            'aat_on': aat_asp,
            'naa_mM': naa_asp,
            'relief_percent': relief_asp,
        },
    })


def combined_perturbations():
    """Evaluate single and combined changes in acetyl-CoA, ASPNAT, and export."""
    perturbations = {
        'Baseline': {},
        'Acetyl-CoA 5 µM': {
            'AcCoA': 0.005,
        },
        'ASPNAT OFF': {
            'nat8l_off': True,
        },
        'AGC1 export 0.1 min^-1': {
            'k_Asp_export': 0.1,
        },
        'Acetyl-CoA 5 µM and AGC1 export 0.1 min^-1': {
            'AcCoA': 0.005,
            'k_Asp_export': 0.1,
        },
    }
    results = []
    for label, pert in perturbations.items():
        p = PARAMS.copy()
        nat8l_on = not pert.get('nat8l_off', False)
        if 'AcCoA' in pert:
            p['AcCoA'] = pert['AcCoA']
        if 'k_Asp_export' in pert:
            p['k_Asp_export'] = pert['k_Asp_export']
        sol_on = run(p, INIT, nat8l_on=nat8l_on, t_end=1000)
        sol_off = run(p, INIT, nat8l_on=False, t_end=1000)
        c_on, f_on = steady_state(sol_on, p, nat8l_on)
        _, f_off = steady_state(sol_off, p, False)
        ei_on = compute_energetic_indices(f_on['v_AAT'], f_on['v_NAT8L'], p)
        results.append({
            'label': label,
            'asp_uM': c_on['Asp'] * 1000,
            'aKG_uM': c_on['aKG'] * 1000,
            'naa_mM': c_on['NAA'],
            'aat_on': f_on['v_AAT'],
            'aat_off': f_off['v_AAT'],
            'nat8l_on': f_on['v_NAT8L'],
            'asp_export': f_on['v_Asp_export'],
            'relief_pct': compute_relief_pct(f_on['v_AAT'], f_off['v_AAT']),
            'mas_support': ei_on['mas_support_fraction'] * 100,
            'atp_from_aat': ei_on['atp_from_aat'],
            'accoa_drain': ei_on['accoa_drain_pct'],
            'convergence_on': sol_on.solver_metadata,
            'convergence_off': sol_off.solver_metadata,
        })
    return to_builtin(results)


def run_all_perturbations():
    """Return the numerical results of all five perturbation analyses."""
    return {
        'deficiency_conditions': deficiency_conditions(),
        'acetyl_coa_capacity_grid': acetyl_coa_capacity_grid(),
        'capacity_sensitivity': capacity_sensitivity(),
        'capacity_clearance_titration': capacity_clearance_titration(),
        'combined_perturbations': combined_perturbations(),
    }
