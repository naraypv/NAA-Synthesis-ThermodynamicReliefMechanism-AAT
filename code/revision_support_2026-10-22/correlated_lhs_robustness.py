# Author: Narayanan Puthillathu
"""Independent and correlated parameter sampling for the mitochondrial model."""

import numpy as np

from mitochondrial_aspartate_node import (
    INIT,
    PARAMS,
    compute_relief_pct,
    run,
    steady_state,
    to_builtin,
)


PARAM_DEFS = [
    ('OAA', 'OAA', 50e-6, 500e-6, 'log'),
    ('AcCoA', 'AcCoA', 0.005, 0.050, 'log'),
    ('k_export', 'k_Asp_export', 0.3, 3.0, 'lin'),
    ('k_aKG', 'k_aKG_removal', 1.0, 4.0, 'lin'),
    ('V_NAT8L', 'Vmax_NAT8L', 5.0, 100.0, 'log'),
    ('IC50_NAA', 'IC50_NAA', 0.5, 1.5, 'lin'),
    ('IC50_CoA', 'IC50_CoA', 0.2, 0.8, 'lin'),
    ('Keq', 'Keq_AAT', 5.0, 8.0, 'lin'),
    ('Km_AAT_OAA', 'Km_AAT_OAA', 0.030, 0.100, 'lin'),
    ('k_NAA', 'k_NAA_export', 0.005, 0.02, 'log'),
]
N_PARAMS = len(PARAM_DEFS)
IDX_OAA, IDX_ACCOA, IDX_KEXPORT = 0, 1, 2


def generate_lhs_base(N, n_params, rng):
    variates = np.zeros((N, n_params))
    for j in range(n_params):
        perm = rng.permutation(N)
        variates[:, j] = (perm + rng.uniform(size=N)) / N
    return variates


def map_variate(u, lo, hi, scale):
    return lo * (hi / lo) ** u if scale == 'log' else lo + (hi - lo) * u


def build_params(variates):
    N = variates.shape[0]
    values = np.zeros_like(variates)
    for j, (_, _, lo, hi, scale) in enumerate(PARAM_DEFS):
        for i in range(N):
            values[i, j] = map_variate(variates[i, j], lo, hi, scale)
    return values


def _evaluate_parameter_sets(param_values):
    N = param_values.shape[0]
    relief = np.full(N, np.nan)
    branches = []
    failures = []
    for i in range(N):
        try:
            p = PARAMS.copy()
            for j, (_, key, _, _, _) in enumerate(PARAM_DEFS):
                p[key] = param_values[i, j]
            sol_on = run(p, INIT.copy(), nat8l_on=True, t_end=1000, n_pts=500)
            conc_on, flux_on = steady_state(sol_on, p, nat8l_on=True)
            branches.append({
                'sample_1based': i + 1,
                'parameters': p.copy(),
                'ON': True,
                'concentrations': conc_on,
                'fluxes': flux_on,
                'convergence': sol_on.solver_metadata,
            })
            sol_off = run(p, INIT.copy(), nat8l_on=False, t_end=1000, n_pts=500)
            conc_off, flux_off = steady_state(sol_off, p, nat8l_on=False)
            branches.append({
                'sample_1based': i + 1,
                'parameters': p.copy(),
                'ON': False,
                'concentrations': conc_off,
                'fluxes': flux_off,
                'convergence': sol_off.solver_metadata,
            })
            relief[i] = compute_relief_pct(flux_on['v_AAT'], flux_off['v_AAT'])
        except Exception as exc:
            failures.append({'sample_1based': i + 1, 'error': type(exc).__name__})
    return relief, branches, failures


def compute_relief(param_values):
    """Return the paired ASPNAT ON/OFF relief for each parameter set."""
    relief, _, _ = _evaluate_parameter_sets(param_values)
    return relief


def _summarize(relief):
    valid = relief[~np.isnan(relief)]
    if len(valid) == 0:
        return {'valid_samples': 0}
    return {
        'valid_samples': len(valid),
        'median': np.median(valid),
        'quartiles': np.percentile(valid, [25, 75]),
        'mean': np.mean(valid),
        'standard_deviation': np.std(valid),
        'minimum': np.min(valid),
        'maximum': np.max(valid),
        'percent_above_10': np.mean(valid > 10) * 100,
        'percent_above_20': np.mean(valid > 20) * 100,
        'negative_samples': np.sum(valid < 0),
    }


def _scenario(variates, rank_correlations):
    values = build_params(variates)
    relief, branches, failures = _evaluate_parameter_sets(values)
    return to_builtin({
        'parameter_names': [key for _, key, _, _, _ in PARAM_DEFS],
        'sampled_values': values,
        'relative_relief_percent': [
            None if np.isnan(value) else value for value in relief
        ],
        'rank_correlations': rank_correlations,
        'summary': _summarize(relief),
        'branches': branches,
        'failures': failures,
    })


def run_covariance_simulations(n_samples=1000, seed=123):
    """Run independent sampling and two imposed covariance scenarios.

    Scenario A anticorrelates OAA and acetyl-CoA. Scenario B also correlates
    OAA with aspartate export. Transformed dimensions are not stratified LHS.
    """
    N = n_samples
    SEED = seed
    noise_std = 0.08

    rng = np.random.default_rng(SEED)
    var_indep = generate_lhs_base(N, N_PARAMS, rng)
    independent = _scenario(var_indep, {})

    rng_a = np.random.default_rng(SEED)
    var_a = generate_lhs_base(N, N_PARAMS, rng_a)
    noise = rng_a.normal(0, noise_std, size=N)
    var_a[:, IDX_ACCOA] = np.clip(1.0 - var_a[:, IDX_OAA] + noise, 0.001, 0.999)
    rc = np.corrcoef(np.argsort(np.argsort(var_a[:, IDX_OAA])),
                     np.argsort(np.argsort(var_a[:, IDX_ACCOA])))[0, 1]
    scenario_a = _scenario(var_a, {'OAA_AcCoA': rc})

    rng_b = np.random.default_rng(SEED)
    var_b = generate_lhs_base(N, N_PARAMS, rng_b)
    noise_b = rng_b.normal(0, noise_std, size=N)
    var_b[:, IDX_ACCOA] = np.clip(1.0 - var_b[:, IDX_OAA] + noise_b, 0.001, 0.999)
    indep_k = rng_b.uniform(size=N)
    var_b[:, IDX_KEXPORT] = np.clip(0.5 * var_b[:, IDX_OAA] + 0.5 * indep_k, 0.001, 0.999)
    rc_ac = np.corrcoef(np.argsort(np.argsort(var_b[:, IDX_OAA])),
                        np.argsort(np.argsort(var_b[:, IDX_ACCOA])))[0, 1]
    rc_ke = np.corrcoef(np.argsort(np.argsort(var_b[:, IDX_OAA])),
                        np.argsort(np.argsort(var_b[:, IDX_KEXPORT])))[0, 1]
    scenario_b = _scenario(var_b, {'OAA_AcCoA': rc_ac, 'OAA_export': rc_ke})

    return {
        'Independent': independent,
        'Scenario A': scenario_a,
        'Scenario B': scenario_b,
    }
