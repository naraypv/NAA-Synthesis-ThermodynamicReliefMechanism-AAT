# Author: Narayanan Puthillathu
"""Native Antimony physiology, serial-reservoir and isotope analysis.

All dynamic states, reaction rates and trajectories are evaluated by Tellurium.
Python enumerates assumptions, fits an observation model through native calls,
maps reference-normalized amounts to tissue measurements and records evidence.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict, replace
from datetime import datetime, timezone
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from runner import (RunConfig, load_model, run_group, run_pair, trajectory,
                    json_safe, log_event, versions, write_json)

MODELS = HERE / 'models'
CORE = HERE.parent / 'models' / 'original' / 'NAA_ReliefValve_runnable.ant'
RESERVOIR = MODELS / 'naa_reservoir_v1.ant'
TRACKING = MODELS / 'naa_reservoir_tracking_v1.ant'
TRACER = MODELS / 'naa_tracer_v1.ant'
FIT_MODEL = MODELS / 'naa_observation_fit_v1.ant'
GRID = {'OAA': [0.00005, 0.00016, 0.0005], 'k_export': [0.3, 1., 3.],
        'k_aKG': [1., 2., 4.], 'Vmax_ASPNAT': [5., 29., 100.],
        'IC50_NAA': [0.5, 0.85, 1.5], 'k_NAA': [0.001, 0.003, 0.01, 0.03, 0.1]}
TAU_EXTERNAL_H = [1., 6., 12., 24., 48.]
RHO_GRID = [1., 3., 10., 30., 100.]
VOLUME_GRID = [0.1, 0.3, 0.6, 0.9]
PRECURSOR_H = [0., 0.5, 1., 2., 6.]
WINDOWS_H = [19., 72., 240.]
N_FIT = 229
CONFIG = RunConfig(residual_scaled=1e-7,
                   horizons=(100000., 300000., 1000000.))
OBSERVABLES = ['Q_over_Keq', 'inhibition_NAA', 'NAA_amount', 'NAA_amount_derivative']
TRACER_OBS = ['fraction_matrix', 'fraction_external', 'fraction_total',
              'labeled_amount', 'labeled_amount_derivative']


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def csv_write(path, rows, fields=None):
    rows = list(rows)
    if fields is None:
        fields = list(dict.fromkeys(k for row in rows for k in row))
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'wt', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(json_safe(row))


def append_jsonl(path, value):
    with Path(path).open('a') as f:
        f.write(json.dumps(json_safe(value), separators=(',', ':'), allow_nan=False) + '\n')


def finite(value):
    return value is not None and math.isfinite(float(value))


def range_of(rows, key):
    values = [float(r[key]) for r in rows if finite(r.get(key))]
    return [min(values), max(values)] if values else None


def source_receipt(out, profile):
    paths = [Path(__file__), HERE / 'build_models.py', HERE / 'benchmarks.json',
             HERE / 'methods.md', HERE / 'model_provenance.json', HERE.parent / 'runner.py', CORE]
    paths += sorted(MODELS.glob('*.ant'))
    root = HERE.parent.parent
    snapshot = out / 'source_snapshot'
    inputs = {}
    for p in paths:
        rel = str(p.relative_to(root))
        target = snapshot / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, target)
        inputs[rel] = digest(p)
    git = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=root, capture_output=True, text=True)
    configuration = {'profile': profile, 'engine': versions(), 'source_sha256': inputs,
        'grid': GRID, 'external_residence_h': TAU_EXTERNAL_H, 'rho_mg_reference_per_g': RHO_GRID,
        'external_volume_mL_per_g': VOLUME_GRID, 'precursor_time_constant_h': PRECURSOR_H,
        'numerical_protocol': asdict(CONFIG), 'volume_reference_uL_per_mg': 1.,
        'geometry_assumption_mL_per_g': 1., 'label_fit_windows_h': WINDOWS_H,
        'label_fit_points_per_window': N_FIT, 'label_fit_weights': 'equal weight on uniformly spaced times including both endpoints',
        'label_fit_target': 'native serial-pool model, not measured experimental data',
        'label_fraction_definition': 'enrichment normalized to the prescribed precursor asymptote, not absolute 13C enrichment',
        'assumption_status': 'Parameter ranges and observation maps are sensitivity assumptions. They are not measured physiological distributions.',
        'git_head': git.stdout.strip() if git.returncode == 0 else None,
        'low_off_threshold_rule': 'one percent of the newly simulated original-model OFF AAT flux',
        'input_design_provenance': 'The pre-existing primitive 1215-case plan and primary observation anchors are retained. All model-dependent fields are recomputed.',
        'independent_physiological_validation': False}
    write_json(out / 'run_configuration.json', configuration)
    return configuration


def off_independence_gate():
    records = []
    for state in [{'Asp': .05, 'aKG': .05, 'NAA': .01, 'NAA_external': .001},
                  {'Asp': .2, 'aKG': .08, 'NAA': 12., 'NAA_external': 5.}]:
        vectors = []
        for inhibition in GRID['IC50_NAA']:
            rr, _ = load_model(RESERVOIR, {'Vmax_ASPNAT': 0., 'IC50_NAA': inhibition},
                               initial=state, config=CONFIG, slot='off_independence')
            vectors.append(np.r_[rr.getReactionRates(), rr.getRatesOfChange()])
        records.append({'state': state, 'native_vectors_identical': all(np.array_equal(vectors[0], x) for x in vectors[1:])})
    assert all(r['native_vectors_identical'] for r in records)
    return {'reason': 'Vmax_ASPNAT=0 makes the ASPNAT reaction identically zero. Its inhibition constant does not enter any other reaction.', 'checks': records}


def flow_scaled(snapshot, stoichiometry, reaction_ids):
    if 'native_rates_of_change' not in snapshot:
        return None
    reaction_rates = np.asarray([snapshot['fluxes'][k] for k in reaction_ids])
    scale = np.abs(stoichiometry) @ np.abs(reaction_rates)
    return float(np.max(np.abs(snapshot['native_rates_of_change']) / np.maximum(scale, 1e-9)))


def matrix_grid(out, profile):
    reference = run_pair(CORE, {'Vmax_ASPNAT': 0.}, {}, config=CONFIG,
                         case_id='original_reference', ledger=out / 'run_ledger.jsonl')
    write_json(out / 'original_reference_native.json', reference)
    if not reference['accepted']:
        raise RuntimeError('Original Antimony reference failed numerical qualification')
    minimum_off = .01 * abs(reference['branches']['off']['fluxes']['J_AAT'])
    write_json(out / 'off_cache_qualification.json', off_independence_gate())
    rr, meta = load_model(RESERVOIR, config=CONFIG, slot='stoichiometric_scale')
    stoichiometry = np.asarray(rr.getFullStoichiometryMatrix())
    reactions = meta['reaction_ids']
    groups = list(itertools.product(GRID['OAA'], GRID['k_export'], GRID['k_aKG'], GRID['k_NAA']))
    if profile == 'smoke':
        groups = [groups[0], (.00016, 1., 2., .01), groups[-1]]
    pairs, endpoints, attempts = [], [], []
    stats = {'groups_attempted': 0, 'unique_off_integrations': 0, 'on_integrations': 0,
             'initial_group_failures': 0, 'successful_group_retries': 0, 'final_group_nonconvergence': 0}
    for gi, (oaa, export, akg, transfer) in enumerate(groups):
        common = {'OAA': oaa, 'k_export': export, 'k_aKG': akg, 'k_NAA': transfer,
                  'external': 10., 'k_clearance': 1 / (12. * 60)}
        branches = {'off': dict(common, Vmax_ASPNAT=0.)}
        for vi, cap in enumerate(GRID['Vmax_ASPNAT']):
            for ii, inhibition in enumerate(GRID['IC50_NAA']):
                branches[f'on_{vi}_{ii}'] = dict(common, Vmax_ASPNAT=cap, IC50_NAA=inhibition)
        group = run_group(RESERVOIR, branches, config=CONFIG, observables=OBSERVABLES,
                          case_id=f'physiology_group_{gi:03d}', ledger=out / 'run_ledger.jsonl')
        append_jsonl(out / 'matrix_groups.jsonl', group)
        stats['groups_attempted'] += 1
        stats['unique_off_integrations'] += 1
        stats['on_integrations'] += len(branches) - 1
        stats['initial_group_failures'] += bool(group['initial_attempt_failed'])
        stats['successful_group_retries'] += bool(group['successful_retry'])
        stats['final_group_nonconvergence'] += not group['accepted']
        for label, endpoint in group['branches'].items():
            endpoint['flow_scaled_residual'] = flow_scaled(endpoint, stoichiometry, reactions)
            row = {'group_id': group['id'], 'branch': label, 'accepted': endpoint['accepted'],
                   'flow_scaled_residual': endpoint['flow_scaled_residual'],
                   'residual': endpoint.get('residual'), 'scaled_residual': endpoint.get('scaled_residual'),
                   'common_horizon_min': group['common_horizon_min'], **branches[label]}
            row.update({f'concentration_{k}_mM': v for k, v in endpoint.get('concentrations', {}).items()})
            row.update({f'flux_{k}_nmol_min_mg': v for k, v in endpoint.get('fluxes', {}).items()})
            endpoints.append(row)
        for attempt in group['attempts']:
            for label in branches:
                attempts.append({'group_id': group['id'], 'branch': label, 'attempt': attempt['index'],
                    'accepted': attempt['accepted'], 'error': attempt.get('error'), 'method': attempt['method']})
        off = group['branches']['off']
        for label in branches:
            if label == 'off':
                continue
            on = group['branches'][label]
            on_flux, off_flux = on.get('fluxes', {}), off.get('fluxes', {})
            jon, joff, q = on_flux.get('J_AAT'), off_flux.get('J_AAT'), on_flux.get('J_ASPNAT')
            delta = jon - joff if finite(jon) and finite(joff) else None
            unfiltered = 100 * delta / abs(joff) if delta is not None and finite(joff) and abs(joff) > 1e-12 else None
            flow_pass = all(finite(x.get('flow_scaled_residual')) and x['flow_scaled_residual'] <= 1e-8 for x in [on, off])
            valid = bool(group['accepted'] and flow_pass)
            con, coff = on.get('concentrations', {}), off.get('concentrations', {})
            partition = delta - q - common['k_export'] * (con['Asp'] - coff['Asp']) if valid else None
            row = {'scenario_id': f'P{len(pairs):04d}', 'group_id': group['id'], 'on_branch': label,
                'off_source_id': f'{group["id"]}/off', 'numerically_valid': valid,
                'summary_eligible': valid, **branches[label],
                'J_AAT_on_nmol_min_mg': jon, 'J_AAT_off_nmol_min_mg': joff,
                'delta_J_AAT_nmol_min_mg': delta, 'J_NAA_nmol_min_mg': q,
                'ASPNAT_to_AAT_ratio': q / jon if finite(q) and finite(jon) and abs(jon) > 1e-12 else None,
                'relief_percent_unfiltered': unfiltered,
                'relief_percent': unfiltered if finite(joff) and abs(joff) >= minimum_off else None,
                'low_off_denominator': finite(joff) and abs(joff) < minimum_off,
                'minimum_off_flux': minimum_off, 'Asp_on_mM': con.get('Asp'), 'Asp_off_mM': coff.get('Asp'),
                'aKG_on_mM': con.get('aKG'), 'aKG_off_mM': coff.get('aKG'),
                'NAA_matrix_mM': con.get('NAA'), 'NAA_external_native_reference_mM': con.get('NAA_external'),
                'matrix_residence_h': 1 / transfer / 60,
                'Q_over_Keq_on': on.get('observables', {}).get('Q_over_Keq'),
                'Q_over_Keq_off': off.get('observables', {}).get('Q_over_Keq'),
                'inhibition_NAA': on.get('observables', {}).get('inhibition_NAA'),
                'aspartate_partition_residual': partition,
                'on_residual': on.get('residual'), 'off_residual': off.get('residual'),
                'on_scaled_residual': on.get('scaled_residual'), 'off_scaled_residual': off.get('scaled_residual'),
                'on_flow_scaled_residual': on.get('flow_scaled_residual'), 'off_flow_scaled_residual': off.get('flow_scaled_residual'),
                'common_horizon_min': group['common_horizon_min'],
                'logical_off_IC50_NAA': branches[label]['IC50_NAA'],
                'off_cache_rule': 'Native zero-ASPNAT parameter-independence proof applies'}
            pairs.append(row)
        if gi % 10 == 0 or gi + 1 == len(groups):
            print(json.dumps({'stage': 'matrix', 'groups_completed': gi + 1, 'pairs': len(pairs), 'accepted_pairs': sum(x['numerically_valid'] for x in pairs)}), flush=True)
    csv_write(out / 'matrix_pairs.csv', pairs)
    csv_write(out / 'branch_endpoints.csv', endpoints)
    csv_write(out / 'solver_attempts.csv', attempts)
    stats.update(pairs_attempted=len(pairs), pairs_accepted=sum(r['numerically_valid'] for r in pairs),
                 final_pair_nonconvergence=sum(not r['numerically_valid'] for r in pairs))
    write_json(out / 'matrix_summary.json', stats)
    return pairs, stats


def label_parameters(k_matrix, external_h, precursor_h):
    return {'k_matrix': k_matrix, 'k_external': 1 / (external_h * 60),
            'k_precursor': 0. if precursor_h == 0 else 1 / (precursor_h * 60)}, {
            'Precursor_fraction': 1. if precursor_h == 0 else 0.}


def native_uniform(model, parameters, initial, end_h, points, selections, slot, method='cvode', rk_step=None):
    rr, meta = load_model(model, parameters, initial=initial, config=CONFIG, slot=slot)
    if method == 'rk4':
        rr.setIntegrator('rk4')
        step = rk_step if rk_step is not None else (.05 if model == TRACER else .001)
        rows = [[float(rr[s]) for s in selections]]
        for target in np.linspace(0., end_h * 60., points)[1:]:
            start = float(rr.getValue('time'))
            internal_points = max(2, math.ceil((float(target) - start) / step) + 1)
            result = rr.simulate(start, float(target), internal_points, selections=selections)
            rows.append(np.asarray(result[-1], dtype=float))
            if abs(float(rr.getValue('time')) - target) > 1e-7:
                raise RuntimeError('Native RK4 endpoint time differs from the requested time')
        return np.asarray(rows), {**meta, 'finite_integrator': 'native RoadRunner RK4', 'maximum_output_step_min': step}
    result = rr.simulate(0., end_h * 60., points, selections=selections)
    return np.asarray(result, dtype=float), {**meta, 'finite_integrator': 'native RoadRunner CVODE BDF'}


def tracer_uniform(k_matrix, external_h, precursor_h, window_h, points=N_FIT, method='cvode', rk_step=None):
    parameters, initial = label_parameters(k_matrix, external_h, precursor_h)
    selections = ['time', '[Precursor_fraction]', 'fraction_matrix', 'fraction_external', 'fraction_total',
                  'labeled_amount', 'labeled_amount_derivative', 'J_label_production', 'J_label_clearance']
    result, meta = native_uniform(TRACER, parameters, initial, window_h, points, selections,
                                 f'tracer_{method}', method, rk_step)
    return result, meta


def tracer_checks(values):
    fractions = values[:, 1:5]
    balance = np.max(np.abs(values[:, 6] - (values[:, 7] - values[:, 8])))
    finite_ok = bool(np.isfinite(values).all())
    bounded = bool(np.min(fractions) >= -1e-9 and np.max(fractions) <= 1 + 1e-9)
    monotone = bool(np.min(np.diff(fractions, axis=0)) >= -1e-9)
    return {'tracer_eligible': finite_ok and bounded and monotone and balance <= 1e-8,
            'finite': finite_ok, 'bounded': bounded, 'monotone': monotone,
            'label_min': float(np.min(fractions)), 'label_max': float(np.max(fractions)),
            'minimum_label_increment': float(np.min(np.diff(fractions, axis=0))),
            'native_label_amount_balance_error': float(balance)}


def one_pool_curve(tau_h, precursor_h, window_h, points=N_FIT):
    parameters = {'k_label': 1 / (tau_h * 60),
                  'k_precursor': 0. if precursor_h == 0 else 1 / (precursor_h * 60)}
    initial = {'Precursor_fraction': 1. if precursor_h == 0 else 0.}
    data, _ = native_uniform(FIT_MODEL, parameters, initial, window_h, points,
                             ['time', '[Label_fraction]'], 'one_pool_fit')
    return data[:, 1]


def fit_observation(target, precursor_h, window_h):
    """Fit native observation-model tau. No separate ODE implementation."""
    golden = (math.sqrt(5) - 1) / 2
    lo, hi = math.log(.01), math.log(1000.)
    evaluations = 0
    def objective(log_tau):
        nonlocal evaluations
        curve = one_pool_curve(math.exp(log_tau), precursor_h, window_h, len(target))
        evaluations += 1
        return float(np.mean((curve - target) ** 2))
    left, right = hi - golden * (hi - lo), lo + golden * (hi - lo)
    fl, fr = objective(left), objective(right)
    for _ in range(42):
        if fl < fr:
            hi, right, fr = right, left, fl
            left = hi - golden * (hi - lo)
            fl = objective(left)
        else:
            lo, left, fl = left, right, fr
            right = lo + golden * (hi - lo)
            fr = objective(right)
    tau = math.exp((lo + hi) / 2)
    fitted = one_pool_curve(tau, precursor_h, window_h, len(target))
    return {'tau_h': tau, 'rmse': float(np.sqrt(np.mean((fitted - target) ** 2))),
            'maximum_absolute_fit_error': float(np.max(np.abs(fitted - target))),
            'native_objective_evaluations': evaluations + 1,
            'fit_bound_active': tau < .01001 or tau > 999.9}, fitted


def curve_rows(values, identifier, k_matrix, external_h, precursor_h, role):
    return [{'label_id': identifier, 'role': role, 'kx_min_1': k_matrix,
             'external_residence_h': external_h, 'precursor_lag_h': precursor_h,
             'time_h': row[0] / 60, 'precursor_fraction': row[1],
             'matrix_label_fraction': row[2], 'external_label_fraction': row[3],
             'total_label_fraction': row[4]} for row in values]


def add_fit_rows(store, identifier, window, kind, precursor, native_curve, fitted_curve, result):
    for t, target, fitted in zip(native_curve[:, 0], native_curve[:, 4], fitted_curve):
        store.append({'label_id': identifier, 'window_h': window, 'fit_type': kind,
                      'fit_precursor_h': precursor, 'fitted_tau_h': result['tau_h'],
                      'time_h': t / 60, 'native_two_pool_fraction': target,
                      'fitted_native_one_pool_fraction': fitted})


def label_grid(out, fit_curves):
    lookup, summaries, curves = {}, [], []
    for i, (km, te, precursor) in enumerate(itertools.product(GRID['k_NAA'], TAU_EXTERNAL_H, PRECURSOR_H)):
        label_id = f'L{i:03d}'
        full, _ = tracer_uniform(km, te, precursor, 240., points=1441)
        checks = tracer_checks(full)
        target_fraction = 1 - 1 / math.e
        t63 = float(np.interp(target_fraction, full[:, 4], full[:, 0])) / 60 if full[-1, 4] >= target_fraction else None
        row = {'label_id': label_id, 'k_matrix_export_min_1': km, 'external_residence_h': te,
               'precursor_lag_h': precursor, 'matrix_residence_h': 1 / km / 60,
               'pool_to_flux_h': 1 / km / 60 + te, 'tissue_label_t63_h': t63,
               't63_role': 'model timing diagnostic, not the published fitted tau', **checks}
        for window in WINDOWS_H:
            native, _ = tracer_uniform(km, te, precursor, window)
            checks_window = tracer_checks(native)
            row['tracer_eligible'] = row['tracer_eligible'] and checks_window['tracer_eligible']
            for kind, fit_precursor in [('aware', precursor), ('naive', 0.)]:
                result, fitted = fit_observation(native[:, 4], fit_precursor, window)
                key = f'{kind}_{int(window)}h_fit'
                row[f'tau_{key}_h'] = result['tau_h']
                row[f'rmse_{key}'] = result['rmse']
                row[f'maximum_error_{key}'] = result['maximum_absolute_fit_error']
                add_fit_rows(fit_curves, label_id, window, kind, fit_precursor, native, fitted, result)
        curves.extend(curve_rows(full, label_id, km, te, precursor, 'prespecified_label_grid'))
        summaries.append(row)
        lookup[(km, te, precursor)] = row
        if i % 10 == 0 or i == 124:
            print(json.dumps({'stage': 'label_grid', 'completed': i + 1}), flush=True)
    csv_write(out / 'label_summary.csv', summaries)
    csv_write(out / 'label_curves.csv.gz', curves)
    return lookup, summaries


def observations(out, matrix, benchmarks, lookup):
    rows = []
    summary = {b['id']: {'mapped_rows': 0, 'eligible_rows': 0, 'flux_matches': 0,
                          'joint_10pct': 0, 'joint_20pct': 0, 'matrix_ids_10pct': set(),
                          'matrix_ids_20pct': set(), 'matching_deltas_20pct': []} for b in benchmarks}
    for m, te, rho, ve in itertools.product(matrix, TAU_EXTERNAL_H, RHO_GRID, VOLUME_GRID):
        q = m['J_NAA_nmol_min_mg']
        eligible = bool(m['numerically_valid'] and finite(q) and q > 0)
        vm = rho / 1000
        geometry = vm + ve <= 1. + 1e-12
        tissue_rate = rho * q if finite(q) else None
        external = rho * q * te * 60 / 1000 / ve if finite(q) else None
        pool = vm * m['NAA_matrix_mM'] + ve * external if eligible else None
        row = {'scenario_id': m['scenario_id'], 'external_residence_h': te, 'rho_mg_reference_g': rho,
               'V_matrix_mL_g': vm, 'V_external_mL_g': ve, 'geometry_assumption_pass': geometry,
               'matrix_numerically_valid': m['numerically_valid'], 'summary_eligible': eligible and geometry,
               'NAA_flux_nmol_min_g': tissue_rate, 'NAA_pool_umol_g': pool,
               'NAA_matrix_mM': m['NAA_matrix_mM'], 'NAA_external_mM': external,
               'matrix_residence_h': m['matrix_residence_h'], 'pool_to_flux_h': m['matrix_residence_h'] + te,
               'delta_J_AAT_nmol_min_mg': m['delta_J_AAT_nmol_min_mg'],
               'delta_J_AAT_nmol_min_g': rho * m['delta_J_AAT_nmol_min_mg'] if finite(m['delta_J_AAT_nmol_min_mg']) else None,
               'relief_percent': m['relief_percent'], 'independent_validation': False}
        for b in benchmarks:
            bid = b['id']; s = summary[bid]
            lag = b.get('reference_precursor_lag_h', 0.)
            label = lookup[(m['k_NAA'], te, lag)]
            tau = label['tau_aware_19h_fit_h']
            flux_match = bool(eligible and abs(tissue_rate - b['flux_nmol_min_g']) <= b['flux_reported_spread_nmol_min_g'])
            tau_match = b['label_tau_h'] is None or (label['tracer_eligible'] and abs(tau - b['label_tau_h']) <= b['label_tau_spread_h'])
            row[f'{bid}_flux_match'] = flux_match
            row[f'{bid}_precursor_aware_tau_h'] = tau if b['label_tau_h'] is not None else None
            row[f'{bid}_label_consistency'] = tau_match if b['label_tau_h'] is not None else None
            s['mapped_rows'] += 1; s['eligible_rows'] += bool(eligible and geometry); s['flux_matches'] += bool(flux_match and geometry)
            for tolerance in [.1, .2]:
                pool_match = b['pool_anchor_umol_g'] is None or (eligible and abs(pool - b['pool_anchor_umol_g']) <= tolerance * b['pool_anchor_umol_g'])
                match = bool(eligible and geometry and flux_match and pool_match and tau_match)
                suffix = f'{round(tolerance * 100)}pct'
                row[f'{bid}_conditional_{suffix}'] = match
                s[f'joint_{suffix}'] += match
                if match:
                    s[f'matrix_ids_{suffix}'].add(m['scenario_id'])
                    if tolerance == .2:
                        s['matching_deltas_20pct'].append(m['delta_J_AAT_nmol_min_mg'])
        rows.append(row)
    csv_write(out / 'observation_grid.csv.gz', rows)
    for s in summary.values():
        s['unique_matrix_conditions_10pct'] = len(s.pop('matrix_ids_10pct'))
        s['unique_matrix_conditions_20pct'] = len(s.pop('matrix_ids_20pct'))
        deltas = s.pop('matching_deltas_20pct')
        s['absolute_AAT_difference_range_20pct'] = [min(deltas), max(deltas)] if deltas else None
        s['interpretation'] = 'Repeated assumption mappings, not independent observations or physiological validation.'
    write_json(out / 'compatibility_summary.json', summary)
    return len(rows), summary


def calibration_surfaces(out, matrix, benchmarks, fit_curves):
    rows, cache, curves = [], {}, []
    for m, b in itertools.product(matrix, benchmarks):
        q = m['J_NAA_nmol_min_mg']
        eligible = bool(m['numerically_valid'] and finite(q) and q > 0)
        rho = b['flux_nmol_min_g'] / q if eligible else None
        factors = [.8, 1., 1.2] if b['pool_anchor_umol_g'] is not None else [None]
        for factor in factors:
            target_pool = b['pool_anchor_umol_g'] * factor if factor is not None else None
            total_h = target_pool / b['flux_umol_g_h'] if eligible and target_pool is not None else None
            te = total_h - m['matrix_residence_h'] if total_h is not None else None
            positive = te is not None and te > 0
            fit = None
            if positive:
                precursor = b.get('reference_precursor_lag_h', 0.)
                key = (m['k_NAA'], te, precursor)
                if key not in cache:
                    label_id = f'C{len(cache):03d}'
                    native, _ = tracer_uniform(*key, 19.)
                    fit, fitted = fit_observation(native[:, 4], precursor, 19.)
                    fit.update(label_id=label_id, kx_min_1=key[0], external_residence_h=te,
                               precursor_lag_h=precursor, **tracer_checks(native))
                    cache[key] = fit
                    curves.extend(curve_rows(native, label_id, *key, 'calibrated_rate_and_pool_timing_diagnostic'))
                    add_fit_rows(fit_curves, label_id, 19., 'aware', precursor, native, fitted, fit)
                fit = cache[key]
            row = {'scenario_id': m['scenario_id'], 'benchmark_id': b['id'], 'calibration_eligible': eligible,
                   'role': 'flux_and_pool_calibration_not_heldout_validation', 'fitted_rho_mg_reference_g': rho,
                   'rho_in_assumption_span': eligible and min(RHO_GRID) <= rho <= max(RHO_GRID),
                   'pool_anchor_factor': factor, 'pool_target_umol_g': target_pool, 'required_pool_flux_h': total_h,
                   'matrix_residence_h': m['matrix_residence_h'], 'required_external_residence_h': te,
                   'positive_external_residence': positive, 'matrix_pool_exceeds_total_target': te is not None and te <= 0,
                   'label_diagnostic_id': fit['label_id'] if fit else None,
                   'predicted_precursor_aware_label_tau_19h_fit_h': fit['tau_h'] if fit else None,
                   'predicted_label_fit_rmse': fit['rmse'] if fit else None,
                   'tracer_eligible': fit['tracer_eligible'] if fit else False,
                   'label_internal_consistency_band': None if b['label_tau_h'] is None else bool(fit and fit['tracer_eligible'] and abs(fit['tau_h'] - b['label_tau_h']) <= b['label_tau_spread_h']),
                   'delta_J_AAT_nmol_min_mg': m['delta_J_AAT_nmol_min_mg'] if eligible else None,
                   'relief_percent': m['relief_percent'] if eligible else None,
                   'independent_validation': False}
            rows.append(row)
    csv_write(out / 'calibration_surfaces.csv', rows)
    csv_write(out / 'calibration_label_curves.csv.gz', curves)
    write_json(out / 'calibration_label_checks.json', list(cache.values()))
    summary = {}
    for b in benchmarks:
        central = [r for r in rows if r['benchmark_id'] == b['id'] and r['pool_anchor_factor'] == 1.]
        summary[b['id']] = {'rows': sum(r['benchmark_id'] == b['id'] for r in rows),
            'central_positive_external_residence': sum(r['positive_external_residence'] for r in central),
            'central_label_band_matches': sum(r['label_internal_consistency_band'] is True for r in central),
            'central_distinct_timing_curves': len({r['label_diagnostic_id'] for r in central if r['label_diagnostic_id'] is not None}),
            'fitted_normalization_range': range_of([r for r in rows if r['benchmark_id'] == b['id']], 'fitted_rho_mg_reference_g')}
    write_json(out / 'calibration_summary.json', summary)
    return len(rows), len(cache), summary


def tracer_verification(out):
    cases = [(.001, 48., 6.), (.1, 1., 0.), (.01, 12., 1.),
             (.01, 1 / .01 / 60, 0.), (.01, 1 / .01 / 60, 1 / .01 / 60)]
    rows = []
    for i, values in enumerate(cases):
        cvode, _ = tracer_uniform(*values, 19.)
        rk4, _ = tracer_uniform(*values, 19., method='rk4')
        refined, _ = tracer_uniform(*values, 19., method='rk4', rk_step=.025)
        error = float(np.max(np.abs(cvode[:, 1:5] - rk4[:, 1:5])))
        refinement_error = float(np.max(np.abs(refined[:, 1:5] - rk4[:, 1:5])))
        row = {'verification_id': f'V{i}', 'kx_min_1': values[0], 'external_residence_h': values[1],
               'precursor_lag_h': values[2], 'native_cvode_eligible': tracer_checks(cvode)['tracer_eligible'],
               'native_rk4_eligible': tracer_checks(rk4)['tracer_eligible'],
               'native_rk4_refined_eligible': tracer_checks(refined)['tracer_eligible'],
               'rk4_steps_min': [.05, .025], 'native_rk4_refinement_difference': refinement_error,
               'maximum_native_solver_fraction_difference': error, 'native_solvers_agree': error <= 3e-7 and refinement_error <= 3e-7}
        if values[2] == 0:
            expected = 1 - np.exp(-values[0] * cvode[:, 0])
            row['matrix_step_analytic_error'] = float(np.max(np.abs(expected - cvode[:, 2])))
        parameters, initial = label_parameters(*values)
        parameters['external'] = [.1, 1., 10., 100., 2.][i]
        initial.update(Label_matrix=.23, Label_external=.11, Precursor_fraction=.5)
        rr, meta = load_model(TRACER, parameters, initial=initial, config=CONFIG, slot='tracer_amount_probe')
        amount_rates = dict(zip(meta['species_ids'], rr.getRatesOfChange()))
        native_amount_derivative = amount_rates['Label_matrix'] + amount_rates['Label_external']
        native_boundary_flux = float(rr['J_label_production']) - float(rr['J_label_clearance'])
        row['independent_native_amount_balance_error'] = abs(native_amount_derivative - native_boundary_flux)
        row['independent_native_amount_balance_pass'] = row['independent_native_amount_balance_error'] <= 1e-12
        rows.append(row)
    write_json(out / 'tracer_verification.json', rows)
    if not all(r['native_cvode_eligible'] and r['native_rk4_eligible'] and r['native_rk4_refined_eligible'] and r['native_solvers_agree'] and r['independent_native_amount_balance_pass'] for r in rows):
        raise RuntimeError('Native tracer verification failed')
    return rows


def benchmark_curves(out, benchmarks):
    rows = []
    for b in benchmarks:
        if b['label_tau_h'] is None:
            continue
        precursor = b.get('reference_precursor_lag_h', 0.)
        for name, tau in [('lower', b['label_tau_h'] - b['label_tau_spread_h']),
                          ('central', b['label_tau_h']), ('upper', b['label_tau_h'] + b['label_tau_spread_h'])]:
            curve = one_pool_curve(tau, precursor, 19.)
            for t, value in zip(np.linspace(0, 19., N_FIT), curve):
                rows.append({'benchmark_id': b['id'], 'reported_tau_position': name, 'reported_tau_h': tau,
                    'assumed_precursor_h': precursor, 'time_h': t, 'normalized_enrichment': value,
                    'role': 'native illustrative observation-model curve from published parameter, not recovered experimental data'})
    csv_write(out / 'benchmark_label_comparators.csv', rows)


def reservoir_dynamics(out):
    specifications = [(km, te, 10., .6) for km, te in itertools.product(GRID['k_NAA'], [1., 12., 48.])]
    specifications += [(.01, 12., 1., .1), (.01, 12., 100., .1), (.01, 12., 100., .9), (.01, 0., 10., .6)]
    rows, checks = [], []
    times = np.unique(np.r_[np.linspace(0, 60, 121), np.linspace(60, 72 * 60, 427)])
    for i, (km, te, rho, ve) in enumerate(specifications):
        ratio = ve / (rho / 1000)
        for active in [False, True]:
            parameters = {'k_NAA': km, 'k_clearance': 0. if te == 0 else 1 / (te * 60), 'external': ratio}
            if not active:
                parameters['Vmax_ASPNAT'] = 0.
            trace = trajectory(TRACKING, parameters, times, initial={'NAA_external': 0.},
                               observables=['NAA_amount', 'NAA_amount_derivative'], config=CONFIG,
                               slot='reservoir_dynamic')
            names = trace['selections']; data = np.asarray(trace['rows']); ix = {s: j for j, s in enumerate(names)}
            initial_amount = data[0, ix['NAA_amount']]
            balance = data[:, ix['NAA_amount']] - initial_amount - data[:, ix['[Produced]']] + data[:, ix['[Cleared]']]
            state_cols = [ix[s] for s in names if s.startswith('[')]
            good = bool(np.isfinite(data).all() and np.min(data[:, state_cols]) >= -1e-9 and np.max(np.abs(balance)) <= 1e-7)
            check = {'dynamic_id': f'D{i:02d}', 'ASPNAT_on': active, 'kx_min_1': km,
                'rho_mg_reference_g': rho, 'V_external_mL_g': ve, 'volume_ratio': ratio,
                'external_residence_h': None if te == 0 else te, 'zero_external_clearance': te == 0,
                'finite_horizon_h': 72., 'success': good, 'maximum_amount_balance_error_nmol_mg': float(np.max(np.abs(balance))),
                'steady_state_claim': False,
                'zero_clearance_interpretation': 'ongoing accumulation under sustained production' if te == 0 and active else ('conserved initial NAA redistribution' if te == 0 else None)}
            if i in [0, 7, 17] and active:
                selections = ['time', '[Asp]', '[aKG]', '[NAA]', '[NAA_external]']
                cvode, _ = native_uniform(TRACKING, parameters, {'NAA_external': 0.}, 72., 433, selections, 'reservoir_cross_cvode')
                rk4, _ = native_uniform(TRACKING, parameters, {'NAA_external': 0.}, 72., 433, selections, 'reservoir_cross_rk4', 'rk4')
                difference = float(np.max(np.abs(cvode[:, 1:] - rk4[:, 1:])))
                check.update(second_native_solver='RoadRunner RK4', second_solver_step_min=.001, second_solver_max_state_difference_mM=difference,
                             second_solver_success=bool(np.isfinite(rk4).all() and difference <= 1e-6))
                if i == 0:
                    refined, _ = native_uniform(TRACKING, parameters, {'NAA_external': 0.}, 72., 433, selections, 'reservoir_cross_rk4_refined', 'rk4', .0005)
                    check['native_rk4_refinement_step_min'] = .0005
                    check['native_rk4_refinement_difference_mM'] = float(np.max(np.abs(refined[:, 1:] - rk4[:, 1:])))
                    check['second_solver_success'] = check['second_solver_success'] and check['native_rk4_refinement_difference_mM'] <= 1e-6
                check['success'] = check['success'] and check['second_solver_success']
            checks.append(check)
            for values, error in zip(data, balance):
                rows.append({'dynamic_id': check['dynamic_id'], 'ASPNAT_on': active, 'time_h': values[ix['time']] / 60,
                    'numerically_valid': check['success'], 'external_residence_h': check['external_residence_h'],
                    'zero_external_clearance': te == 0, 'Asp_mM': values[ix['[Asp]']], 'aKG_mM': values[ix['[aKG]']],
                    'NAA_matrix_mM': values[ix['[NAA]']], 'NAA_external_mM': values[ix['[NAA_external]']],
                    'NAA_total_umol_g': rho * values[ix['NAA_amount']] / 1000,
                    'NAA_synthesis_nmol_min_g': rho * values[ix['J_ASPNAT']],
                    'AAT_nmol_min_g': rho * values[ix['J_AAT']], 'NAA_export_nmol_min_g': rho * values[ix['J_NAA_export']],
                    'NAA_clearance_nmol_min_g': rho * values[ix['J_NAA_clearance']],
                    'cumulative_synthesis_umol_g': rho * values[ix['[Produced]']] / 1000,
                    'cumulative_clearance_umol_g': rho * values[ix['[Cleared]']] / 1000,
                    'amount_balance_error_nmol_mg': float(error)})
    csv_write(out / 'dynamic_trajectories.csv.gz', rows)
    write_json(out / 'dynamic_checks.json', checks)
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--profile', choices=['smoke', 'full'], default='full')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    configuration = source_receipt(out, args.profile)
    ledger = out / 'run_ledger.jsonl'
    log_event(ledger, 'physiology_started', configuration_sha256=digest(out / 'run_configuration.json'))
    try:
        benchmark_document = json.loads((HERE / 'benchmarks.json').read_text())
        benchmarks = benchmark_document['benchmarks']
        write_json(out / 'benchmarks_used.json', benchmark_document)
        matrix, matrix_stats = matrix_grid(out, args.profile)
        log_event(ledger, 'matrix_completed', counts=matrix_stats)
        verification = tracer_verification(out)
        if args.profile == 'smoke':
            native, _ = tracer_uniform(.01, 12., 1., 19.)
            fit, fitted = fit_observation(native[:, 4], 1., 19.)
            finite_trace = trajectory(TRACKING, {'external': 60., 'k_clearance': 0.},
                [0., 1., 60., 4320.], initial={'NAA_external': 0.}, observables=['NAA_amount'],
                config=CONFIG, slot='smoke_tracking')
            write_json(out / 'smoke_tracking.json', finite_trace)
            summary = {'profile': 'smoke', 'matrix': matrix_stats, 'native_tracer_checks': verification,
                       'native_observation_fit': fit, 'full_design_completed': False}
            write_json(out / 'summary.json', summary)
            log_event(ledger, 'smoke_completed', summary_sha256=digest(out / 'summary.json'))
            write_json(out / 'manifest.json', {str(p.relative_to(out)): {'sha256': digest(p), 'bytes': p.stat().st_size}
                       for p in sorted(out.rglob('*')) if p.is_file()})
            print(json.dumps(json_safe(summary), allow_nan=False), flush=True)
            return
        fit_curves = []
        lookup, labels = label_grid(out, fit_curves)
        log_event(ledger, 'label_grid_completed', count=len(labels), accepted=sum(r['tracer_eligible'] for r in labels))
        observation_count, compatibility = observations(out, matrix, benchmarks, lookup)
        calibration_count, label_check_count, calibration = calibration_surfaces(out, matrix, benchmarks, fit_curves)
        csv_write(out / 'label_fit_curves.csv.gz', fit_curves)
        benchmark_curves(out, benchmarks)
        log_event(ledger, 'observation_mapping_completed', observation_rows=observation_count,
                  calibration_rows=calibration_count, distinct_calibration_label_curves=label_check_count)
        dynamics = reservoir_dynamics(out)
        accepted = [r for r in matrix if r['numerically_valid']]
        summary = {'engine': versions(), 'matrix': matrix_stats,
            'matrix_pairs': len(matrix), 'matrix_pairs_accepted': len(accepted),
            'observation_rows': observation_count, 'calibration_rows': calibration_count,
            'label_grid_curves': len(labels), 'label_grid_curves_accepted': sum(r['tracer_eligible'] for r in labels),
            'distinct_calibration_label_curves': label_check_count,
            'dynamic_branches': len(dynamics), 'dynamic_branches_accepted': sum(r['success'] for r in dynamics),
            'native_RK4_dynamic_crosschecks': sum('second_solver_success' in r for r in dynamics),
            'native_RK4_tracer_crosschecks': len(verification),
            'delta_AAT_range_nmol_min_mg': range_of(accepted, 'delta_J_AAT_nmol_min_mg'),
            'relief_percent_range': range_of(accepted, 'relief_percent'),
            'NAA_matrix_range_mM': range_of(accepted, 'NAA_matrix_mM'),
            'nonpositive_absolute_effect_count': sum(r['delta_J_AAT_nmol_min_mg'] <= 0 for r in accepted),
            'compatibility': compatibility, 'calibration': calibration,
            'independent_physiological_validation': False,
            'elapsed_seconds': time.monotonic() - started}
        if args.profile == 'full':
            assert len(matrix) == 1215 and matrix_stats['unique_off_integrations'] == 135
            assert observation_count == 121500 and len(labels) == 125 and len(dynamics) == 38
            assert label_check_count == 39, 'The primitive calibration timing design must be accounted for explicitly'
        write_json(out / 'summary.json', summary)
        current = {rel: digest(HERE.parent.parent / rel) for rel in configuration['source_sha256']}
        if current != configuration['source_sha256']:
            raise RuntimeError('A source file changed during the run')
        log_event(ledger, 'physiology_completed', summary_sha256=digest(out / 'summary.json'))
        manifest = {str(p.relative_to(out)): {'sha256': digest(p), 'bytes': p.stat().st_size}
                    for p in sorted(out.rglob('*')) if p.is_file()}
        write_json(out / 'manifest.json', manifest)
        print(json.dumps(json_safe(summary), allow_nan=False), flush=True)
    except Exception as exc:
        log_event(ledger, 'physiology_failed', error=f'{type(exc).__name__}: {exc}')
        write_json(out / 'failure.json', {'error': f'{type(exc).__name__}: {exc}', 'elapsed_seconds': time.monotonic() - started})
        raise


if __name__ == '__main__':
    main()
