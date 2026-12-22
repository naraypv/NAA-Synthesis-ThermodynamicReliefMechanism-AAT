# Author: Narayanan Puthillathu
"""Execute committed native deterministic, uncertainty and assay suites."""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import gzip
import json
import multiprocessing as mp
from pathlib import Path
import sys
import time

import numpy as np

EXECUTION = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXECUTION))
sys.path.insert(0, str(EXECUTION / "core"))
from runner import RunConfig, run_pair, trajectory, json_safe, write_json, sha256, versions, log_event
from design import (deterministic_design, uncertainty_design, assay_design, prepare_case,
                    DesignInfeasible, NAME_MAP, original_parameters, native_reference, off_reference, defaults)


def pair_metrics(result, case):
    off, on = result["branches"]["off"], result["branches"]["on"]
    if "fluxes" not in off or "fluxes" not in on:
        return {"relative_comparison_reportable": False, "relief_pct": None}
    fo, fn = off["fluxes"], on["fluxes"]
    jo, jn = fo["J_AAT"], fn["J_AAT"]
    delta = jn - jo
    threshold = .01 * off_reference(defaults())["J_AAT"]
    reportable = bool(result["accepted"] and abs(jo) >= threshold and jo > 0)
    s = fn["J_ASPNAT"] + fn.get("J_generic", 0.)
    export_difference = fn["J_export"] - fo["J_export"]
    p = case["parameters"]
    qo = off["concentrations"]["Asp"] * off["concentrations"]["aKG"] / (p["Glu"] * p["OAA"] * p["Keq_AAT"])
    qn = on["concentrations"]["Asp"] * on["concentrations"]["aKG"] / (p["Glu"] * p["OAA"] * p["Keq_AAT"])
    out = {"aat_off": jo, "aat_on": jn, "aat_difference": delta,
        "aspnat_on": fn["J_ASPNAT"], "sink_on": s,
        "asp_export_off": fo["J_export"], "asp_export_on": fn["J_export"],
        "export_change": export_difference, "naa_removal_on": fn["J_NAA_export"],
        "relief_pct_raw": 100 * delta / jo if jo != 0 else None,
        "relief_pct": 100 * delta / jo if reportable else None,
        "relative_comparison_reportable": reportable,
        "relative_status": "reportable" if reportable else ("numerically_ineligible" if not result["accepted"] else "small_or_nonpositive_denominator"),
        "ratio_reporting_threshold": threshold, "threshold_rule": "One percent of freshly calculated native original OFF flux",
        "q_over_keq_off": qo, "q_over_keq_on": qn,
        "delta_g_off_kj_mol": .00831446261815324 * 310.15 * np.log(qo) if qo > 0 else None,
        "delta_g_on_kj_mol": .00831446261815324 * 310.15 * np.log(qn) if qn > 0 else None,
        "mass_balance_identity_error": delta - s - export_difference,
        "added_aat_fraction_of_sink": delta / s if s != 0 else None,
        "displaced_export_fraction_of_sink": -export_difference / s if s != 0 else None,
        "aspnat_to_aat_ratio": fn["J_ASPNAT"] / jn if jn != 0 else None,
        "delta_aat_symmetric": 2 * delta / (abs(jn) + abs(jo)) if abs(jn) + abs(jo) else None}
    meta = case["meta"]
    if "off_target" in meta:
        out["off_target_error"] = jo - meta["off_target"]
        out["naa_target_error"] = fn["J_ASPNAT"] - meta["naa_target"]
        out["conditioning_targets_satisfied"] = bool(
            abs(out["off_target_error"]) <= 1e-7 * max(1., abs(meta["off_target"])) and
            abs(out["naa_target_error"]) <= 1e-7 * max(1., abs(meta["naa_target"])))
    elif meta.get("matching") == "at_case":
        target = meta["off_matching_target"]["J_AAT"]
        out["off_matching_error"] = jo - target
        out["conditioning_targets_satisfied"] = abs(jo - target) <= 1e-8 * max(1., abs(target))
    return json_safe(out)


def execute(task):
    primitive, ledger = task
    try:
        case = prepare_case(primitive)
    except DesignInfeasible as exc:
        result = {**primitive, "accepted": False, "eligibility": "design_infeasible",
                  "design_infeasible": str(exc), "production_integrations_attempted": 0}
        log_event(ledger, "design_infeasible", id=primitive["id"], reason=str(exc))
        return result
    except Exception as exc:
        result = {**primitive, "accepted": False, "eligibility": "conditioning_exception",
                  "error": f"{type(exc).__name__}: {exc}", "production_integrations_attempted": 0}
        log_event(ledger, "conditioning_exception", id=primitive["id"], error=result["error"])
        return result
    p = dict(case["parameters"])
    off = {**p, "Vmax_ASPNAT": 0.}
    on = dict(p)
    if case["sink"] != "aspnat":
        on["Vmax_ASPNAT"] = 0.
        off.update(generic_linear_enabled=0., generic_saturable_enabled=0.)
        on.update(generic_linear_enabled=float(case["sink"] == "generic_linear"),
                  generic_saturable_enabled=float(case["sink"] == "generic_saturable"))
    observables = [] if case["meta"].get("literal") else ["Q_over_Keq", "B_Asp", "B_aKG", "B_NAA"]
    result = run_pair(case["model_path"], off, on, observables=observables,
        config=RunConfig(nleq2_check=case["meta"].get("independent_check", False)),
        case_id=case["id"], ledger=ledger)
    merged = {**case, **result}
    merged["metrics"] = pair_metrics(result, case)
    if not merged["metrics"].get("conditioning_targets_satisfied", True):
        merged["accepted"] = False
        merged["eligibility"] = "native_conditioning_target_mismatch"
        merged["metrics"].update(relative_comparison_reportable=False, relief_pct=None,
                                   relative_status="native_conditioning_target_mismatch")
    merged["off"] = merged["branches"]["off"]
    merged["on"] = merged["branches"]["on"]
    # Preserve a single complete branch receipt per case in compressed JSONL.
    merged.pop("branches")
    return json_safe(merged)


def flat_record(result):
    row = {"id": result["id"], "family": result["family"], "law": result["law"],
           "transport": result["transport"], "sink_type": result["sink"],
           "accepted": result["accepted"], "eligibility": result["eligibility"],
           "error": result.get("error", result.get("design_infeasible")),
           "common_horizon_min": result.get("common_horizon_min"),
           "attempt_count": result.get("attempt_count", 0),
           "native_solver_exceptions": result.get("native_solver_exceptions", 0),
           "initial_attempt_failed": result.get("initial_attempt_failed", False),
           "successful_retry": result.get("successful_retry", False)}
    row.update(result.get("metrics", {}))
    row.update({f"parameter_{k}": v for k, v in result.get("parameters", {}).items()})
    # Both identifier sets are documented tabular aliases, with identical values.
    for old, native in NAME_MAP.items():
        if native in result.get("parameters", {}):
            row[f"parameter_{old}"] = result["parameters"][native]
    for key, value in result["meta"].items():
        if not isinstance(value, (dict, list)):
            row[f"meta_{key}"] = value
    for branch in ("off", "on"):
        if branch in result:
            r = result[branch]
            row.update({f"{branch}_{k}": v for k, v in r.get("concentrations", {}).items()})
            row.update({f"{branch}_{k}": v for k, v in r.get("fluxes", {}).items()})
            for field in ("residual", "scaled_residual", "time_min", "amount_balance_error", "minimum_concentration"):
                row[f"{branch}_{field}"] = r.get(field)
            row[f"{branch}_continuation_passed"] = r.get("continuation", {}).get("passed", False)
            row[f"{branch}_nleq2_passed"] = r.get("nleq2", {}).get("passed")
    return json_safe(row)


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def statistics(rows):
    accepted = [r for r in rows if r["accepted"]]
    out = {"attempted": len(rows), "accepted": len(accepted),
           "eligibility_counts": dict(Counter(r["eligibility"] for r in rows))}
    for key in ("aat_off", "aat_on", "aat_difference", "aspnat_on", "relief_pct_raw", "relief_pct"):
        v = np.array([r[key] for r in accepted if r.get(key) is not None], dtype=float)
        if len(v):
            out[key] = {"n": len(v), "minimum": float(min(v)), "q25": float(np.quantile(v, .25)),
                "median": float(np.median(v)), "q75": float(np.quantile(v, .75)), "maximum": float(max(v)),
                "negative": int(np.sum(v < 0)), "p_gt_10": float(np.mean(v > 10)),
                "p_gt_20": float(np.mean(v > 20)), "p_gt_30": float(np.mean(v > 30))}
    return out


def finite_time_limits(out):
    times = np.unique(np.r_[0., np.geomspace(1e-7, 10000., 1200)])
    from design import ORIGINAL
    receipts = []
    for name, override in (("zero_clearance", {"k_NAA": 0.}), ("zero_aspartate_export", {"k_export": 0.})):
        for branch in ("off", "on"):
            p = defaults(override)
            if branch == "off":
                p["Vmax_ASPNAT"] = 0.
            tr = trajectory(ORIGINAL, p, times, slot=f"singular_{name}_{branch}")
            write_json(out / f"{name}_{branch}_trajectory.json", tr)
            with (out / f"{name}_{branch}_trajectory.csv").open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(tr["selections"])
                writer.writerows(tr["rows"])
            receipts.append({"id": f"{name}_{branch}", "parameters": p, "time_min": 10000.,
                             "status": "finite_time_limit_diagnostic_no_steady_state_assigned",
                             "source_sha256": tr["metadata"]["source_sha256"]})
    write_json(out / "finite_time_diagnostics.json", receipts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", choices=("deterministic", "uncertainty", "assay"), required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--source-gate", type=Path, required=True)
    ap.add_argument("--kinetics-gate", type=Path, required=True)
    args = ap.parse_args()
    for p in (args.source_gate, args.kinetics_gate):
        if json.loads(p.read_text()).get("passed") is not True:
            raise RuntimeError(f"Native qualification gate has not passed: {p}")
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    cases = {"deterministic": deterministic_design, "uncertainty": uncertainty_design,
             "assay": assay_design}[args.group]()
    primitive = json.dumps(json_safe(cases), separators=(",", ":"), allow_nan=False).encode()
    with gzip.open(out / "primitive_case_design.json.gz", "wb") as stream:
        stream.write(primitive)
    source_files = [EXECUTION / "runner.py", Path(__file__), EXECUTION / "core/design.py"]
    source_files += list((EXECUTION / "models/kinetics").glob("*.ant"))
    source_files += [EXECUTION / "models/original/NAA_ReliefValve_original.ant", EXECUTION / "models/original/NAA_ReliefValve_runnable.ant"]
    config = {"group": args.group, "count": len(cases), "primitive_input_sha256": sha256(primitive),
        "versions": versions(), "numerics": asdict(RunConfig()), "workers": args.workers,
        "source_hashes": {str(p.relative_to(EXECUTION)): sha256(p.read_bytes()) for p in source_files},
        "source_gate_sha256": sha256(args.source_gate.read_bytes()), "kinetics_gate_sha256": sha256(args.kinetics_gate.read_bytes()),
        "initialization": "Original Antimony concentrations Asp0.050, aKG0.050 and NAA0.010 mM in every branch unless a case explicitly declares otherwise.",
        "ratio_rule": "One percent of freshly calculated original native OFF throughput. Thresholds10,20,30percent are descriptive ensemble exceedance levels.",
        "calculated_historical_values_reused": False,
        "sampling_interpretation": "Parameter scenarios are not biological replicates or experimental confidence intervals.",
        "tabular_parameter_aliases": NAME_MAP}
    write_json(out / "configuration.json", config)
    # A newly computed native reference documents derived matching targets.
    write_json(out / "native_conditioning_reference.json", native_reference())
    ledger = out / "ledger.jsonl"
    log_event(ledger, "suite_started", group=args.group, count=len(cases), input_sha256=sha256(primitive))
    rows = []
    start = time.monotonic()
    groups = defaultdict(list)
    with gzip.open(out / "case_results.jsonl.gz", "wt") as results, ProcessPoolExecutor(
            max_workers=args.workers, mp_context=mp.get_context("spawn")) as pool:
        for i, result in enumerate(pool.map(execute, [(c, str(ledger)) for c in cases], chunksize=8), 1):
            results.write(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
            row = flat_record(result)
            rows.append(row)
            key = "|".join(str(row.get(k, "")) for k in ("family", "law", "transport", "meta_scenario"))
            groups[key].append(row)
            log_event(ledger, "case_recorded", id=result["id"], accepted=result["accepted"], eligibility=result["eligibility"],
                      result_sha256=sha256(json.dumps(result, sort_keys=True, separators=(",", ":")).encode()))
            if i % 100 == 0 or i == len(cases):
                results.flush()
                print(json.dumps({"completed": i, "total": len(cases), "accepted_so_far": sum(r["accepted"] for r in rows),
                                  "seconds": round(time.monotonic() - start, 2)}), flush=True)
    write_csv(out / "paired_fluxes.csv", rows)
    summary = {"group": args.group, "attempted_pairs": len(rows), "accepted_pairs": sum(r["accepted"] for r in rows),
        "eligibility_counts": dict(Counter(r["eligibility"] for r in rows)),
        "native_pair_attempts": sum(r["attempt_count"] for r in rows),
        "native_branch_attempts": 2 * sum(r["attempt_count"] for r in rows),
        "native_solver_exceptions": sum(r["native_solver_exceptions"] for r in rows),
        "initial_attempt_failures": sum(r["initial_attempt_failed"] for r in rows),
        "successful_retries": sum(r["successful_retry"] for r in rows),
        "elapsed_seconds": time.monotonic() - start, "groups": {k: statistics(v) for k, v in groups.items()},
        "all_failures_retained": True, "production_engine": "Tellurium loada and native RoadRunner CVODE",
        "scientific_acceptance_uses_sign_or_effect_magnitude": False}
    if args.group == "deterministic":
        finite_time_limits(out)
    write_json(out / "summary.json", summary)
    log_event(ledger, "suite_completed", summary_sha256=sha256((out / "summary.json").read_bytes()),
              attempted_pairs=len(rows), accepted_pairs=summary["accepted_pairs"])
    write_json(out / "manifest.json", {p.name: sha256(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    print(json.dumps({k: v for k, v in summary.items() if k != "groups"}), flush=True)


if __name__ == "__main__":
    main()
