# Author: Narayanan Puthillathu
"""Run the complete extension design using native Antimony and Tellurium only."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
import csv
import hashlib
import json
import math
import multiprocessing
import os
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parent.parent
sys.path.insert(0, str(HERE.parent))
from runner import (RunConfig, json_safe, load_model, log_event, nleq2_endpoint_check,
                    run_group, run_pair, trajectory, versions, write_json)
from extensions.designs import (CANONICAL_SOURCE_SHA256, MODEL_DIR, all_designs)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def portable(value):
    """Keep scientific receipts portable without infrastructure path identifiers."""
    if isinstance(value, dict):
        return {str(k): portable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [portable(v) for v in value]
    if isinstance(value, str):
        return value.replace(str(PROJECT_ROOT) + os.sep, "")
    return json_safe(value)


def write_table(path, rows):
    fields = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(rows)


def full_native_inputs(model_path, parameters, initial, config):
    rr, meta = load_model(model_path, parameters, initial=initial, config=config,
                          slot="extension_input_receipt")
    assigned = set(meta["assignment_targets"])
    parameter_ids = list(rr.getGlobalParameterIds())
    return {"parameters": {p: float(rr[p]) for p in parameter_ids if p not in assigned},
            "boundary_concentrations_mM": {s: float(rr[f"[{s}]"])
                                            for s in meta["boundary_ids"]},
            "compartment_volumes": {c: float(rr[c]) for c in meta["compartment_ids"]},
            "initial_concentrations": {s: float(rr[f"[{s}]"])
                                       for s in meta["species_ids"]},
            "native_assignment_targets": meta["assignment_targets"],
            "source_sha256": meta["source_sha256"],
            "compiled_sbml_sha256": meta["compiled_sbml_sha256"]}


def extension_checks(branch):
    if "concentrations" not in branch:
        return {"passed": False, "reason": "no_native_endpoint"}
    obs = branch["observables"]
    species = list(branch["concentrations"])
    balance_values = [abs(float(obs["B_" + sid])) for sid in species]
    amount_identity_error = max(abs(float(obs["B_" + sid]) -
                                   float(branch["derivatives_nmol_min"][sid])) for sid in species)
    concentration_identity_error = max(abs(float(obs["d_" + sid]) -
                                          float(branch["derivatives_mM_min"][sid])) for sid in species)
    carbon_error = abs(float(obs["C_ledger_residual"]))
    finite = all(math.isfinite(float(v)) for v in obs.values())
    return {"passed": bool(finite and max(balance_values) <= 1e-8 and
                            amount_identity_error <= 1e-9 and
                            concentration_identity_error <= 1e-9 and carbon_error <= 1e-8),
            "finite_native_observables": finite,
            "maximum_steady_amount_residual_nmol_min_mg": max(balance_values),
            "maximum_native_amount_identity_error": amount_identity_error,
            "maximum_native_concentration_identity_error": concentration_identity_error,
            "native_carbon_ledger_error": carbon_error}


def _execute_case(case, output, config_dict):
    config = RunConfig(**config_dict)
    model_path = (MODEL_DIR / case["model"]).relative_to(PROJECT_ROOT)
    inputs = {name: full_native_inputs(model_path, parameters, case["initial"], config)
              for name, parameters in case["branches"].items()}
    result = run_group(model_path, case["branches"], initial=case["initial"],
        concentration_floors=case["floors"], observables=case["observables"],
        config=config, case_id=case["id"], ledger=str(Path(output) / "attempts.jsonl"))
    result["native_runner_accepted"] = result["accepted"]
    for name, branch in result["branches"].items():
        branch["extension_checks"] = extension_checks(branch)
        branch["native_runner_accepted"] = branch["accepted"]
        branch["accepted"] = bool(branch["accepted"] and branch["extension_checks"]["passed"])
        branch["full_native_inputs"] = inputs[name]
    result["accepted"] = bool(result["accepted"] and all(
        b["accepted"] for b in result["branches"].values()))
    result["design"] = case
    result = portable(result)
    write_json(Path(output) / "cases" / (case["id"] + ".json"), result)
    return result


def execute_case(case, output, config_dict):
    try:
        return _execute_case(case, output, config_dict)
    except Exception as exc:
        error = f"{type(exc).__name__}: {exc}"
        result = {"id": case["id"], "design": case, "accepted": False,
                  "native_runner_accepted": False, "attempt_count": 0,
                  "initial_attempt_failed": True, "successful_retry": False,
                  "common_horizon_min": None, "metadata": None,
                  "execution_error": error,
                  "branches": {name: {"accepted": False, "native_runner_accepted": False,
                                       "extension_checks": {"passed": False, "reason": "execution_error"},
                                       "error": error} for name in case["branches"]}}
        result = portable(result)
        write_json(Path(output) / "cases" / (case["id"] + ".json"), result)
        log_event(Path(output) / "attempts.jsonl", "extension_execution_error",
                  case_id=case["id"], error=portable(error))
        return result


def branch_rows(results):
    rows = []
    for result in results:
        for name, branch in result["branches"].items():
            row = {"case_id": result["id"], "kind": result["design"]["kind"],
                   "branch": name, "accepted": branch["accepted"],
                   "group_accepted": result["accepted"],
                   "native_runner_accepted": branch["native_runner_accepted"],
                   "common_horizon_min": result["common_horizon_min"],
                   "attempt_count": result["attempt_count"],
                   "initial_attempt_failed": result["initial_attempt_failed"],
                   "successful_retry": result["successful_retry"],
                   "source_sha256": result["metadata"]["source_sha256"] if result["metadata"] else None}
            row.update({"scenario_" + k: v for k, v in result["design"]["parameters"].items()})
            for key in ("residual", "scaled_residual", "minimum_concentration", "amount_balance_error"):
                row[key] = branch.get(key)
            for key, prefix in (("concentrations", "concentration_mM_"),
                                ("amounts", "amount_nmol_mg_"),
                                ("fluxes", "flux_nmol_min_mg_"),
                                ("observables", "native_")):
                row.update({prefix + k: v for k, v in branch.get(key, {}).items()})
            row.update({"extension_" + k: v for k, v in branch["extension_checks"].items()})
            rows.append(row)
    return rows


def paired_rows(results, reference_off_flux):
    rows = []
    for result in results:
        off = result["branches"]["off"]
        for name, on in result["branches"].items():
            if name == "off":
                continue
            row = {"case_id": result["id"], "kind": result["design"]["kind"], "comparison": name,
                   "accepted": bool(result["accepted"] and off["accepted"] and on["accepted"]),
                   "common_horizon_min": result["common_horizon_min"],
                   "percentage_reporting_threshold_nmol_min_mg": 0.01 * reference_off_flux}
            row.update({"scenario_" + k: v for k, v in result["design"]["parameters"].items()})
            for category, prefix in (("concentrations", "concentration_mM"),
                                      ("fluxes", "flux_nmol_min_mg"),
                                      ("observables", "native")):
                for key in sorted(set(off.get(category, {})) | set(on.get(category, {}))):
                    a, b = off.get(category, {}).get(key), on.get(category, {}).get(key)
                    row[prefix + "_off_" + key] = a
                    row[prefix + "_on_" + key] = b
                    row[prefix + "_delta_" + key] = b - a if a is not None and b is not None else None
            a, b = off.get("fluxes", {}).get("J_AAT"), on.get("fluxes", {}).get("J_AAT")
            row["J_AAT_off"] = a
            row["J_AAT_on"] = b
            row["delta_J_AAT"] = b - a if a is not None and b is not None else None
            row["raw_relief_percent"] = 100 * (b - a) / a if a is not None and b is not None and a > 0 else None
            row["percentage_reportable"] = bool(row["accepted"] and a is not None and a >= 0.01 * reference_off_flux)
            rows.append(row)
    return rows


def verify_off_matches(results, reference):
    checks = []
    for result in results:
        design = result["design"]
        if design["kind"] != "finite_oaa" or design["parameters"]["supply_multiplier"] != 1:
            continue
        off = result["branches"]["off"]
        differences = {s: abs(off["concentrations"][s] - value)
                       for s, value in reference["concentrations"].items()} if "concentrations" in off else {}
        oaa_error = abs(off["concentrations"]["OAA"] - design["parameters"]["OAA_off_ref"]) if differences else None
        flux_error = abs(off["fluxes"]["J_AAT"] - reference["fluxes"]["J_AAT"]) if differences else None
        checks.append({"case_id": result["id"], "accepted": result["accepted"],
                       "concentration_differences_mM": differences,
                       "OAA_difference_mM": oaa_error, "AAT_flux_difference_nmol_min_mg": flux_error,
                       "passed": bool(result["accepted"] and differences and
                                      max(differences.values()) <= 1e-7 and oaa_error <= 1e-10 and flux_error <= 1e-8)})
    return checks


def representative_cases(results):
    selected = []
    for result in results:
        d = result["design"]; p = d["parameters"]
        if d["kind"].startswith("historical_"):
            selected.append(result)
        elif d["kind"] == "finite_oaa":
            ordinary = p["cs_multiplier"] == 1 and p["mdh_share"] == 0.25 and p["NAD_ratio"] == 300
            control = p["cs_multiplier"] == 0 and p["mdh_share"] == 0 and p["supply_multiplier"] == 1
            if ordinary or control:
                selected.append(result)
        elif p["cyto"] == 5 and p["aKG_return_multiplier"] in (0, 1) and p["k_NAA_c"] == 0.005:
            selected.append(result)
    return selected


def make_trajectories_and_independent_checks(results, output, config):
    trajectory_rows, qualification = [], []
    for result in representative_cases(results):
        if not result["accepted"]:
            qualification.append({"case_id": result["id"], "passed": False,
                                  "reason": "production_group_ineligible"})
            continue
        case, end = result["design"], result["common_horizon_min"]
        times = np.unique(np.r_[0.0, np.geomspace(1e-4, end, 180)])
        model_path = (MODEL_DIR / case["model"]).relative_to(PROJECT_ROOT)
        for name, parameters in case["branches"].items():
            try:
                data = trajectory(model_path, parameters, times, initial=case["initial"],
                                  observables=case["observables"], config=config,
                                  slot="representative_" + name)
            except Exception as exc:
                qualification.append({"case_id": case["id"], "branch": name,
                                      "passed": False, "trajectory_passed": False,
                                      "error": portable(f"{type(exc).__name__}: {exc}")})
                continue
            endpoint = result["branches"][name]
            final_values = dict(zip(data["selections"], data["rows"][-1]))
            state_error = max(abs(final_values[f"[{s}]"] - v)
                              for s, v in endpoint["concentrations"].items())
            flux_error = max(abs(final_values[s] - v) for s, v in endpoint["fluxes"].items())
            trajectory_passed = state_error <= 1e-6 and flux_error <= 1e-7
            record = {"case_id": case["id"], "branch": name, "common_horizon_min": end,
                      "trajectory_endpoint_state_error_mM": state_error,
                      "trajectory_endpoint_flux_error_nmol_min_mg": flux_error,
                      "trajectory_passed": trajectory_passed}
            if not case["kind"].startswith("historical_"):
                record["native_nleq2_check"] = nleq2_endpoint_check(model_path, parameters, endpoint,
                    concentration_floors=case["floors"], observables=case["observables"],
                    config=config, slot="extension_nleq2_" + name)
            else:
                record["native_nleq2_check"] = {"not_requested": True,
                    "reason": "Historical rate-evaluation floors are retained. Native continuation remains the acceptance check."}
            record["passed"] = bool(trajectory_passed and
                record["native_nleq2_check"].get("passed", record["native_nleq2_check"].get("not_requested", False)))
            qualification.append(portable(record))
            write_json(Path(output) / "trajectories" / (case["id"] + "_" + name + ".json"), portable(data))
            for values in data["rows"]:
                trajectory_rows.append({"case_id": case["id"], "kind": case["kind"],
                                        "branch": name, **dict(zip(data["selections"], values))})
    write_table(Path(output) / "representative_trajectories.csv", trajectory_rows)
    write_json(Path(output) / "representative_qualification.json", qualification)
    return qualification


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--source-gate", type=Path, required=True)
    parser.add_argument("--extension-gate", type=Path,
                        default=Path("antimony_results/extensions_qualification_v1/qualification.json"))
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    os.chdir(PROJECT_ROOT)
    for path in (args.source_gate, args.extension_gate):
        gate = json.loads(path.read_text())
        if gate.get("passed") is not True:
            raise RuntimeError("Native qualification gate did not pass: " + str(path))
    output = args.output
    if output.exists():
        raise FileExistsError("Fresh result directory required")
    (output / "cases").mkdir(parents=True)
    (output / "trajectories").mkdir()
    config = RunConfig()
    original = Path("antimony_execution/models/original/NAA_ReliefValve_runnable.ant")
    reference = run_pair(original, {"Vmax_ASPNAT": 0.0}, {"Vmax_ASPNAT": 29.0},
                         config=config, case_id="fresh_canonical_calibration",
                         ledger=output / "attempts.jsonl", observables=["Vr_AAT"])
    write_json(output / "fresh_canonical_reference.json", portable(reference))
    if not reference["accepted"]:
        raise RuntimeError("Fresh native canonical reference did not qualify")
    fresh_off = reference["branches"]["off"]
    off_flux = fresh_off["fluxes"]["J_AAT"]
    designs = all_designs(off_flux)
    write_json(output / "designs.json", designs)
    metadata = {"engine": versions(), "canonical_literal_sha256": CANONICAL_SOURCE_SHA256,
                "canonical_runnable_sha256": digest(original),
                "source_gate": {"path": str(args.source_gate), "sha256": digest(args.source_gate)},
                "extension_gate": {"path": str(args.extension_gate), "sha256": digest(args.extension_gate)},
                "configuration": asdict(config),
                "fresh_reference_OFF_J_AAT": off_flux,
                "code_hashes": {str(p.relative_to(PROJECT_ROOT)): digest(p)
                                for p in sorted(HERE.rglob("*")) if p.is_file() and "__pycache__" not in p.parts},
                "shared_runner_sha256": digest(HERE.parent / "runner.py"),
                "old_numerical_outputs_used": False,
                "biological_rates_and_integration": "Native Antimony loaded with tellurium.loada"}
    write_json(output / "metadata.json", portable(metadata))
    results = []
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=context) as pool:
        tasks = {pool.submit(execute_case, case, str(output), asdict(config)): case["id"] for case in designs}
        with (output / "all_cases.jsonl").open("w") as stream:
            for future in as_completed(tasks):
                result = future.result()
                results.append(result)
                stream.write(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
                stream.flush()
                print(json.dumps({"completed": len(results), "case_id": result["id"],
                                  "accepted": result["accepted"]}), flush=True)
    results.sort(key=lambda x: x["id"])
    branches, pairs = branch_rows(results), paired_rows(results, off_flux)
    write_table(output / "all_branches.csv", branches)
    write_table(output / "all_pairs.csv", pairs)
    write_json(output / "all_pairs.json", pairs)
    matches = verify_off_matches(results, fresh_off)
    write_json(output / "off_matching_checks.json", matches)
    representative = make_trajectories_and_independent_checks(results, output, config)
    by_kind = {}
    for kind in sorted({r["design"]["kind"] for r in results}):
        subset = [r for r in results if r["design"]["kind"] == kind]
        pp = [r for r in pairs if r["kind"] == kind]
        changes = [r["delta_J_AAT"] for r in pp if r["accepted"]]
        percentages = [r["raw_relief_percent"] for r in pp if r["percentage_reportable"]]
        by_kind[kind] = {"groups": len(subset), "accepted_groups": sum(r["accepted"] for r in subset),
                         "pairs": len(pp), "accepted_pairs": sum(r["accepted"] for r in pp),
                         "initial_attempt_failures": sum(r["initial_attempt_failed"] for r in subset),
                         "successful_retries": sum(r["successful_retry"] for r in subset),
                         "delta_J_AAT_range": [min(changes), max(changes)] if changes else None,
                         "reportable_percent_range": [min(percentages), max(percentages)] if percentages else None}
    summary = {"groups": len(results), "branches": len(branches), "pairs": len(pairs),
               "accepted_groups": sum(r["accepted"] for r in results),
               "accepted_branches": sum(r["accepted"] for r in branches),
               "accepted_pairs": sum(r["accepted"] for r in pairs),
               "attempts": sum(r["attempt_count"] for r in results),
               "initial_attempt_failures": sum(r["initial_attempt_failed"] for r in results),
               "successful_retries": sum(r["successful_retry"] for r in results),
               "final_ineligible_groups": [r["id"] for r in results if not r["accepted"]],
               "off_matching_checks": len(matches), "off_matching_passed": all(c["passed"] for c in matches),
               "representative_checks": len(representative),
               "representative_checks_passed": all(c["passed"] for c in representative),
               "by_kind": by_kind, "physiological_validation_claimed": False,
               "old_numerical_outputs_used": False}
    write_json(output / "summary.json", summary)
    manifest = [{"path": str(p.relative_to(output)), "size": p.stat().st_size, "sha256": digest(p)}
                for p in sorted(output.rglob("*")) if p.is_file()]
    write_json(output / "manifest.json", manifest)
    print(json.dumps({"complete": True, **summary}), flush=True)


if __name__ == "__main__":
    main()
