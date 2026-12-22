# Author: Narayanan Puthillathu
"""Native Antimony and Tellurium execution with explicit numerical receipts.

This module has no biological rate law or Python ODE right hand side.  Every
rate, derivative and integration is evaluated by the executable Antimony model.
Species values passed in ``parameters`` or ``initial`` are concentrations.
Compartments are fixed during a run and their values are numerical microlitres
under the separately documented common protein normalization.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import copy
from datetime import datetime, timezone
from functools import lru_cache
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import time
import xml.etree.ElementTree as ET

import numpy as np
import tellurium as te
import antimony
import roadrunner


@dataclass(frozen=True)
class RunConfig:
    relative_tolerance: float = 1e-10
    absolute_concentration_tolerance: float = 1e-13
    maximum_num_steps: int = 100000
    residual_absolute: float = 1e-9
    residual_scaled: float = 1e-7
    nonnegative_tolerance: float = 1e-12
    balance_tolerance: float = 1e-9
    horizons: tuple[float, ...] = (100., 300., 1000., 3000., 10000., 30000.,
                                  100000., 300000., 1000000., 3000000., 10000000.)
    continuation_minimum: float = 1000.
    continuation_fraction: float = .25
    continuation_absolute: float = 1e-7
    continuation_relative: float = 1e-6
    flux_drift_absolute: float = 1e-9
    flux_drift_relative: float = 1e-6
    retry_tolerance_factor: float = .1
    maximum_attempts: int = 2
    nleq2_check: bool = False


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def json_safe(value):
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [json_safe(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        return float(value) if math.isfinite(float(value)) else None
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, Path):
        return str(value)
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(json_safe(value), indent=2, allow_nan=False) + "\n")


def log_event(ledger, event, **data):
    if ledger is None:
        return
    entry = json.dumps(json_safe({"utc": utc(), "event": event, **data}),
                       separators=(",", ":"), allow_nan=False) + "\n"
    p = Path(ledger)
    p.parent.mkdir(parents=True, exist_ok=True)
    fd = os.open(p, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    try:
        os.write(fd, entry.encode())
    finally:
        os.close(fd)


def versions():
    return {"python": platform.python_version(), "tellurium": te.__version__,
            "antimony": antimony.__version__, "libroadrunner": roadrunner.__version__,
            "numpy": np.__version__, "engine": "Tellurium loada and native RoadRunner CVODE"}


@lru_cache(maxsize=32)
def source_metadata(path, source_hash):
    """Inspect the SBML emitted by Antimony.  Never construct an SBML model."""
    source = Path(path).read_text()
    if sha256(source.encode()) != source_hash:
        raise RuntimeError("Antimony source changed while a run was being prepared")
    rr = te.loada(source)
    sbml = rr.getSBML()
    root = ET.fromstring(sbml)
    ns = {"s": root.tag.split("}")[0].lstrip("{")}
    model = root.find("s:model", ns)
    species = {e.attrib["id"]: e.attrib for e in model.findall("s:listOfSpecies/s:species", ns)}
    compartments = {e.attrib["id"]: e.attrib for e in model.findall("s:listOfCompartments/s:compartment", ns)}
    rules = model.findall("s:listOfRules/*", ns)
    assignment_targets = [e.attrib["variable"] for e in rules if e.tag.endswith("assignmentRule")]
    if any(e.tag.endswith("rateRule") for e in rules):
        raise ValueError("Shared acceptance adapter requires reaction-governed floating species. Use explicit Antimony reactions.")
    if any(v.get("constant", "true") != "true" for v in compartments.values()):
        raise ValueError("Shared adapter requires constant compartment volumes")
    ids = list(rr.getFloatingSpeciesIds())
    result = {"source_path": str(path), "source_sha256": source_hash,
              "compiled_sbml_sha256": sha256(sbml.encode()),
              "model_name": model.attrib.get("id"), "species_ids": ids,
              "boundary_ids": list(rr.getBoundarySpeciesIds()),
              "reaction_ids": list(rr.getReactionIds()),
              "compartment_ids": list(compartments),
              "species_compartments": {s: species[s]["compartment"] for s in species},
              "assignment_targets": assignment_targets,
              "initial_concentrations": dict(zip(ids, rr.getFloatingSpeciesConcentrations())),
              "versions": versions()}
    return json_safe(result)


# Cache a separate native executable for each branch and role in each process.
# resetAll restores original Antimony initial conditions and parameter values.
# The reset semantics are verified in the recorded runtime qualification.
_NATIVE_CACHE = {}


def load_model(model_path, parameters=None, *, initial=None, config=None, slot="query"):
    """Load real .ant text using tellurium.loada and set native parameters.

    A process-local executable may be reset and reused.  It is never rebuilt
    from Python equations.  A changed Antimony hash always makes a new entry.
    Callers must not use a returned instance concurrently with the same slot.
    """
    path = Path(model_path).resolve()
    raw = path.read_bytes()
    if path.suffix != ".ant":
        raise ValueError("Production input must be a human-readable .ant source")
    digest = sha256(raw)
    meta = source_metadata(str(path), digest)
    key = (str(path), digest, slot)
    if key not in _NATIVE_CACHE:
        _NATIVE_CACHE[key] = te.loada(raw.decode("utf-8"))
    rr = _NATIVE_CACHE[key]
    rr.resetAll()
    # Preserve model-declared concentrations when a case changes a volume.
    declared_species = set(meta["species_compartments"]) - set(meta["assignment_targets"])
    declared_concentrations = {s: float(rr[f"[{s}]"]) for s in declared_species}
    parameters = dict(parameters or {})
    # Changing a volume must precede setting concentrations at that volume.
    for key in meta["compartment_ids"]:
        if key in parameters:
            rr[key] = float(parameters.pop(key))
    for sid, value in declared_concentrations.items():
        rr[f"[{sid}]"] = value
    species_ids = set(meta["species_compartments"])
    for key, value in parameters.items():
        if key in meta["assignment_targets"]:
            raise ValueError(f"Cannot override native assignment-rule target {key}")
        rr[f"[{key}]" if key in species_ids else key] = float(value)
    for key, value in (initial or {}).items():
        if key not in species_ids:
            raise KeyError(f"Initial override is not a declared species: {key}")
        if key in meta["assignment_targets"]:
            raise ValueError(f"Cannot initialize native assignment-rule target {key}")
        rr[f"[{key}]"] = float(value)
    configure(rr, meta, config or RunConfig())
    return rr, meta


def configure(rr, meta, config):
    """Set explicit native amount tolerances in floating-species order."""
    rr.setIntegrator("cvode")
    rr.integrator.stiff = True
    rr.integrator.relative_tolerance = config.relative_tolerance
    amount_atol = [config.absolute_concentration_tolerance *
                   float(rr[meta["species_compartments"][sid]]) for sid in meta["species_ids"]]
    rr.integrator.absolute_tolerance = amount_atol
    rr.integrator.maximum_num_steps = config.maximum_num_steps
    rr.integrator.variable_step_size = False
    got = np.asarray(rr.integrator.absolute_tolerance, dtype=float)
    if got.shape != (len(amount_atol),) or not np.array_equal(got, amount_atol):
        raise RuntimeError("Native CVODE did not retain the explicit amount-tolerance vector")


def native_snapshot(rr, meta, *, concentration_floors=None, observables=None, config=None):
    """Return native rates and species values with volume-aware residuals."""
    config = config or RunConfig()
    ids = meta["species_ids"]
    conc = np.asarray(rr.getFloatingSpeciesConcentrations(), dtype=float)
    amounts = np.asarray(rr.getFloatingSpeciesAmounts(), dtype=float)
    native_derivatives = np.asarray(rr.getRatesOfChange(), dtype=float)
    reaction_rates = np.asarray(rr.getReactionRates(), dtype=float)
    volumes = np.asarray([float(rr[meta["species_compartments"][s]]) for s in ids])
    # Installed RoadRunner amount derivative semantics are checked by a volume-2
    # model in qualification.  There are no rate rules or variable volumes.
    amount_derivatives = native_derivatives
    derivatives = amount_derivatives / volumes
    matrix = np.asarray(rr.getFullStoichiometryMatrix(), dtype=float)
    amount_balance_error = float(np.max(np.abs(amount_derivatives - matrix @ reaction_rates)))
    floors = np.asarray([(concentration_floors or {}).get(s, 1e-8 if s.lower().startswith("oaa") else 1e-6) for s in ids])
    if np.any(floors <= 0):
        raise ValueError("All concentration residual floors must be positive")
    residual = float(np.max(np.abs(derivatives)))
    scaled = float(np.max(np.abs(derivatives) / np.maximum(np.abs(conc), floors)))
    finite = bool(np.isfinite(np.r_[conc, amounts, derivatives, reaction_rates, volumes]).all())
    nonnegative = bool(np.min(conc) >= -config.nonnegative_tolerance)
    gates = {"finite": finite, "nonnegative": nonnegative,
             "absolute_residual": residual <= config.residual_absolute,
             "scaled_residual": scaled <= config.residual_scaled,
             "native_amount_balance": amount_balance_error <= config.balance_tolerance,
             "positive_compartment_volumes": bool(np.all(volumes > 0))}
    selected = {name: float(rr[name]) for name in (observables or [])}
    return json_safe({"time_min": float(rr.getValue("time")), "concentrations": dict(zip(ids, conc)),
        "amounts": dict(zip(ids, amounts)), "fluxes": dict(zip(meta["reaction_ids"], reaction_rates)),
        "derivatives_mM_min": dict(zip(ids, derivatives)),
        "derivatives_nmol_min": dict(zip(ids, amount_derivatives)),
        "native_rates_of_change": native_derivatives.tolist(),
        "native_rate_of_change_semantics": "amount per minute in floating-species order",
        "species_volumes": dict(zip(ids, volumes)), "residual_floors_mM": dict(zip(ids, floors)),
        "absolute_tolerance_amount_vector": np.asarray(rr.integrator.absolute_tolerance).tolist(),
        "absolute_tolerance_species_order": ids, "relative_tolerance": float(rr.integrator.relative_tolerance),
        "residual": residual, "scaled_residual": scaled, "minimum_concentration": float(np.min(conc)),
        "amount_balance_error": amount_balance_error, "observables": selected,
        "checks": gates, "accepted": all(gates.values())})


def _initial_for(initial, branch):
    if initial is None:
        return None
    if initial and all(isinstance(v, dict) for v in initial.values()):
        return initial.get(branch)
    return initial


def _verify_native_time(rr, requested):
    actual = float(rr.getValue("time"))
    if abs(actual - requested) > 1e-12 * max(1., abs(requested)):
        raise RuntimeError(f"Native endpoint time {actual} differs from requested time {requested}")


def _drift(before, after, config):
    ids = list(before["concentrations"])
    y0 = np.asarray([before["concentrations"][s] for s in ids])
    y1 = np.asarray([after["concentrations"][s] for s in ids])
    flux_ids = list(before["fluxes"])
    f0 = np.asarray([before["fluxes"][s] for s in flux_ids])
    f1 = np.asarray([after["fluxes"][s] for s in flux_ids])
    dy = np.abs(y1 - y0)
    df = np.abs(f1 - f0)
    state_bound = config.continuation_absolute + config.continuation_relative * np.maximum(np.abs(y0), np.abs(y1))
    flux_bound = config.flux_drift_absolute + config.flux_drift_relative * np.maximum(np.abs(f0), np.abs(f1))
    return {"state_absolute_drift": float(np.max(dy)), "state_scaled_drift": float(np.max(dy / state_bound)),
            "flux_absolute_drift": float(np.max(df)), "flux_scaled_drift": float(np.max(df / flux_bound)),
            "passed": bool(np.all(dy <= state_bound) and np.all(df <= flux_bound) and after["accepted"])}


def nleq2_endpoint_check(model_path, parameters, endpoint, *, concentration_floors=None,
                         observables=None, config=None, slot="nleq2"):
    """Independent native steady-state algebraic check after CVODE settling."""
    config = config or RunConfig()
    rr, meta = load_model(model_path, parameters, initial=endpoint["concentrations"], config=config, slot=slot)
    try:
        rr.setSteadyStateSolver("nleq2")
        solver = rr.getSteadyStateSolver()
        names = list(solver.getSettings())
        if "allow_presimulation" in names:
            solver.setValue("allow_presimulation", False)
        if "allow_approx" in names:
            solver.setValue("allow_approx", False)
        if "relative_tolerance" in names:
            solver.setValue("relative_tolerance", 1e-10)
        residual = float(rr.steadyState())
        after = native_snapshot(rr, meta, concentration_floors=concentration_floors,
                                observables=observables, config=config)
        drift = _drift(endpoint, after, config)
        return {"method": "RoadRunner nleq2 without presimulation", "solver_residual": residual,
                "endpoint": after, **drift}
    except Exception as exc:
        return {"method": "RoadRunner nleq2", "passed": False,
                "error": f"{type(exc).__name__}: {exc}"}


def run_group(model_path, branches, *, initial=None, concentration_floors=None,
              observables=None, config=None, case_id=None, ledger=None):
    """Settle all branches on the same horizons and continue each natively.

    ``branches`` maps a label to a dictionary of parameter values.  All source
    defaults remain active unless explicitly overridden.  Every branch begins
    from the declared Antimony initial state unless ``initial`` is supplied.
    Failures, unsuccessful horizons and full retry histories are retained.
    """
    config = config or RunConfig()
    if isinstance(config, dict):
        config = RunConfig(**config)
    if not branches:
        raise ValueError("At least one branch is required")
    attempts = []
    all_history = {name: [] for name in branches}
    first_converged = {name: None for name in branches}
    first_gate_receipt = {name: None for name in branches}
    start = time.monotonic()
    last_results = {}
    meta = None
    log_event(ledger, "group_started", case_id=case_id, model_path=str(model_path), branches=branches,
              initial=initial, config=asdict(config))
    for attempt_index in range(config.maximum_attempts):
        factor = config.retry_tolerance_factor ** attempt_index
        current_config = replace(config, relative_tolerance=config.relative_tolerance * factor,
            absolute_concentration_tolerance=config.absolute_concentration_tolerance * factor,
            maximum_num_steps=config.maximum_num_steps * (10 ** attempt_index))
        attempt = {"index": attempt_index + 1, "method": "native CVODE BDF",
                   "config": asdict(current_config), "started_utc": utc(), "branches": {}, "accepted": False}
        engines = {}
        snapshots = {}
        try:
            for name, parameters in branches.items():
                rr, meta = load_model(model_path, parameters, initial=_initial_for(initial, name),
                                      config=current_config, slot=f"group_{name}")
                engines[name] = rr
                attempt["branches"][name] = {"initial": native_snapshot(rr, meta,
                    concentration_floors=concentration_floors, observables=observables, config=current_config), "horizons": []}
            for horizon in config.horizons:
                for name, rr in engines.items():
                    before = float(rr.getValue("time"))
                    rr.simulate(before, float(horizon), 2)
                    _verify_native_time(rr, float(horizon))
                    snap = native_snapshot(rr, meta, concentration_floors=concentration_floors,
                                           observables=observables, config=current_config)
                    snapshots[name] = snap
                    row = {"attempt": attempt_index + 1, "horizon_min": horizon,
                           "residual": snap["residual"], "scaled_residual": snap["scaled_residual"],
                           "minimum_concentration": snap["minimum_concentration"],
                           "amount_balance_error": snap["amount_balance_error"], "accepted": snap["accepted"]}
                    attempt["branches"][name]["horizons"].append(row)
                    all_history[name].append(row)
                    log_event(ledger, "horizon_checked", case_id=case_id, branch=name, **row)
                    if snap["accepted"] and first_converged[name] is None:
                        first_converged[name] = horizon
                        first_gate_receipt[name] = {"attempt": attempt_index + 1, "horizon_min": horizon}
                if all(snap["accepted"] for snap in snapshots.values()):
                    duration = max(config.continuation_minimum, config.continuation_fraction * horizon)
                    common_end = float(horizon + duration)
                    continued = {}
                    for name, parameters in branches.items():
                        tight = replace(current_config,
                            relative_tolerance=current_config.relative_tolerance * .1,
                            absolute_concentration_tolerance=current_config.absolute_concentration_tolerance * .1)
                        check_rr, check_meta = load_model(model_path, parameters,
                            initial=snapshots[name]["concentrations"], config=tight, slot=f"continuation_{name}")
                        check_rr.model.setTime(float(horizon))
                        check_rr.simulate(float(horizon), common_end, 2)
                        _verify_native_time(check_rr, common_end)
                        after = native_snapshot(check_rr, check_meta,
                            concentration_floors=concentration_floors, observables=observables, config=current_config)
                        continuation = {"start_time_min": horizon, "duration_min": duration,
                            "common_horizon_min": common_end, "method": "freshly reset native CVODE with tenfold tighter tolerances",
                            **_drift(snapshots[name], after, config)}
                        after["continuation"] = continuation
                        after["settled_before_continuation"] = snapshots[name]
                        after["first_converged_time_min"] = first_converged[name]
                        after["first_numerical_gate"] = first_gate_receipt[name]
                        after["plateau_acceptance_horizon_min"] = common_end if continuation["passed"] else None
                        after["accepted"] = bool(after["accepted"] and continuation["passed"])
                        continued[name] = after
                        log_event(ledger, "continuation_checked", case_id=case_id, branch=name,
                                  attempt=attempt_index + 1, **continuation)
                    snapshots = continued
                    if all(snap["accepted"] for snap in snapshots.values()):
                        attempt["accepted"] = True
                        attempt["common_horizon_min"] = common_end
                        break
                    # A failed plateau check is kept.  The original native
                    # trajectories continue uniformly to the next horizon.
            last_results = snapshots
            for name, snap in snapshots.items():
                attempt["branches"][name]["endpoint"] = snap
            if attempt["accepted"] and config.nleq2_check:
                for name, parameters in branches.items():
                    check = nleq2_endpoint_check(model_path, parameters, last_results[name],
                        concentration_floors=concentration_floors, observables=observables,
                        config=config, slot=f"nleq2_{name}")
                    last_results[name]["nleq2"] = check
                    last_results[name]["accepted"] = bool(last_results[name]["accepted"] and check["passed"])
                attempt["accepted"] = all(r["accepted"] for r in last_results.values())
        except Exception as exc:
            attempt["error"] = f"{type(exc).__name__}: {exc}"
            attempt["error_at_native_times"] = {k: float(r.getValue("time")) for k, r in engines.items()}
            last_results = snapshots
            log_event(ledger, "native_attempt_failed", case_id=case_id, attempt=attempt_index + 1,
                      error=attempt["error"], native_times=attempt["error_at_native_times"])
        attempt["finished_utc"] = utc()
        attempts.append(attempt)
        log_event(ledger, "attempt_completed", case_id=case_id, attempt=attempt_index + 1,
                  accepted=attempt["accepted"], error=attempt.get("error"))
        if attempt["accepted"]:
            break
    accepted = bool(attempts[-1]["accepted"])
    # Keep immutable attempt snapshots separate from the decorated final view.
    last_results = copy.deepcopy(last_results)
    for name in branches:
        if name not in last_results:
            last_results[name] = {"accepted": False, "error": attempts[-1].get("error", "no native endpoint")}
        last_results[name]["accepted"] = bool(accepted and last_results[name].get("accepted", False))
        last_results[name]["parameters"] = dict(branches[name])
        last_results[name]["attempts"] = [{"index": a["index"], "accepted": a["accepted"],
            "error": a.get("error"), **a["branches"].get(name, {})} for a in attempts]
        last_results[name]["horizon_history"] = all_history[name]
    result = {"id": case_id, "accepted": accepted, "eligibility": "numerically_accepted" if accepted else "numerically_ineligible",
        "branches": last_results, "common_horizon_min": attempts[-1].get("common_horizon_min"),
        "attempts": attempts, "attempt_count": len(attempts), "initial_attempt_failed": not attempts[0]["accepted"],
        "native_solver_exceptions": sum("error" in a for a in attempts),
        "successful_retry": bool(accepted and len(attempts) > 1), "metadata": meta,
        "config": asdict(config), "elapsed_seconds": time.monotonic() - start,
        "source_of_rates_and_derivatives": "native Antimony executable loaded by tellurium.loada"}
    log_event(ledger, "group_completed", case_id=case_id, accepted=accepted,
        attempt_count=len(attempts), common_horizon_min=result["common_horizon_min"],
        result_sha256=sha256(json.dumps(json_safe(result), sort_keys=True, separators=(",", ":")).encode()))
    return json_safe(result)


def run_single(model_path, parameters=None, **kwargs):
    result = run_group(model_path, {"single": parameters or {}}, **kwargs)
    branch = result["branches"]["single"]
    branch["metadata"] = result["metadata"]
    branch["config"] = result["config"]
    branch["common_horizon_min"] = result["common_horizon_min"]
    branch["group_attempts"] = result["attempts"]
    return branch


def run_pair(model_path, off_parameters, on_parameters, **kwargs):
    return run_group(model_path, {"off": off_parameters, "on": on_parameters}, **kwargs)


def trajectory(model_path, parameters, times, *, initial=None, observables=None,
               config=None, slot="trajectory"):
    """Return requested native concentration, reaction and assignment selections."""
    times = np.asarray(times, dtype=float)
    if len(times) < 2 or times[0] != 0 or np.any(np.diff(times) <= 0):
        raise ValueError("Trajectory times must start at zero and increase strictly")
    rr, meta = load_model(model_path, parameters, initial=initial, config=config, slot=slot)
    selections = ["time"] + [f"[{s}]" for s in meta["species_ids"]] + meta["reaction_ids"] + list(observables or [])
    rows = [[float(rr[s]) for s in selections]]
    for end in times[1:]:
        rr.simulate(float(rr.getValue("time")), float(end), 2)
        _verify_native_time(rr, float(end))
        rows.append([float(rr[s]) for s in selections])
    return {"selections": selections, "rows": rows, "metadata": meta,
            "initial": dict(initial or {}), "parameters": parameters}
