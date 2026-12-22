# Author: Narayanan Puthillathu
"""Qualify literal-equation provenance and native runtime semantics."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import sys

import numpy as np
import tellurium as te

EXECUTION = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXECUTION))
from runner import (RunConfig, load_model, native_snapshot, run_pair, trajectory,
                    versions, write_json, sha256)


def tokens(text):
    return re.findall(r"[A-Za-z_][A-Za-z_0-9]*|(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|:=|->|<->|\S",
                      re.sub(r"//[^\n]*", "", text))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    original = EXECUTION / "models/original/NAA_ReliefValve_original.ant"
    runnable = EXECUTION / "models/original/NAA_ReliefValve_runnable.ant"
    source = original.read_text()
    fixed = runnable.read_text()
    record = {"versions": versions(), "original_sha256": sha256(original.read_bytes()),
              "runnable_sha256": sha256(runnable.read_bytes()),
              "comment_stripped_token_identity": tokens(source) == tokens(fixed),
              "token_count": len(tokens(source)),
              "source_gate": "Unmodified submitted equations with executable formatting only"}
    try:
        te.loada(source)
        record["unmodified_listing_loads"] = True
    except Exception as exc:
        record["unmodified_listing_loads"] = False
        record["unmodified_listing_parser_error"] = str(exc)
    rr, meta = load_model(runnable)
    record["metadata"] = meta
    record["initial_state"] = dict(zip(rr.getFloatingSpeciesIds(), rr.getFloatingSpeciesConcentrations()))
    assert record["initial_state"] == {"Asp": .05, "aKG": .05, "NAA": .01}
    rr["Vmax_ASPNAT"] = .25
    rr["OAA"] = .1
    rr["Asp"] = 9
    rr.resetAll()
    record["reset_check"] = {"Vmax_ASPNAT": rr["Vmax_ASPNAT"], "OAA": rr["OAA"], "Asp": rr["Asp"]}
    assert record["reset_check"] == {"Vmax_ASPNAT": 29., "OAA": .00016, "Asp": .05}
    toy_source = "model NativeVolumeCheck(); compartment c=2; species X in c; X=3; J: X ->; 4*X; end\n"
    toy_path = out / "native_volume_check.ant"
    toy_path.write_text(toy_source)
    toy, toy_meta = load_model(toy_path)
    toy_snap = native_snapshot(toy, toy_meta)
    record["volume_semantics"] = toy_snap
    assert toy_snap["concentrations"]["X"] == 3
    assert toy_snap["amounts"]["X"] == 6
    assert toy_snap["native_rates_of_change"] == [-12.]
    assert toy_snap["derivatives_mM_min"]["X"] == -6
    assert toy_snap["amount_balance_error"] == 0
    assert toy_snap["absolute_tolerance_amount_vector"] == [2e-13]
    resized, resized_meta = load_model(toy_path, {"c": 5.}, slot="resized")
    resized_snap = native_snapshot(resized, resized_meta)
    record["volume_change_preserves_declared_concentrations"] = resized_snap
    assert resized_snap["concentrations"]["X"] == 3.
    assert resized_snap["amounts"]["X"] == 15.
    assert resized_snap["absolute_tolerance_amount_vector"] == [5e-13]
    result = run_pair(runnable, {"Vmax_ASPNAT": 0.}, {}, config=RunConfig(nleq2_check=True),
                      case_id="original_literal_equation_replay", ledger=out / "ledger.jsonl")
    write_json(out / "literal_equation_replay.json", result)
    record["literal_replay_accepted"] = result["accepted"]
    record["literal_replay_branches"] = {k: {"concentrations": v["concentrations"], "fluxes": v["fluxes"],
        "residual": v["residual"], "scaled_residual": v["scaled_residual"],
        "continuation": v.get("continuation"), "nleq2": v.get("nleq2")} for k, v in result["branches"].items()}
    # Native explicit Runge-Kutta checks the early transient independently of
    # CVODE BDF without translating the biological equations to Python.
    checks = []
    for enabled in (False, True):
        params = {} if enabled else {"Vmax_ASPNAT": 0.}
        cv, _ = load_model(runnable, params, slot=f"rk_cv_{enabled}")
        rk, _ = load_model(runnable, params, slot=f"rk_rk_{enabled}")
        cv.simulate(0., .1, 2)
        rk.setIntegrator("rk45")
        names = list(rk.integrator.getSettings())
        rk.integrator.variable_step_size = False
        rk.integrator.maximum_time_step = 1e-5
        rk.integrator.epsilon = 1e-14
        for key, value in (("relative_tolerance", 1e-10), ("absolute_tolerance", 1e-13)):
            if key in names:
                rk.integrator.setValue(key, value)
        rk.simulate(0., .1, 10001)
        error = float(np.max(np.abs(cv.getFloatingSpeciesConcentrations() - rk.getFloatingSpeciesConcentrations())))
        native_time = float(rk.getValue("time"))
        checks.append({"aspnat_on": enabled, "end_time_min": .1, "maximum_concentration_difference_mM": error,
                       "native_rk45_time_min": native_time,
                       "settings": {k: rk.integrator.getValue(k) for k in names},
                       "passed": error < 1e-7 and abs(native_time - .1) < 1e-12,
                       "methods": ["CVODE BDF", "native rk45"]})
    record["independent_early_transient_checks"] = checks
    record["passed"] = bool(record["comment_stripped_token_identity"] and result["accepted"] and all(x["passed"] for x in checks))
    times = np.unique(np.r_[0., np.geomspace(1e-7, 10000., 1200)])
    for name, p in (("off", {"Vmax_ASPNAT": 0.}), ("on", {})):
        tr = trajectory(runnable, p, times, slot=f"dense_{name}")
        write_json(out / f"original_{name}_trajectory.json", tr)
        import csv
        with (out / f"original_{name}_trajectory.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(tr["selections"])
            writer.writerows(tr["rows"])
    write_json(out / "qualification.json", record)
    write_json(out / "manifest.json", {p.name: sha256(p.read_bytes()) for p in out.iterdir() if p.is_file()})
    print(json.dumps({"passed": record["passed"], "out": str(out),
                      "source_sha256": record["original_sha256"], "runnable_sha256": record["runnable_sha256"]}))
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
