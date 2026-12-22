# Author: Narayanan Puthillathu
from collections import Counter, defaultdict
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
THRESHOLD = 1e-8

def verify(name, expected_groups, expected_branches):
    groups = set()
    totals = 0
    signs = defaultdict(Counter)
    off_export = {}
    with (ROOT / name / "cases.jsonl").open() as source:
        for line in source:
            case = json.loads(line)
            branches = case["branches"]
            design = case["design"]
            assert case["accepted"]
            if name == "pingpong":
                key = (case["variant"], design["kind"])
            else:
                key = (case["bilateral"], case["sink"])
            identifier = key, design["id"]
            assert identifier not in groups
            groups.add(identifier)
            totals += len(branches)
            off = branches["off"]["fluxes"]
            if name == "bilateral_sink" and not case["sink"]:
                off_export[identifier] = off["J_export"]
            for branch_name, branch in branches.items():
                assert branch["accepted"] and branch["extension_checks"]["passed"]
                observables = branch["observables"]
                assert abs(observables["C_ledger_residual"]) < THRESHOLD
                if name == "pingpong" and case["variant"] == "pingpong":
                    for prefix in ("pp", "pc") if "external" in branches else ("pp",):
                        for equilibrium in ("Keq_loop", "Haldane_squared"):
                            assert math.isclose(observables[f"{prefix}_{equilibrium}"], 6.6, rel_tol=1e-12)
                if name == "bilateral_sink":
                    sink_flux = case["sink"] * branch["concentrations"]["aKG_c"]
                    assert math.isclose(branch["fluxes"]["J_aKG_c_sink"], sink_flux, rel_tol=1e-12, abs_tol=1e-12)
                if branch_name != "off":
                    change = branch["fluxes"]["J_AAT"] - off["J_AAT"]
                    sign = "zero" if abs(change) <= THRESHOLD else "positive" if change > 0 else "negative"
                    signs[key, branch_name][sign] += 1
    assert (len(groups), totals) == (expected_groups, expected_branches)
    if name == "pingpong":
        for law in ("effective", "pingpong"):
            assert signs[(law, "finite_oaa"), "on"] == {"positive": 156, "zero": 4}
            assert signs[(law, "conserved_compartments"), "matrix"] == {"positive": 32}
            assert signs[(law, "conserved_compartments"), "external"] == {"negative": 24, "zero": 8}
    else:
        assert len(off_export) == 64
        for (key, case_id), value in off_export.items():
            assert abs(value - off_export[(not key[0], 0.0), case_id]) < THRESHOLD
        for sink, increases in ((0.0, 8), (0.05, 9), (0.5, 15)):
            assert signs[(False, sink), "external"] == {"negative": 24, "zero": 8}
            assert signs[(True, sink), "external"] == {"positive": increases, "negative": 32-increases}
            assert signs[(True, sink), "matrix"] == signs[(False, sink), "matrix"] == {"positive": 32}
    return {"groups": len(groups), "branches": totals}

if __name__ == "__main__":
    print(json.dumps({"check": "structural sensitivities", "pingpong": verify("pingpong", 384, 832),
                      "bilateral_sink": verify("bilateral_sink", 192, 576)}))
