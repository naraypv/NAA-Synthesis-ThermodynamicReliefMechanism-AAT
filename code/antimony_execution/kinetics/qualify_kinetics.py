# Author: Narayanan Puthillathu
"""Mathematical qualification of the authored native Antimony laws."""
from pathlib import Path
import argparse
import itertools
import json
import sys

import numpy as np

EXECUTION = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXECUTION))
sys.path.insert(0, str(EXECUTION / "core"))
from runner import load_model, write_json, sha256, versions
from design import model_path, ORIGINAL, defaults, matched, off_reference


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    records = []
    def check(name, error, bound, **details):
        records.append({"name": name, "error": float(error), "bound": float(bound),
                        "passed": bool(np.isfinite(error) and abs(error) <= bound), **details})
    rng = np.random.default_rng(20261122)
    # Native original and native authored effective model are queried at the
    # same independent positive states. No Python copy of either law is used.
    original, _ = load_model(ORIGINAL, slot="equivalence_original")
    effective, _ = load_model(model_path(), slot="equivalence_effective")
    for i in range(50):
        state = np.exp(rng.uniform(np.log(1e-5), np.log(30.), 3))
        for rr in (original, effective):
            for sid, value in zip(("Asp", "aKG", "NAA"), state):
                rr[f"[{sid}]"] = value
        error = np.max(np.abs(original.getReactionRates() - effective.getReactionRates()[:5]))
        check("native_original_effective_identity", error, 1e-10, sample=i)
    for law in ("effective", "pingpong"):
        rr, _ = load_model(model_path(law), slot=f"equilibrium_{law}")
        for akg in (.001, .05, .5, 5.):
            asp_eq = rr["Keq_AAT"] * rr["[Glu]"] * rr["[OAA]"] / akg
            rr["[aKG]"] = akg
            rr["[Asp]"] = asp_eq
            check(f"{law}_equilibrium_zero", rr["J_AAT"], 1e-9)
            rr["[Asp]"] = .5 * asp_eq
            forward = float(rr["J_AAT"])
            rr["[Asp]"] = 1.5 * asp_eq
            reverse = float(rr["J_AAT"])
            check(f"{law}_reversal", 0. if forward > 0 and reverse < 0 else 1., 0., forward=forward, reverse=reverse)
    for f, r in itertools.product((.1, .5, .9), repeat=2):
        rr, _ = load_model(model_path("pingpong"), {"pp_forward_fraction": f, "pp_reverse_fraction": r}, slot="microscopic")
        e = float(rr["pp_enzyme_pool_mM"])
        a1, am1, a2, am2, b1, bm1, b2, bm2 = [float(rr[k]) for k in
            ("pp_a1", "pp_am1", "pp_a2", "pp_am2", "pp_b1", "pp_bm1", "pp_b2", "pp_bm2")]
        vf = e * a2 * b2 / (a2 + b2)
        vr = e * am1 * bm1 / (am1 + bm1)
        reconstructed = {"Vf_AAT": vf, "Km_Glu": vf / e * (am1 + a2) / (a1 * a2),
            "Km_OAA": vf / e * (bm1 + b2) / (b1 * b2),
            "Km_aKG": vr / e * (am1 + a2) / (am2 * am1),
            "Km_Asp_AAT": vr / e * (bm1 + b2) / (bm2 * bm1),
            "Keq_AAT": a1 * a2 * b1 * b2 / (am1 * am2 * bm1 * bm2)}
        for key, value in reconstructed.items():
            check("apparent_parameter_reconstruction", value - rr[key], 1e-10 * max(1., abs(rr[key])),
                  parameter=key, forward_fraction=f, reverse_fraction=r)
        check("positive_microscopic_constants", 0. if min(a1, am1, a2, am2, b1, bm1, b2, bm2) > 0 else 1., 0.)
        check("native_squared_Haldane", rr["pp_Haldane_squared"] - rr["Keq_AAT"], 1e-10)
        for i in range(30):
            values = np.exp(rng.uniform(np.log(1e-5), np.log(100.), 4))
            for sid, value in zip(("Glu", "OAA", "aKG", "Asp"), values):
                rr[f"[{sid}]"] = value
            u = np.asarray([float(rr[f"pp_u{j}"]) for j in range(4)])
            w = np.asarray([float(rr[f"pp_w{j}"]) for j in range(4)])
            generator = np.zeros((4, 4))
            for j in range(4):
                nxt = (j + 1) % 4
                generator[nxt, j] += u[j]
                generator[j, j] -= u[j]
                generator[j, nxt] += w[j]
                generator[nxt, nxt] -= w[j]
            generator[-1, :] = 1.
            b = np.zeros(4)
            b[-1] = 1.
            occupancy = np.linalg.solve(generator, b)
            independent = e * (occupancy[0] * u[0] - occupancy[1] * w[0])
            native = float(rr["J_AAT"])
            check("native_tree_rate_vs_stationary_linear_system", native - independent,
                2e-8 * max(1., abs(native)), forward_fraction=f, reverse_fraction=r, sample=i)
        for direction in ("forward", "reverse"):
            for sid in ("Glu", "OAA", "aKG", "Asp"):
                rr[f"[{sid}]"] = 0.
            if direction == "forward":
                rr["[Glu]"] = 1e10
                rr["[OAA]"] = 1e10
                target = vf
            else:
                rr["[aKG]"] = 1e10
                rr["[Asp]"] = 1e10
                target = -vr
            check("native_pingpong_saturation", rr["J_AAT"] - target, 1e-5 * abs(target), direction=direction)
    for voltage, ph in itertools.product((-.18, -.15, -.1, 0.), (0., .3, .6)):
        rr, _ = load_model(model_path("effective", "bilateral"),
                            {"agc_dpsi_V": voltage, "agc_pH_m": 7.2 + ph}, slot="agc")
        equilibrium = rr["[Asp_c]"] * rr["[Glu]"] / (rr["[Glu_c]"] * rr["agc_Keq"])
        rr["[Asp]"] = equilibrium
        check("native_AGC_equilibrium", rr["J_export"], 1e-10, voltage=voltage, delta_pH=ph)
        rr["[Asp]"] = equilibrium * 2.
        positive = float(rr["J_export"])
        rr["[Asp]"] = equilibrium * .5
        negative = float(rr["J_export"])
        check("native_AGC_reversal", 0. if positive > 0 and negative < 0 else 1., 0.)
    for law, tr in itertools.product(("effective", "pingpong"), ("first_order", "bilateral")):
        p, receipt = matched(defaults(), law, tr)
        target = receipt["off_matching_target"]
        rr, _ = load_model(model_path(law, tr), p, initial={k: target[k] for k in ("Asp", "aKG", "NAA")}, slot="matched")
        check("native_off_flux_match", rr["J_AAT"] - target["J_AAT"], 1e-10, law=law, transport=tr)
        check("native_off_export_match", rr["J_export"] - target["J_AAT"], 1e-10, law=law, transport=tr)
    result = {"passed": all(r["passed"] for r in records), "checks": len(records),
        "failed": [r for r in records if not r["passed"]], "records": records, "versions": versions(),
        "production_rate_source": "Native Antimony reaction and assignment expressions only",
        "independent_math_check": "Linear stationary enzyme-state system uses native microscopic edge constants. It is a verification calculation and is not a production biological RHS.",
        "source_hashes": {str(p.relative_to(EXECUTION)): sha256(p.read_bytes()) for p in
                          [ORIGINAL] + sorted((EXECUTION / "models/kinetics").glob("*.ant"))}}
    write_json(args.out / "qualification.json", result)
    print(json.dumps({k: result[k] for k in ("passed", "checks", "failed")}))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
