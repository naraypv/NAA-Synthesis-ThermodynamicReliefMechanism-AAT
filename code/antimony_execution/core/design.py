# Author: Narayanan Puthillathu
"""Primitive committed designs and native scalar conditioning.

Archived material is read only to recover frozen input parameter vectors.
No archived computed outcome or convergence result is imported.
All biological rate queries use the actual loaded Antimony model.
"""
from functools import lru_cache
import hashlib
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.stats import spearmanr

EXECUTION = Path(__file__).resolve().parents[1]
ROOT = EXECUTION.parent
sys.path.insert(0, str(EXECUTION))
from runner import load_model, run_pair, RunConfig, write_json, sha256

ORIGINAL = EXECUTION / "models/original/NAA_ReliefValve_runnable.ant"
NAME_MAP = {"Vmax_AAT_f": "Vf_AAT", "Km_AAT_Glu": "Km_Glu", "Km_AAT_OAA": "Km_OAA",
    "Km_AAT_Asp": "Km_Asp_AAT", "Km_AAT_aKG": "Km_aKG", "Keq_AAT": "Keq_AAT",
    "Vmax_NAT8L": "Vmax_ASPNAT", "Km_NAT8L_Asp": "Km_Asp_ASPNAT", "Km_NAT8L_AcCoA": "Km_AcCoA",
    "IC50_NAA": "IC50_NAA", "IC50_CoA": "IC50_CoA", "Glu": "Glu", "OAA": "OAA",
    "AcCoA": "AcCoA", "CoA": "CoASH", "k_Asp_export": "k_export", "k_aKG_removal": "k_aKG",
    "k_NAA_export": "k_NAA"}
RANGES = [("OAA", 5e-5, 5e-4, "log"), ("AcCoA", .005, .05, "log"),
    ("k_export", .3, 3., "lin"), ("k_aKG", 1., 4., "lin"), ("Vmax_ASPNAT", 5., 100., "log"),
    ("IC50_NAA", .5, 1.5, "lin"), ("IC50_CoA", .2, .8, "lin"), ("Keq_AAT", 5., 8., "lin"),
    ("Km_OAA", .03, .1, "lin"), ("k_NAA", .005, .02, "log")]
AFFINITY_BOUNDS = {"agc_Km_Asp_m": (1.9, 2.9), "agc_Km_Asp_c": (.193, .239),
                   "agc_Km_Glu_m": (1.5, 6.), "agc_Km_Glu_c": (.1, .4)}


class DesignInfeasible(ValueError):
    pass


def model_path(law="effective", transport="first_order", literal=False):
    return ORIGINAL if literal else EXECUTION / "models/kinetics" / f"NAA_{law}_{transport}.ant"


@lru_cache(maxsize=1)
def original_parameters():
    rr, meta = load_model(ORIGINAL, slot="default_parameter_query")
    species = set(meta["species_compartments"])
    return {key: float(rr[f"[{key}]" if key in species else key]) for key in NAME_MAP.values()}


def defaults(overrides=None, **kw):
    return {**original_parameters(), **(overrides or {}), **kw}


def original_only(parameters):
    return {k: v for k, v in parameters.items() if k in NAME_MAP.values()}


def off_reference(parameters):
    """Solve the exact native OFF balance using a scalar algebraic relation."""
    p = original_only(parameters)
    p["Vmax_ASPNAT"] = 0.
    rr, _ = load_model(ORIGINAL, p, initial={"NAA": 0.}, slot="off_conditioning")
    upper = np.sqrt(p["Keq_AAT"] * p["Glu"] * p["OAA"] * p["k_aKG"] / p["k_export"])
    def gap(a):
        rr["[Asp]"] = a
        rr["[aKG]"] = p["k_export"] * a / p["k_aKG"]
        return float(rr["J_AAT"] - rr["J_export"])
    a = brentq(gap, 0., float(upper), xtol=1e-15, rtol=1e-14)
    gap(a)
    b = float(rr["[aKG]"])
    j = float(rr["J_AAT"])
    return {"Asp": a, "aKG": b, "NAA": 0., "J_AAT": j,
            "native_balance_error": gap(a), "source_sha256": sha256(ORIGINAL.read_bytes())}


def matched(parameters, law="effective", transport="first_order"):
    p = dict(parameters)
    target = off_reference(p)
    p["aat_scale"] = 1.
    if transport == "bilateral":
        p["agc_Vmax"] = 1.
    rr, _ = load_model(model_path(law, transport), p,
        initial={k: target[k] for k in ("Asp", "aKG", "NAA")}, slot=f"matching_{law}_{transport}")
    if law == "pingpong":
        base = float(rr["J_AAT"])
        if base == 0 or base * target["J_AAT"] <= 0:
            raise DesignInfeasible("No positive AAT scale matches the native original OFF flux")
        p["aat_scale"] = target["J_AAT"] / base
    if transport == "bilateral":
        base = float(rr["J_export"])
        if base == 0 or base * target["J_AAT"] <= 0:
            raise DesignInfeasible("No positive bilateral export capacity matches the native OFF direction")
        p["agc_Vmax"] = target["J_AAT"] / base
    return p, {"off_matching_target": target, "matching_uses_on_state": False}


@lru_cache(maxsize=1)
def native_reference():
    p = defaults()
    off = {**p, "Vmax_ASPNAT": 0.}
    result = run_pair(ORIGINAL, off, p, config=RunConfig(nleq2_check=True),
                      case_id="fresh_native_conditioning_reference")
    if not result["accepted"]:
        raise RuntimeError("New native original reference failed numerical acceptance")
    return result


def rate_conditioned(joff, rho, tissue_flux, knaa, law):
    p = defaults(aat_scale=1.)
    base = off_reference(defaults())
    if joff == "native_reference":
        joff = base["J_AAT"]
    a0, b0 = base["Asp"], base["aKG"]
    p.update(k_export=joff / a0, k_aKG=joff / b0, k_NAA=knaa)
    rr, _ = load_model(model_path(law), p, initial={"Asp": a0, "aKG": b0, "NAA": 0.},
                       slot=f"rate_conditioning_{law}")
    def off_gap(o):
        rr["[OAA]"] = o
        return float(rr["J_AAT"]) - joff
    if off_gap(1.) < 0:
        raise DesignInfeasible("Requested OFF throughput exceeds native kinetic capacity")
    p["OAA"] = brentq(off_gap, 1e-12, 1., xtol=1e-15, rtol=1e-14)
    rr["[OAA]"] = p["OAA"]
    target = tissue_flux / rho
    def on_gap(a):
        j = p["k_export"] * a + target
        rr["[Asp]"] = a
        rr["[aKG]"] = j / p["k_aKG"]
        return float(rr["J_AAT"]) - j
    if on_gap(0.) <= 0:
        raise DesignInfeasible("Requested NAA synthesis exceeds native production at nonnegative Asp")
    a = brentq(on_gap, 0., a0, xtol=1e-15, rtol=1e-14)
    on_gap(a)
    rr["[NAA]"] = target / knaa
    rr["Vmax_ASPNAT"] = 1.
    specific = float(rr["J_ASPNAT"])
    if specific <= 0:
        raise DesignInfeasible("Native ASPNAT substrate factor cannot sustain the target")
    p["Vmax_ASPNAT"] = target / specific
    flags = {"ASPNAT_capacity": 5 <= p["Vmax_ASPNAT"] <= 100,
             "aspartate_export": .3 <= p["k_export"] <= 3,
             "akg_removal": 1 <= p["k_aKG"] <= 4,
             "OAA": 1e-5 <= p["OAA"] <= .01}
    return p, {"off_target": joff, "naa_target": target, "rho_mg_reference_g": rho,
        "tissue_synthesis_nmol_min_g": tissue_flux, "mapping_status": "assumed_and_nonidentified",
        "prescribed_off_Asp_mM": a0, "prescribed_off_aKG_mM": b0,
        "range_flags": flags, "all_inherited_parameter_bands_satisfied": all(flags.values()),
        "range_flags_are_empirical_validation": False, "relief_is_calibration_target": False,
        "calibration": "Native OFF throughput and specified NAA synthesis only"}


def item(name, family, parameters=None, law="effective", transport="first_order", sink="aspnat", **meta):
    return {"id": name, "family": family, "parameter_overrides": parameters or {},
            "law": law, "transport": transport, "sink": sink, "meta": meta}


def deterministic_design():
    cases = [item("original_reference", "reference", literal=True, independent_check=True),
             item("pingpong_unmatched", "reference", law="pingpong", independent_check=True)]
    for law, tr in itertools.product(("effective", "pingpong"), ("first_order", "bilateral")):
        cases.append(item(f"matched_{law}_{tr}", "matched_reference", law=law, transport=tr,
                          matching="at_case", independent_check=True))
    for f, r, tr in itertools.product((.1, .5, .9), (.1, .5, .9), ("first_order", "bilateral")):
        cases.append(item(f"micro_{f}_{r}_{tr}", "microscopic_family", {"pp_forward_fraction": f,
            "pp_reverse_fraction": r}, "pingpong", tr, matching="at_case"))
    for km, glu, voltage, ph in itertools.product((1.9, 2.4, 2.9), (.1, .21, 1., 10.), (-.18, -.15, -.10), (0., .6)):
        cases.append(item(f"agc_{km}_{glu}_{voltage}_{ph}", "agc_boundaries",
            {"agc_Km_Asp_m": km, "Glu_c": glu, "agc_dpsi_V": voltage, "agc_pH_m": 7.2 + ph},
            "pingpong", "bilateral", matching="at_case"))
    keys = list(AFFINITY_BOUNDS)
    for i, values in enumerate(itertools.product(*(AFFINITY_BOUNDS[k] for k in keys))):
        cases.append(item(f"agc_affinity_corner_{i}", "agc_affinity_corners", dict(zip(keys, values)),
                          "pingpong", "bilateral", matching="at_case"))
    for law, tr in (("effective", "first_order"), ("pingpong", "first_order"), ("pingpong", "bilateral")):
        for i, o in enumerate(np.geomspace(1e-5, .01, 31)):
            for k, e in enumerate(np.geomspace(.05, 5., 31)):
                cases.append(item(f"oaa_export_{law}_{tr}_{i}_{k}", "oaa_export_grid",
                    {"OAA": float(o), "k_export": float(e)}, law, tr, matching="at_case", grid_i=i, grid_j=k))
    for i, o in enumerate(np.geomspace(1e-5, .01, 21)):
        for k, c in enumerate(np.geomspace(.001, .1, 21)):
            cases.append(item(f"oaa_accoa_{i}_{k}", "oaa_accoa_grid", {"OAA": float(o), "AcCoA": float(c)}, grid_i=i, grid_j=k))
    for sink in ("aspnat", "generic_linear", "generic_saturable"):
        for o, e in itertools.product((5e-5, .00016, .0005), (.3, 1., 3.)):
            cases.append(item(f"sink_{sink}_{o}_{e}", "sink_control", {"OAA": o, "k_export": e},
                              sink=sink, generic_matching="fresh_native_reference_on"))
    for multiplier in (.1, 1., 10., 100., 1000.):
        cases.append(item(f"aat_capacity_{multiplier}", "aat_capacity",
                          {"Vf_AAT": original_parameters()["Vf_AAT"] * multiplier}, multiplier=multiplier))
    for law in ("effective", "pingpong"):
        for k in np.geomspace(1e-5, .1, 17):
            cases.append(item(f"clearance_{law}_{k}", "clearance", {"k_NAA": float(k)}, law,
                              matching="at_reference"))
        for k in np.geomspace(1e-4, 5., 17):
            cases.append(item(f"agc_restriction_{law}_{k}", "agc_restriction", {"k_export": float(k)}, law,
                              matching="at_reference"))
        for v in np.linspace(0., 100., 21):
            cases.append(item(f"aspnat_capacity_{law}_{v}", "aspnat_capacity", {"Vmax_ASPNAT": float(v)}, law,
                              matching="at_reference"))
    for law, j, s, kn in itertools.product(("effective", "pingpong"), (51., 54., 57.), (8., 8.6, 9.2), (.01, .1, 1., 10.)):
        cases.append(item(f"isolated_efflux_{law}_{j}_{s}_{kn}", "isolated_efflux_scale", law=law,
            conditioning={"off_target": j, "rho": 1., "synthesis": s, "k_NAA": kn},
            benchmark="Patel_Clark_1979_isolated_rat_brain_mitochondrial_efflux"))
    for law, j, rho, ft, kn in itertools.product(("effective", "pingpong"), ("native_reference", 1., 5., 15., 30.),
                                               (3., 10., 30., 100.), (5.3, 9.2, 13.1), (.001, .01, .1)):
        cases.append(item(f"rate_{law}_{j}_{rho}_{ft}_{kn}", "rate_conditioned", law=law,
            conditioning={"off_target": j, "rho": rho, "synthesis": ft, "k_NAA": kn}))
    for law in ("effective", "pingpong"):
        for key, _, _, _ in RANGES:
            for step, sign in itertools.product((.01, .005), (-1, 1)):
                cases.append(item(f"local_{law}_{key}_{step}_{sign}", "local_sensitivity",
                    {key: original_parameters()[key] * (1 + sign * step)}, law, matching="at_reference",
                    parameter=key, step=step, sign=sign))
    assert len(cases) == 4090
    return cases


def frozen_inputs():
    destination = EXECUTION / "core/inputs/frozen_5000_parameters.json"
    provenance = destination.with_name("frozen_5000_provenance.json")
    if destination.exists():
        vectors = json.loads(destination.read_text())
        receipt = json.loads(provenance.read_text())
        if len(vectors) != 5000 or sha256(destination.read_bytes()) != receipt["output_sha256"]:
            raise ValueError("Frozen native input file does not match its recorded identity and count")
        inverse = {v: k for k, v in NAME_MAP.items()}
        restored = [{inverse[k]: v for k, v in p.items()} for p in vectors]
        original_digest = sha256(json.dumps(restored, sort_keys=True, separators=(",", ":")).encode())
        if original_digest != "90a33b95f98362531136857b7e710446b33d894d6787cde41a3184aaaf20ada6":
            raise ValueError("Frozen values or ordering differ from the original 5000 parameter vectors")
        return vectors
    source = ROOT / "reference/legacy_ensemble.json"
    original = json.loads(source.read_text())["data"]["parameter_sets"]
    if len(original) != 5000:
        raise ValueError("Exactly 5000 original frozen vectors are required")
    digest = sha256(json.dumps(original, sort_keys=True, separators=(",", ":")).encode())
    if digest != "90a33b95f98362531136857b7e710446b33d894d6787cde41a3184aaaf20ada6":
        raise ValueError("Frozen primitive input identity differs from recovered original vectors")
    mapped = [{NAME_MAP[k]: v for k, v in p.items()} for p in original]
    destination.parent.mkdir(parents=True, exist_ok=True)
    write_json(destination, mapped)
    write_json(provenance, {"source_file": "reference/legacy_ensemble.json", "source_sha256": sha256(source.read_bytes()),
        "source_parameter_vectors_canonical_sha256": digest, "output_sha256": sha256(destination.read_bytes()),
        "transformation": "Keep parameter_sets only. Rename source parameter identifiers through the explicit map. Preserve every numeric value and row order.",
        "parameter_name_map": NAME_MAP, "count": 5000, "calculated_results_reused": False})
    return mapped


def correlated_draws(n=1000):
    out = {}
    for scenario in ("independent", "A", "B", "A_marginals_preserved", "B_marginals_preserved"):
        rng = np.random.default_rng(123)
        u = np.zeros((n, len(RANGES)))
        for j in range(len(RANGES)):
            u[:, j] = (rng.permutation(n) + rng.uniform(size=n)) / n
        original = u.copy()
        if scenario != "independent":
            score = 1 - u[:, 0] + rng.normal(0, .08, size=n)
            if "marginals_preserved" in scenario:
                ranks = np.argsort(np.argsort(score, kind="stable"), kind="stable")
                u[:, 1] = np.sort(original[:, 1])[ranks]
            else:
                u[:, 1] = np.clip(score, .001, .999)
        if scenario.startswith("B"):
            score = .5 * u[:, 0] + .5 * rng.uniform(size=n)
            if "marginals_preserved" in scenario:
                ranks = np.argsort(np.argsort(score, kind="stable"), kind="stable")
                u[:, 2] = np.sort(original[:, 2])[ranks]
            else:
                u[:, 2] = np.clip(score, .001, .999)
        preserved = bool(np.array_equal(np.sort(u, axis=0), np.sort(original, axis=0)))
        if "marginals_preserved" in scenario:
            assert preserved
        vectors = []
        for row in u:
            vectors.append({k: float(lo * (hi / lo) ** x if kind == "log" else lo + (hi - lo) * x)
                            for x, (k, lo, hi, kind) in zip(row, RANGES)})
        out[scenario] = (vectors, {"rho_oaa_accoa": float(spearmanr(u[:, 0], u[:, 1]).statistic),
            "rho_oaa_export": float(spearmanr(u[:, 0], u[:, 2]).statistic), "marginals_preserved": preserved,
            "design": "rank_permutation" if "marginals_preserved" in scenario else "published_transformed_variates",
            "seed": 123, "variates_sha256": sha256(u.tobytes())})
    return out


def uncertainty_design():
    cases = []
    for law, tr in (("effective", "first_order"), ("pingpong", "first_order"), ("pingpong", "bilateral")):
        for i, p in enumerate(frozen_inputs()):
            cases.append(item(f"lhs_{law}_{tr}_{i}", "independent_5000", p, law, tr,
                matching="at_case", sample=i, design="frozen_original_LHS_seed42"))
    for scenario, (vectors, correlations) in correlated_draws().items():
        for law, tr in (("effective", "first_order"), ("pingpong", "bilateral")):
            for i, p in enumerate(vectors):
                cases.append(item(f"correlated_{scenario}_{law}_{tr}_{i}", "correlated_1000", p, law, tr,
                    matching="at_case", sample=i, scenario=scenario, **correlations))
    assert len(cases) == 25000
    return cases


def assay_design():
    cases = []
    for capacity, law, tr in itertools.product((23., 27.), ("effective", "pingpong"), ("first_order", "bilateral")):
        cases.append(item(f"assay_{int(capacity)}h_{law}_{tr}", "assay_capacity_transfer_sensitivity",
            {"Vmax_ASPNAT": capacity / 60.}, law, tr, matching="at_case", independent_check=True,
            assay_capacity_nmol_h_mg_assay_protein=capacity,
            source="Madhavarao et al. 2003. Figure7 and Table1. Page831. DOI10.1046/j.1471-4159.2003.01905.x",
            source_preparation="Partially purified rat-brain assay protein. Separate substrate-saturation experiments.",
            denominator_transfer_assumption="Numerical assay-protein capacity is transferred to the reference-protein denominator only as an explicit sensitivity assumption.",
            biological_validation=False))
    return cases


def prepare_case(case):
    meta = dict(case["meta"])
    law, tr = case["law"], case["transport"]
    overrides = case["parameter_overrides"]
    if "conditioning" in meta:
        c = meta["conditioning"]
        p, added = rate_conditioned(c["off_target"], c["rho"], c["synthesis"], c["k_NAA"], law)
        if case["family"] == "isolated_efflux_scale":
            added.update(rho_mg_reference_g=None, tissue_synthesis_nmol_min_g=None,
                mapping_status="mitochondrial_protein_efflux_scale",
                interpretation="Assay-scale counterfactual. Measured efflux is not a direct net GOT2 measurement. Experimental pyruvate boundaries are not reconstructed.")
        meta.update(added)
    elif meta.get("matching") == "at_reference":
        p, added = matched(defaults(), law, tr)
        p.update(overrides)
        meta.update(added)
    elif meta.get("matching") == "at_case":
        p, added = matched(defaults(overrides), law, tr)
        meta.update(added)
    else:
        p = defaults(overrides)
    if meta.get("generic_matching"):
        reference = native_reference()["branches"]["on"]
        a = reference["concentrations"]["Asp"]
        s = reference["fluxes"]["J_ASPNAT"]
        p.update(generic_sink_k=s / a, generic_sink_km=.58, generic_sink_vmax=s * (.58 + a) / a)
        meta["generic_native_matching_reference"] = {"Asp": a, "J_ASPNAT": s,
            "source_sha256": native_reference()["metadata"]["source_sha256"]}
    return {**case, "parameters": p, "meta": meta,
            "model_path": str(model_path(law, tr, meta.get("literal", False)))}
