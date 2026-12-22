# Author: Narayanan Puthillathu
"""Native model qualification. No Python biological rate laws or integration."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from runner import load_model, versions, write_json
from extensions.designs import MODEL_DIR, COMPARTMENT_INITIAL


def qualify_models():
    checks = []

    def record(name, passed, **values):
        checks.append({"check": name, "passed": bool(passed), **values})

    sources = {}
    for path in sorted(MODEL_DIR.glob("*.ant")):
        rr, meta = load_model(path, slot="extension_qualification")
        sources[path.name] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                              "compiled_sbml_sha256": meta["compiled_sbml_sha256"],
                              "species": meta["species_ids"],
                              "species_compartments": meta["species_compartments"]}
        rates = dict(zip(meta["species_ids"], rr.getRatesOfChange()))
        discrepancies = {sid: abs(float(rr["B_" + sid]) - float(value))
                         for sid, value in rates.items()}
        record(path.stem + "_native_amount_balances",
               max(discrepancies.values()) < 1e-9, differences=discrepancies)
        record(path.stem + "_carbon_identity", abs(float(rr["C_ledger_residual"])) < 1e-8,
               residual=float(rr["C_ledger_residual"]))

    # The value 1 is a synthetic input for algebraic qualification only.
    # Production calibration is obtained from a new accepted canonical OFF run.
    for redox in (100.0, 300.0, 1000.0):
        for cs in (0.0, 0.1, 1.0, 3.0):
            for share in (0.0, 0.25, 0.75, 1.0):
                parameters = {"J_AAT_off_ref": 1.0, "Vmax_ASPNAT": 0.0,
                              "cs_multiplier": cs, "mdh_share": share,
                              "NAD_ratio": redox, "supply_multiplier": 1.0}
                rr, _ = load_model(MODEL_DIR / "finite_oaa_v1.ant", parameters,
                                   slot="finite_algebra")
                net_supply = float(rr["J_supply"]) + float(rr["J_MDH"]) - float(rr["J_CS"])
                record("finite_supply_native_matching", abs(net_supply - 1.0) < 1e-11,
                       redox=redox, cs_multiplier=cs, mdh_share=share,
                       synthetic_reference_input=1.0, native_net_supply=net_supply)
                if share == 0:
                    record("zero_MDH_capacity", abs(float(rr["J_MDH"])) < 1e-14,
                           native_flux=float(rr["J_MDH"]))
                    continue
                equilibrium = float(rr["OAA_MDH_equilibrium"])
                rr["[OAA]"] = equilibrium
                at_equilibrium = float(rr["J_MDH"])
                rr["[OAA]"] = 0.5 * equilibrium
                below = float(rr["J_MDH"])
                rr["[OAA]"] = 2.0 * equilibrium
                above = float(rr["J_MDH"])
                record("native_MDH_equilibrium_and_reversal",
                       abs(at_equilibrium) < 1e-10 and below > 0 and above < 0,
                       redox=redox, cs_multiplier=cs, mdh_share=share,
                       equilibrium_OAA_mM=equilibrium, equilibrium_flux=at_equilibrium,
                       below_equilibrium_flux=below, above_equilibrium_flux=above)

    # Arbitrary nonsteady states deliberately differ between compartments.
    arbitrary = {"Asp": 0.073, "aKG": 0.041, "NAA": 0.19,
                 "Asp_c": 0.31, "aKG_c": 0.087, "NAA_c": 2.6}
    first_got1 = None
    for volume in (1.0, 5.0, 10.0, 20.0):
        for location, switches in {"off": (0.0, 0.0), "matrix": (1.0, 0.0),
                                   "external": (0.0, 1.0)}.items():
            rr, meta = load_model(MODEL_DIR / "conserved_compartments_v1.ant",
                {"cyto": volume, "ASPNAT_m_enabled": switches[0],
                 "ASPNAT_c_enabled": switches[1]}, initial=arbitrary, slot="volume_checks")
            ids = meta["species_ids"]
            amount_rates = dict(zip(ids, rr.getRatesOfChange()))
            amount_error = max(abs(float(rr["B_" + sid]) - float(amount_rates[sid])) for sid in ids)
            concentration_error = max(abs(float(rr["d_" + sid]) -
                float(amount_rates[sid]) / float(rr[meta["species_compartments"][sid]])) for sid in ids)
            carbon_native = float(rr["C_ledger_residual"])
            matrix = np.asarray(rr.getFullStoichiometryMatrix(), dtype=float)
            reaction_ids = list(rr.getReactionIds())
            transfer_column = matrix[:, reaction_ids.index("J_NAA_export")]
            naa_rows = [ids.index("NAA"), ids.index("NAA_c")]
            naa_transfer_sum = float(transfer_column[naa_rows].sum())
            native_got1 = float(rr["J_GOT1"])
            if first_got1 is None:
                first_got1 = native_got1
            record("compartment_arbitrary_state_amount_and_volume", amount_error < 1e-10 and
                   concentration_error < 1e-10 and abs(carbon_native) < 1e-8 and
                   naa_transfer_sum == 0 and abs(float(rr["[Glu_c]"]) - 10) < 1e-12,
                   volume_ratio=volume, location=location, maximum_amount_error=amount_error,
                   maximum_concentration_error=concentration_error,
                   native_carbon_residual=carbon_native, NAA_transfer_stoichiometry_sum=naa_transfer_sum,
                   fixed_boundary_Glu_c_mM=float(rr["[Glu_c]"]))
            record("GOT1_total_amount_capacity_fixed_across_volume",
                   abs(native_got1 - first_got1) < 1e-12,
                   volume_ratio=volume, native_GOT1_flux=native_got1)
        rr, _ = load_model(MODEL_DIR / "conserved_compartments_v1.ant",
            {"cyto": volume, "ASPNAT_m_enabled": 1, "ASPNAT_c_enabled": 1},
            initial={"Asp": 0.05, "Asp_c": 0.05, "NAA": 0.01, "NAA_c": 0.01},
            slot="equal_capacity")
        matrix_flux, external_flux = float(rr["J_ASPNAT"]), float(rr["J_ASPNAT_c"])
        record("ASPNAT_equal_total_amount_capacity_across_locations",
               abs(matrix_flux - external_flux) < 1e-12, volume_ratio=volume,
               matrix_amount_flux=matrix_flux, external_amount_flux=external_flux)

    rr, meta = load_model(MODEL_DIR / "historical_compartments_reconstruction_v1.ant",
                         initial=COMPARTMENT_INITIAL, slot="historical_loss")
    matrix = np.asarray(rr.getFullStoichiometryMatrix(), dtype=float)
    ids, reaction_ids = meta["species_ids"], list(rr.getReactionIds())
    column = matrix[:, reaction_ids.index("J_NAA_export")]
    historical_loss = float(column[[ids.index("NAA"), ids.index("NAA_c")]].sum())
    record("historical_matrix_NAA_removal_is_explicit_boundary_loss", historical_loss == -1,
           native_total_NAA_stoichiometry=historical_loss)

    return {"purpose": "Native equation and volume qualification before production",
            "versions": versions(), "models": sources, "checks": checks,
            "passed": all(c["passed"] for c in checks),
            "check_count": len(checks),
            "biological_rates_in_python": False,
            "old_numerical_outputs_used": False}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError("Qualification output already exists")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    result = qualify_models()
    write_json(args.output, result)
    print(json.dumps({"passed": result["passed"], "check_count": result["check_count"],
                      "failed": [c for c in result["checks"] if not c["passed"]]}))
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
