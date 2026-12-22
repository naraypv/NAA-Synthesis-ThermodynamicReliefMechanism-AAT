# Author: Narayanan Puthillathu
"""Scenario definitions only. All model mathematics lives in native Antimony."""
from __future__ import annotations

from pathlib import Path

MODEL_DIR = Path(__file__).resolve().parent / "models"
CANONICAL_SOURCE_SHA256 = "729e88e523d640fe6cab1476e97e72125a94576b57579eaa4f014774902082dd"
HISTORICAL_SPECIFICATION_SHA256 = "8591122ae8568cd6cdbbcb085fc92d96bfe80aa12a3698d98fb87003f8e0f8e0"

OAA_INITIAL = {"Asp": 0.05, "aKG": 0.05, "NAA": 0.01, "OAA": 0.00016}
COMPARTMENT_INITIAL = {"Asp": 0.05, "aKG": 0.05, "NAA": 0.01,
                       "Asp_c": 1.5, "aKG_c": 0.05, "NAA_c": 3.5}
OAA_FLOORS = {"Asp": 1e-6, "aKG": 1e-6, "NAA": 1e-6, "OAA": 1e-8}
COMPARTMENT_FLOORS = {name: 1e-6 for name in COMPARTMENT_INITIAL}

CARBON_OBSERVABLES = ["C_boundary_in", "C_boundary_out", "C_inventory_rate",
                      "C_ledger_residual", "C2_ASPNAT_gross", "C4_ASPNAT_gross",
                      "aKG_to_OAA_return"]
OAA_COMMON_OBSERVABLES = ["B_Asp", "B_aKG", "B_NAA", "B_OAA",
                          "d_Asp", "d_aKG", "d_NAA", "d_OAA", "Q_over_Keq",
                          "C4_Asp_export", "C4_NAA_export", "OAA_replenishment_net"]
FINITE_OAA_OBSERVABLES = OAA_COMMON_OBSERVABLES + CARBON_OBSERVABLES + [
    "J_AAT_off_ref", "OAA_off_ref", "phi_MDH", "phi_MDH_ref", "J_CS_ref",
    "OAA_demand_ref", "V_MDH", "J_supply_ref", "OAA_MDH_equilibrium",
    "NADplus", "NADH"]
HISTORICAL_OAA_OBSERVABLES = OAA_COMMON_OBSERVABLES + CARBON_OBSERVABLES + [
    "OAA_MDH_equilibrium_historical"]
COMPARTMENT_OBSERVABLES = [
    "B_Asp", "B_aKG", "B_NAA", "B_Asp_c", "B_aKG_c", "B_NAA_c",
    "B_Asp_total", "B_aKG_total", "B_NAA_total",
    "d_Asp", "d_aKG", "d_NAA", "d_Asp_c", "d_aKG_c", "d_NAA_c",
    "Q_over_Keq", "Q_c_over_Keq", "J_ASPNAT_total", "NAA_amount_total",
    "g_aKG", "Vr_GOT1"] + CARBON_OBSERVABLES


def finite_oaa_designs(fresh_off_aat_flux: float):
    """Calibrate with a freshly qualified native reference flux, never an old result."""
    if not fresh_off_aat_flux > 0:
        raise ValueError("A positive, newly qualified canonical OFF flux is required")
    cases = []
    for cs in (0.0, 0.1, 1.0, 3.0):
        for share in (0.0, 0.25, 0.75, 1.0):
            ratios = (100.0,) if share == 0 else (100.0, 300.0, 1000.0)
            for ratio in ratios:
                for supply in (0.25, 0.5, 1.0, 2.0):
                    parameters = {"J_AAT_off_ref": fresh_off_aat_flux,
                                  "OAA_off_ref": 0.00016,
                                  "cs_multiplier": cs, "mdh_share": share,
                                  "NAD_ratio": ratio, "supply_multiplier": supply}
                    cases.append({
                        "id": f"finite_oaa_{len(cases):03d}", "kind": "finite_oaa",
                        "model": "finite_oaa_v1.ant", "parameters": parameters,
                        "branches": {"off": {**parameters, "Vmax_ASPNAT": 0.0},
                                     "on": {**parameters, "Vmax_ASPNAT": 29.0}},
                        "initial": dict(OAA_INITIAL), "floors": dict(OAA_FLOORS),
                        "observables": list(FINITE_OAA_OBSERVABLES),
                        "interpretation": "Finite-capacity structural supply scenario"})
    return cases


def compartment_designs():
    cases = []
    for volume_ratio in (1.0, 5.0, 10.0, 20.0):
        for coupling in (0.0, 0.1, 1.0, 4.0):
            for clearance in (0.0005, 0.005):
                parameters = {"mito": 1.0, "cyto": volume_ratio,
                              "Glu_c": 10.0, "OAA_c": 0.01,
                              "AcCoA_c": 0.014, "CoASH_c": 0.026,
                              "aKG_return_multiplier": coupling,
                              "k_NAA_c": clearance}
                cases.append({
                    "id": f"compartment_{len(cases):03d}", "kind": "conserved_compartments",
                    "model": "conserved_compartments_v1.ant", "parameters": parameters,
                    "branches": {
                        "off": {**parameters, "ASPNAT_m_enabled": 0.0, "ASPNAT_c_enabled": 0.0},
                        "matrix": {**parameters, "ASPNAT_m_enabled": 1.0, "ASPNAT_c_enabled": 0.0},
                        "external": {**parameters, "ASPNAT_m_enabled": 0.0, "ASPNAT_c_enabled": 1.0}},
                    "initial": dict(COMPARTMENT_INITIAL), "floors": dict(COMPARTMENT_FLOORS),
                    "observables": list(COMPARTMENT_OBSERVABLES),
                    "interpretation": "Conserved amount transfer with fixed total enzyme capacity"})
    return cases


def historical_reconstruction_designs():
    return [{
        "id": "historical_oaa_reconstruction", "kind": "historical_oaa_reconstruction",
        "model": "historical_oaa_reconstruction_v1.ant", "parameters": {},
        "branches": {"off": {"Vmax_ASPNAT": 0.0}, "on": {"Vmax_ASPNAT": 29.0}},
        "initial": dict(OAA_INITIAL), "floors": dict(OAA_FLOORS),
        "observables": list(HISTORICAL_OAA_OBSERVABLES),
        "interpretation": "New native reconstruction of the historical simplified OAA equations"}, {
        "id": "historical_compartments_reconstruction", "kind": "historical_compartments_reconstruction",
        "model": "historical_compartments_reconstruction_v1.ant",
        "parameters": {"mito": 1.0, "cyto": 1.0, "aKG_return_multiplier": 1.0, "k_NAA_c": 0.005},
        "branches": {
            "off": {"ASPNAT_m_enabled": 0.0, "ASPNAT_c_enabled": 0.0},
            "matrix": {"ASPNAT_m_enabled": 1.0, "ASPNAT_c_enabled": 0.0},
            "external": {"ASPNAT_m_enabled": 0.0, "ASPNAT_c_enabled": 1.0}},
        "initial": dict(COMPARTMENT_INITIAL), "floors": dict(COMPARTMENT_FLOORS),
        "observables": list(COMPARTMENT_OBSERVABLES),
        "interpretation": "New native reconstruction with historical matrix NAA boundary loss"}]


def all_designs(fresh_off_aat_flux: float):
    return (finite_oaa_designs(fresh_off_aat_flux) + compartment_designs()
            + historical_reconstruction_designs())
