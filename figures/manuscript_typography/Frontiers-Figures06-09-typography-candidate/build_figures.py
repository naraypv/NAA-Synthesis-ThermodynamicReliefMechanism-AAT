# Author: Narayanan Puthillathu
"""Publication plots from immutable native Tellurium outputs. No simulation."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import numpy as np

RUN = OUT = METHODS = BUNDLE = None
BLUE, ORANGE, OLIVE, GRAY = "#1f5a85", "#b85f2f", "#627d38", "#737373"
LOCATION_COLORS = {"off": BLUE, "matrix": ORANGE, "external": OLIVE}
SHARE_COLORS = {0.0: GRAY, 0.25: BLUE, 0.75: ORANGE, 1.0: OLIVE}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12,
    "axes.labelsize": 12, "axes.titlesize": 12, "xtick.labelsize": 11,
    "ytick.labelsize": 11, "legend.fontsize": 9, "text.color": "black",
    "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
    "axes.edgecolor": "#333333", "figure.facecolor": "white",
    "axes.facecolor": "white", "savefig.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def save_table(name, rows):
    fields = []
    for r in rows:
        for k in r:
            if k not in fields:
                fields.append(k)
    with (OUT / (name + "_plotted.csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fields); w.writeheader(); w.writerows(rows)


def panels(title, subtitle="", *, top=.85):
    fig, axs = plt.subplots(2, 2, figsize=(8.3, 6.0))
    fig.subplots_adjust(left=.14, right=.98, bottom=.105, top=top,
                        hspace=.68, wspace=.45)
    fig.suptitle(title, y=.99, fontsize=14, fontweight="bold")
    if subtitle:
        fig.text(.5, .94, subtitle, ha="center", va="top", fontsize=10.3)
    for letter, ax in zip("ABCD", axs.flat):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#dddddd", lw=.6, zorder=0)
        ax.set_axisbelow(True)
        ax.text(-.18, 1.08, letter, transform=ax.transAxes,
                fontsize=13, fontweight="bold", va="bottom")
        ax.yaxis.set_major_locator(MaxNLocator(5))
    return fig, axs


def save(fig, name, rows):
    if name in {"R5_Finite_OAA", "R6_Compartment_Placement", "S8_Carbon_Bookkeeping"}:
        for axis in fig.axes:
            axis.xaxis.label.set_linespacing(1.55)
            axis.yaxis.label.set_linespacing(1.55)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT / (name + "." + ext), dpi=300)
    plt.close(fig)
    save_table(name, rows)


def record(rows, panel, case, series, x, y, field, **extra):
    rows.append({"panel": panel, "case_id": case, "series": series,
                 "x_display": float(x), "y_plotted": float(y),
                 "source_field_or_transform": field, **extra})


def pair_value(row, category, branch, symbol):
    return row[f"{category}_{branch}_{symbol}"]


def main():
    global RUN, OUT, METHODS, BUNDLE
    parser = argparse.ArgumentParser(description="Rebuild native extension figures from accepted saved data. No simulations are run.")
    parser.add_argument("--data-root", type=Path, required=True,
                        help="Extracted scientific-data root containing antimony_results/extensions_v2")
    parser.add_argument("--output", type=Path, required=True,
                        help="New output directory for figures, exact source tables and captions")
    parser.add_argument("--methods", type=Path, default=Path(__file__).with_name("extension_methods.md"),
                        help="Preserved extension methods text")
    parser.add_argument("--bundle", type=Path,
                        help="New output ZIP path; defaults beside the output directory")
    args = parser.parse_args()
    RUN = args.data_root / "antimony_results" / "extensions_v2"
    OUT = args.output
    METHODS = args.methods
    BUNDLE = args.bundle or OUT.parent / "NAA_Antimony_Extension_Figures.zip"
    if not METHODS.is_file():
        raise FileNotFoundError(METHODS)
    if BUNDLE.exists():
        raise FileExistsError("A new figure bundle path is required")
    if OUT.exists():
        raise FileExistsError("A new figure asset directory is required")
    OUT.mkdir(parents=True)
    summary, meta = load(RUN / "summary.json"), load(RUN / "metadata.json")
    assert summary["accepted_groups"] == summary["groups"] == 194
    assert summary["accepted_branches"] == 421 and summary["accepted_pairs"] == 227
    pairs = load(RUN / "all_pairs.json")
    assert all(r["accepted"] for r in pairs)
    finite = [r for r in pairs if r["kind"] == "finite_oaa"]
    compartment = [r for r in pairs if r["kind"] == "conserved_compartments"]
    assert len(finite) == 160 and len(compartment) == 64
    assert all(r["J_AAT_off"] > 0 and r["J_AAT_on"] > 0 for r in pairs)
    assert sum(r["delta_J_AAT"] > 1e-9 for r in finite) == 156
    assert sum(abs(r["delta_J_AAT"]) <= 1e-9 for r in finite) == 4
    assert sum(r["delta_J_AAT"] > 1e-9 for r in compartment) == 32
    assert sum(r["delta_J_AAT"] < -1e-9 for r in compartment) == 24
    assert sum(abs(r["delta_J_AAT"]) <= 1e-9 for r in compartment) == 8
    ref = load(RUN / "fresh_canonical_reference.json")
    assert ref["accepted"]
    off, on = ref["branches"]["off"], ref["branches"]["on"]
    fr = sorted([r for r in finite if r["scenario_cs_multiplier"] == 1 and
                 r["scenario_mdh_share"] == .25 and r["scenario_NAD_ratio"] == 300],
                key=lambda r: r["scenario_supply_multiplier"])
    supply = [.25, .5, 1., 2.]
    x = np.arange(4)

    # R5. All finite-supply pairs are visible in B. Other panels show one declared slice.
    rows = []
    fig, axs = panels("Finite OAA supply and AAT flux",
        "Panels A, C and D: CS multiplier 1; MDH share 0.25; NAD+/NADH 300")
    ax = axs[0, 0]
    for branch, color, style in [("off", BLUE, "--"), ("on", ORANGE, "-")]:
        values = [r["J_AAT_" + branch] for r in fr]
        ax.plot(x, values, color=color, ls=style, marker="o", ms=4.8,
                lw=2.5, label="ASPNAT " + branch.upper())
        for i, r in enumerate(fr):
            record(rows, "A", r["case_id"], branch, i, values[i], "J_AAT_" + branch,
                   supply_multiplier=supply[i], unit="nmol/min/mg")
    ax.set(title="Paired AAT flux", ylabel="AAT flux\n(nmol/min/mg)")
    ax.legend(frameon=False, loc="upper left", fontsize=10.3)

    ax = axs[0, 1]
    cs_pos = {0.: -.12, .1: -.04, 1.: .04, 3.: .12}
    redox_pos = {100.: -.018, 300.: 0., 1000.: .018}
    for r in finite:
        i = supply.index(r["scenario_supply_multiplier"])
        xp = i + cs_pos[r["scenario_cs_multiplier"]] + redox_pos[r["scenario_NAD_ratio"]]
        control = r["scenario_cs_multiplier"] == 0 and r["scenario_mdh_share"] == 0
        ax.scatter(xp, r["delta_J_AAT"], s=21 if control else 15,
            marker="D" if control else "o", color=SHARE_COLORS[r["scenario_mdh_share"]],
            edgecolors="black" if control else "none", linewidths=.5,
            alpha=1 if control else .78, zorder=3)
        record(rows, "B", r["case_id"], "MDH share " + str(r["scenario_mdh_share"]),
               xp, r["delta_J_AAT"], "J_AAT_on-J_AAT_off", supply_multiplier=supply[i],
               cs_multiplier=r["scenario_cs_multiplier"], redox_ratio=r["scenario_NAD_ratio"],
               mdh_share=r["scenario_mdh_share"], unit="nmol/min/mg", fixed_input_control=control)
    ax.axhline(0, color="black", lw=.8)
    ax.set(title="All 160 supply comparisons", ylabel="Change in AAT flux\n(nmol/min/mg)", ylim=(-.002, .065))
    handles = [Line2D([], [], color=c, marker="o", ls="", ms=4, label=str(s))
               for s, c in SHARE_COLORS.items()]
    ax.legend(handles=handles, title="MDH share", title_fontsize=10.3,
              ncol=2, frameon=False, loc="upper left", fontsize=10.3,
              handletextpad=.4, columnspacing=.8)

    ax = axs[1, 0]
    for branch, color, style in [("off", BLUE, "--"), ("on", ORANGE, "-")]:
        vals = [1e6 * pair_value(r, "concentration_mM", branch, "OAA") for r in fr]
        ax.plot(x, vals, color=color, ls=style, marker="o", ms=4.8, lw=2.5)
        for i, r in enumerate(fr):
            record(rows, "C", r["case_id"], branch, i, vals[i],
                   "1e6*concentration_mM_" + branch + "_OAA", supply_multiplier=supply[i], unit="nM")
    ax.axhline(160, color=GRAY, lw=.7, ls=":")
    ax.set(title="Paired OAA concentration", ylabel="OAA (nM)")

    ax = axs[1, 1]
    mdh = np.array([pair_value(r, "flux_nmol_min_mg", "delta", "J_MDH") for r in fr])
    diverted = -np.array([pair_value(r, "flux_nmol_min_mg", "delta", "J_CS") for r in fr])
    ax.bar(x, mdh, width=.55, color=BLUE, label="More MDH supply", zorder=3)
    ax.bar(x, diverted, width=.55, bottom=mdh, color=OLIVE, label="Less CS use", zorder=3)
    ax.plot(x, [r["delta_J_AAT"] for r in fr], ls="", marker="D", color=ORANGE,
            ms=5, label="AAT increase", zorder=4)
    for i, r in enumerate(fr):
        record(rows, "D", r["case_id"], "more_MDH", i, mdh[i], "delta_J_MDH", unit="nmol/min/mg")
        record(rows, "D", r["case_id"], "less_CS", i, diverted[i], "minus_delta_J_CS",
               bottom=mdh[i], unit="nmol/min/mg")
        record(rows, "D", r["case_id"], "AAT_increase", i, r["delta_J_AAT"], "delta_J_AAT", unit="nmol/min/mg")
    ax.set(title="Supply and CS redistribution", ylabel="Change in amount flux\n(nmol/min/mg)")
    ax.legend(frameon=False, fontsize=10.3, loc="upper left", handlelength=1.3)
    ax.set_ylim(0, max(mdh + diverted) * 1.6)
    for ax in axs.flat:
        ax.set_xticks(x, ["0.25", "0.5", "1", "2"])
        ax.set_xlabel("Supply multiplier")
        ax.set_xlim(-.4, 3.4)
    save(fig, "R5_Finite_OAA", rows)

    # R6. Reference slice uses the same native OFF for both placements.
    c_ref = sorted([r for r in compartment if r["comparison"] == "matrix" and
                    r["scenario_cyto"] == 5 and r["scenario_k_NAA_c"] == .005],
                   key=lambda r: r["scenario_aKG_return_multiplier"])
    return_values = [0., .1, 1., 4.]
    lookup = {(r["case_id"], r["comparison"]): r for r in compartment}
    rows = []
    fig, axs = panels("ASPNAT placement, compartment volume and alpha-KG return",
        "Panels A and D: external/matrix volume = 5; external NAA clearance = 0.005/min")
    ax = axs[0, 0]
    for name, label, marker in [("off", "ASPNAT OFF", "o"), ("matrix", "Matrix ASPNAT", "s"),
                                ("external", "External ASPNAT", "^")]:
        vals = []
        for i, r in enumerate(c_ref):
            value = r["J_AAT_off"] if name == "off" else lookup[(r["case_id"], name)]["J_AAT_on"]
            vals.append(value)
            record(rows, "A", r["case_id"], name, i, value,
                   "J_AAT_off" if name == "off" else name + ":J_AAT_on",
                   return_multiplier=return_values[i], unit="nmol/min/mg")
        ax.plot(x, vals, color=LOCATION_COLORS[name], marker=marker,
                ls="--" if name == "off" else "-", lw=2.5, ms=4.8, label=label)
    ax.set(title="Paired matrix AAT flux", ylabel="AAT flux\n(nmol/min/mg)")
    ax.legend(frameon=False, fontsize=10.3, loc="upper right")
    ax.set_ylim(0, max(r["J_AAT_on"] for r in c_ref) * 1.65)

    ax = axs[0, 1]
    volumes = [1., 5., 10., 20.]
    for r in compartment:
        i = return_values.index(r["scenario_aKG_return_multiplier"])
        xp = i + (volumes.index(r["scenario_cyto"]) - 1.5) * .045
        xp += -.10 if r["comparison"] == "matrix" else .10
        xp += -.012 if r["scenario_k_NAA_c"] == .0005 else .012
        color = LOCATION_COLORS[r["comparison"]]
        ax.scatter(xp, r["delta_J_AAT"], color=color, marker="s" if r["comparison"] == "matrix" else "^",
                   s=21, edgecolors="white", linewidths=.35, alpha=.85, zorder=3)
        record(rows, "B", r["case_id"], r["comparison"], xp, r["delta_J_AAT"],
               "J_AAT_on-J_AAT_off", return_multiplier=return_values[i],
               volume_ratio=r["scenario_cyto"], clearance_min_inv=r["scenario_k_NAA_c"], unit="nmol/min/mg")
    ax.axhline(0, color="black", lw=.9)
    ax.set(title="All 64 placement comparisons", ylabel="Change in AAT flux\n(nmol/min/mg)", ylim=(-.068, .065))
    ax.legend(handles=[Line2D([], [], color=ORANGE, marker="s", ls="", label="Matrix"),
                       Line2D([], [], color=OLIVE, marker="^", ls="", label="External")],
              frameon=False, loc="lower left", fontsize=10.3)

    ax = axs[1, 0]
    for clearance, color in [(.0005, BLUE), (.005, ORANGE)]:
        selected = sorted([r for r in compartment if r["comparison"] == "external" and
                           r["scenario_aKG_return_multiplier"] == 1 and
                           r["scenario_k_NAA_c"] == clearance], key=lambda r: r["scenario_cyto"])
        vals = [r["delta_J_AAT"] for r in selected]
        ax.plot(x, vals, color=color, marker="o", lw=2.5, ms=4.8, label=f"{clearance:g}/min")
        for i, r in enumerate(selected):
            record(rows, "C", r["case_id"], "external_clearance_" + str(clearance), i,
                   vals[i], "J_AAT_on-J_AAT_off", volume_ratio=volumes[i],
                   clearance_min_inv=clearance, unit="nmol/min/mg")
    ax.axhline(0, color="black", lw=.8)
    ax.set(title="Volume effect with return = 1", ylabel="External ASPNAT effect\n(nmol/min/mg)", ylim=(-.052, .040))
    ax.set_xticks(x, ["1", "5", "10", "20"])
    ax.set_xlabel("External/matrix volume ratio")
    ax.legend(frameon=False, loc="upper right", fontsize=10.3, title="External NAA clearance", title_fontsize=10.3)

    selected = next(r for r in c_ref if r["scenario_aKG_return_multiplier"] == 1)
    comp_case = selected["case_id"]
    ax = axs[1, 1]
    for j, name in enumerate(("off", "matrix", "external")):
        r = selected if name == "off" else lookup[(comp_case, name)]
        branch = "off" if name == "off" else "on"
        vals = [pair_value(r, "concentration_mM", branch, s) for s in ("Asp", "aKG")]
        positions = np.arange(2) + (j - 1) * .23
        ax.bar(positions, vals, width=.21, color=LOCATION_COLORS[name], zorder=3)
        for k, symbol in enumerate(("Asp", "aKG")):
            record(rows, "D", comp_case, name + "_" + symbol, positions[k], vals[k],
                   "concentration_mM_" + branch + "_" + symbol, unit="mM")
    ax.set(title="Matrix products, return = 1", ylabel="Concentration (mM)")
    ax.set_xticks([0, 1], ["Aspartate", "Alpha-KG"])
    for ax in axs[0, :]:
        ax.set_xticks(x, ["0", "0.1", "1", "4"])
        ax.set_xlabel("Alpha-KG return multiplier")
        ax.set_xlim(-.4, 3.4)
    save(fig, "R6_Compartment_Placement", rows)

    # S7. Genuine native trajectories with the final comparison horizon retained.
    finite_case = next(r["case_id"] for r in fr if r["scenario_supply_multiplier"] == 1)
    rows = []
    fig, axs = panels("Native trajectories at shared comparison horizons",
        "Finite OAA: CS 1, MDH share 0.25, redox 300, supply 1\nCompartment: volume 5, return 1, clearance 0.005/min", top=.81)
    specifications = [("A", axs[0, 0], finite_case, ("off", "on"), "J_AAT", "Finite OAA: AAT flux", "AAT flux\n(nmol/min/mg)"),
                      ("B", axs[0, 1], comp_case, ("off", "matrix", "external"), "J_AAT", "Compartment AAT flux", "AAT flux\n(nmol/min/mg)"),
                      ("C", axs[1, 0], finite_case, ("off", "on"), "[OAA]", "Finite OAA: substrate pool", "OAA (nM)"),
                      ("D", axs[1, 1], comp_case, ("off", "matrix", "external"), "NAA_amount_total", "Two-compartment NAA amount", "NAA amount\n(nmol/mg)")]
    for panel, ax, cid, branches_, symbol, title, ylabel in specifications:
        end = None
        for branch in branches_:
            tr = load(RUN / "trajectories" / f"{cid}_{branch}.json")
            idx = tr["selections"].index(symbol)
            times = np.array([v[0] for v in tr["rows"]])
            vals = np.array([v[idx] for v in tr["rows"]])
            if symbol == "[OAA]":
                vals *= 1e6
            color = ORANGE if branch == "on" else LOCATION_COLORS[branch]
            ax.plot(times, vals, color=color, lw=2.5, ls="--" if branch == "off" else "-",
                    label=branch.upper() if branch in ("off", "on") else branch.capitalize())
            ax.scatter(times[-1], vals[-1], color=color, s=13, zorder=4)
            for t, value in zip(times, vals):
                record(rows, panel, cid, branch, t, value,
                       "1e6*[OAA]" if symbol == "[OAA]" else symbol,
                       unit="nM" if symbol == "[OAA]" else "nmol/mg" if symbol == "NAA_amount_total" else "nmol/min/mg")
            if end is not None:
                assert end == times[-1]
            end = times[-1]
        ax.set_xscale("symlog", linthresh=.01, linscale=.6)
        ax.set_xlim(0, end * 3)
        ticks = [0, .01, 1, 100, end]
        ax.set_xticks(ticks, ["0", "0.01", "1", "100", f"{end:g}"])
        ax.set(title=title, xlabel="Time (min)", ylabel=ylabel)
        ax.axvline(end, color=GRAY, lw=.7, ls=":")
        if panel in ("A", "B"):
            ax.set_yscale("log")
            ax.set_ylim(.035 if panel == "B" else .10, 2.3)
            ax.set_yticks([.05, .1, .2, .5, 1, 2] if panel == "B" else [.1, .2, .5, 1, 2])
            ax.yaxis.set_major_formatter(ScalarFormatter())
            ax.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=1,
                      loc="upper right", fontsize=10.3)
    save(fig, "S7_Common_Horizon_Trajectories", rows)

    # S8. Carbon arithmetic uses native steady fluxes and stated zero-return topology.
    rows = []
    fig, axs = panels("Carbon moieties and incremental replacement",
        "Fresh canonical reference and 160 finite-OAA pairs; no modeled alpha-KG-to-OAA return")
    ax = axs[0, 0]
    asp_c4 = [4 * b["fluxes"]["J_export"] for b in (off, on)]
    naa_c4 = [4 * b["fluxes"]["J_NAA_export"] for b in (off, on)]
    ax.bar([0, 1], asp_c4, width=.55, color=BLUE, label="Asp C4", zorder=3)
    ax.bar([0, 1], naa_c4, width=.55, bottom=asp_c4, color=ORANGE, label="NAA C4", zorder=3)
    for i, branch in enumerate(("off", "on")):
        record(rows, "A", "fresh_canonical_reference", branch + "_Asp_C4", i, asp_c4[i], "4*J_export", unit="nmol C/min/mg")
        record(rows, "A", "fresh_canonical_reference", branch + "_NAA_C4", i, naa_c4[i], "4*J_NAA_export", bottom=asp_c4[i], unit="nmol C/min/mg")
    ax.set(title="Core C4 carbon output", ylabel="C4 carbon output\n(nmol C/min/mg)")
    ax.set_xticks([0, 1], ["ASPNAT OFF", "ASPNAT ON"])
    ax.set_ylim(0, max(np.array(asp_c4) + naa_c4) * 1.35)
    ax.legend(frameon=False, loc="upper left", fontsize=10.3)

    ax = axs[0, 1]
    nat = on["fluxes"]["J_ASPNAT"]
    moieties = [2 * nat, 4 * nat]
    ax.bar([0, 1], moieties, width=.55, color=[OLIVE, ORANGE], zorder=3)
    for i, label in enumerate(("C2 acetyl", "C4 aspartyl")):
        record(rows, "B", "fresh_canonical_reference", label, i, moieties[i],
               f"{2 if i == 0 else 4}*J_ASPNAT_on", unit="nmol C/min/mg")
        ax.text(i, moieties[i] * 1.03, f"{moieties[i]:.3f}", ha="center", va="bottom", fontsize=10.3)
    ax.set_xticks([0, 1], ["C2 acetyl", "C4 aspartyl"])
    ax.set(title="NAA carbon moieties", ylabel="NAA carbon flow\n(nmol C/min/mg)", ylim=(0, max(moieties) * 1.22))

    ax = axs[1, 0]
    gross = 4 * nat
    less_asp = 4 * (off["fluxes"]["J_export"] - on["fluxes"]["J_export"])
    increment = 4 * (on["fluxes"]["J_AAT"] - off["fluxes"]["J_AAT"])
    assert abs(gross - less_asp - increment) < 1e-10
    ax.bar(0, gross, width=.6, color=ORANGE, zorder=3)
    ax.bar(1, -less_asp, bottom=gross, width=.6, color=BLUE, zorder=3)
    ax.bar(2, increment, width=.6, color=OLIVE, zorder=3)
    ax.plot([.3, .7], [gross, gross], color=GRAY, lw=.8, ls=":")
    ax.plot([1.3, 1.7], [increment, increment], color=GRAY, lw=.8, ls=":")
    for i, label, value, bottom, transform in [(0, "NAA_C4", gross, 0., "4*J_ASPNAT_on"),
        (1, "reduced_Asp_C4", -less_asp, gross, "4*(J_export_on-J_export_off)"),
        (2, "incremental_OAA_C4_demand", increment, 0., "4*(J_AAT_on-J_AAT_off)")]:
        record(rows, "C", "fresh_canonical_reference", label, i, value, transform,
               bottom=bottom, unit="nmol C/min/mg")
    ax.set_xticks([0, 1, 2], ["NAA C4", "Less Asp C4", "Net increment"])
    ax.tick_params(axis="x", labelsize=10.3)
    ax.set(title="Gross and incremental C4 demand", ylabel="C4 accounting\n(nmol C/min/mg)", ylim=(0, gross * 1.22))

    ax = axs[1, 1]
    max_x, max_y = 0., 0.
    for r in finite:
        xv = 4 * pair_value(r, "flux_nmol_min_mg", "on", "J_ASPNAT")
        yv = 4 * pair_value(r, "native", "delta", "OAA_replenishment_net")
        control = r["scenario_cs_multiplier"] == 0 and r["scenario_mdh_share"] == 0
        ax.scatter(xv, yv, color=SHARE_COLORS[r["scenario_mdh_share"]], s=22 if control else 16,
            marker="D" if control else "o", edgecolors="black" if control else "none",
            linewidths=.5, alpha=1 if control else .78, zorder=3)
        record(rows, "D", r["case_id"], "MDH_share_" + str(r["scenario_mdh_share"]), xv, yv,
               "x=4*J_ASPNAT_on; y=4*delta_(J_supply+J_MDH)",
               mdh_share=r["scenario_mdh_share"], unit="nmol C/min/mg", fixed_input_control=control)
        max_x, max_y = max(max_x, xv), max(max_y, yv)
    ax.plot([0, max_x * 1.1], [0, max_x * 1.1], color=GRAY, lw=.8, ls="--", zorder=1)
    ax.axhline(0, color="black", lw=.8)
    ax.set(title="Explicit added OAA replenishment", xlabel="Gross NAA C4 (nmol C/min/mg)",
           ylabel="Added OAA C4\n(nmol C/min/mg)", xlim=(0, max_x * 1.08), ylim=(-.004, max_y * 1.13))
    ax.tick_params(axis="x", labelsize=10.3)
    ax.legend(handles=[Line2D([], [], color=c, marker="o", ls="", ms=4, label=str(s))
                       for s, c in SHARE_COLORS.items()], title="MDH share", title_fontsize=10.3,
              ncol=1, frameon=True, facecolor="white", edgecolor="none", framealpha=1, loc="upper left", fontsize=10.3,
              handletextpad=.4, columnspacing=.8)
    save(fig, "S8_Carbon_Bookkeeping", rows)

    # Captions and result paragraph are generated from the accepted native data.
    selected_finite = next(r for r in fr if r["scenario_supply_multiplier"] == 1)
    selected_external = lookup[(comp_case, "external")]
    model_hashes = {Path(p).name: h for p, h in meta["code_hashes"].items() if p.endswith(".ant")}
    captions = f'''# Native extension figure captions

## Figure R5. Finite OAA supply changes the conditional AAT response

(A) Paired AAT amount fluxes and (C) OAA concentrations for CS multiplier 1, calibrated MDH demand share 0.25 and NAD+/NADH 300. Each supply multiplier has its own OFF state. Calibration at supply multiplier 1 uses a newly executed canonical OFF state. Supply parameters are frozen between OFF and ON. (B) All 160 finite-OAA comparisons. Colors identify MDH share. Small horizontal offsets separate scenarios and have no quantitative meaning. Black-edged diamonds mark the four zero-MDH, zero-CS fixed-input controls. (D) The selected slice partitions the AAT increment into additional MDH supply and reduced CS consumption. The constant OAA input is unchanged within every pair. All 320 branches passed the native residual, volume-aware amount balance and continuation criteria. There are 156 positive increments and four numerical zeros under a declared 1e-9 nmol/min/mg zero band. The finite supply design does not establish a physiological redox state or a neuronal flux magnitude. Amount flux units use mg of the common reference protein.

Run `extensions_v2`. Native model `finite_oaa_v1.ant`. SHA256 `{model_hashes['finite_oaa_v1.ant']}`. Exact plotted values are in `R5_Finite_OAA_plotted.csv`.

## Figure R6. The placement effect depends on the modeled alpha-KG return

(A) Absolute matrix AAT fluxes for OFF, matrix ASPNAT and external ASPNAT at external/matrix volume ratio 5 and external NAA clearance 0.005/min. Each return setting has its own common OFF state. (B) All 64 matched comparisons from 32 configurations. Matrix placement increases AAT flux in all 32 tested configurations. External placement gives eight numerical zeros when alpha-KG return is removed and 24 negative responses at tested return multipliers 0.1, 1 and 4. A negative response denotes lower forward AAT flux, not reversal of the AAT reaction. (C) External-placement effects across volume ratios at return multiplier 1, with two specified clearance coefficients. Total enzyme amount capacities and amount conductances are fixed across volume changes. (D) Matrix Asp and alpha-KG at return multiplier 1 for the setting in panel A. Lower Asp alone does not determine the direction of the AAT response. All 96 branches passed the native acceptance and shared-horizon criteria. The external compartment is the specified cytoplasmic reaction model. It is not the tissue observation reservoir. Amount flux units use the common reference-protein denominator.

Run `extensions_v2`. Native model `conserved_compartments_v1.ant`. SHA256 `{model_hashes['conserved_compartments_v1.ant']}`. Exact plotted values are in `R6_Compartment_Placement_plotted.csv`.

## Figure S7. Native trajectories are compared at a common horizon within each configuration

The finite-OAA setting in panels A and C is CS multiplier 1, MDH share 0.25, NAD+/NADH 300 and supply multiplier 1. Both branches share a 4000-min final comparison time. The compartment setting in panels B and D is external/matrix volume ratio 5, alpha-KG return multiplier 1 and external NAA clearance 0.005/min. Its three placement branches share a 12500-min comparison time. All curves start from the prescribed original initial concentrations. AAT flux axes are logarithmic and all plotted AAT fluxes are positive. Time uses a symmetric-log display with a linear region up to 0.01 min, preserving the initial zero-time sample. Panel D is the total amount of NAA in the two modeled reaction compartments. The plotted trajectories were independently regenerated through the native models and checked against the qualified production endpoints. Tissue observation and labeling models are separate analyses.

Run `extensions_v2`. Native model hashes are `{model_hashes['finite_oaa_v1.ant']}` and `{model_hashes['conserved_compartments_v1.ant']}`. Exact plotted values are in `S7_Common_Horizon_Trajectories_plotted.csv`.

## Figure S8. NAA carbon withdrawal and incremental replacement are distinct quantities

(A) The fresh canonical OFF and ON reference states partition gross C4 output between competing Asp loss and the C4 moiety of NAA loss. (B) ON-state ASPNAT incorporates one C2 acetyl moiety and one C4 aspartyl moiety per NAA. Values are carbon-atom rates, not NAA molecule rates. (C) Gross NAA C4 flow is {gross:.6f} nmol C/min/mg. Reduced competing Asp C4 output offsets {less_asp:.6f}, leaving {increment:.6f} nmol C/min/mg of incremental OAA-derived C4 demand in this reference closure. No alpha-KG-to-OAA return reaction is represented, so no recycling credit is assigned. This explicit zero-return assumption is required when interpreting the increment as a replacement requirement. (D) All 160 finite-OAA pairs compare gross NAA C4 incorporation with the signed change in explicit OAA replenishment, four times the change in finite OAA input plus MDH flux. The dashed line marks equality of these two quantities. Reduced CS use and displaced Asp loss can offset gross NAA withdrawal. Colors identify MDH share. Black-edged diamonds are the fixed-input controls. Full native carbon ledgers retain signed reversible fluxes and include acetate-derived carbon in citrate formation. These balances do not assign ATP yield to unresolved alpha-KG removal.

Run `extensions_v2` and its separately saved fresh canonical reference. Canonical runnable model SHA256 `{meta['canonical_runnable_sha256']}`. Finite-OAA model SHA256 `{model_hashes['finite_oaa_v1.ant']}`. Exact plotted values are in `S8_Carbon_Bookkeeping_plotted.csv`.
'''
    (OUT / "captions.md").write_text(captions)
    f = selected_finite; e = selected_external
    paragraph = f'''# Main result paragraph from the native extensions

Finite OAA supply preserved a conditional increase in AAT throughput while exposing the supply constraint. At CS multiplier 1, MDH demand share 0.25, NAD+/NADH 300 and supply multiplier 1, ASPNAT increased AAT flux from {f['J_AAT_off']:.6f} to {f['J_AAT_on']:.6f} nmol/min/mg ({f['raw_relief_percent']:.2f}%). OAA fell from {1e6*f['concentration_mM_off_OAA']:.2f} to {1e6*f['concentration_mM_on_OAA']:.2f} nM. The added AAT flux was supplied mainly by reduced CS consumption, with a smaller increase in MDH flux. Across the 160 finite-OAA comparisons, 156 increments were positive and the four zero-MDH, zero-CS fixed-input controls were numerically zero. The largest conditional increase was {summary['by_kind']['finite_oaa']['reportable_percent_range'][1]:.2f}%. These results do not establish a physiological operating point.

In the conserved compartment model, the sign of the placement response depended on the added alpha-KG return. At external/matrix volume ratio 5, return multiplier 1 and external NAA clearance 0.005/min, AAT flux was {selected['J_AAT_off']:.6f} nmol/min/mg with ASPNAT absent, {selected['J_AAT_on']:.6f} with matrix ASPNAT and {e['J_AAT_on']:.6f} with external ASPNAT. External placement lowered matrix Asp from {e['concentration_mM_off_Asp']:.6f} to {e['concentration_mM_on_Asp']:.6f} mM while raising matrix alpha-KG from {e['concentration_mM_off_aKG']:.6f} to {e['concentration_mM_on_aKG']:.6f} mM. Its native Q/Keq increased from {e['native_off_Q_over_Keq']:.6f} to {e['native_on_Q_over_Keq']:.6f}. External placement produced no AAT change in all eight comparisons with return removed. It reduced AAT flux in all 24 comparisons at the tested nonzero return multipliers 0.1, 1 and 4. This is the tested condition for reversal of the response sign between matrix and external placement. It is not reversal of the reaction itself. The effective law changes net reaction direction at Q/Keq = 1, and the reported steady AAT fluxes remain forward.

All 194 extension groups, 421 branches and 227 comparisons passed the declared native endpoint and continuation criteria. All 40 finite-OAA OFF-matching checks passed. The two historical reconstructions required one tighter retry each because their retained rate-evaluation safeguards produced trace negative concentrations beyond the initial numerical allowance. Corrected finite-OAA and conserved-compartment models required no retries. Historical results are identified separately and are not used in R5, R6 or S7.
'''
    (OUT / "main_result_paragraph.md").write_text(paragraph)
    shutil.copy2(METHODS, OUT / "extension_methods.md")
    provenance = {"source_run": "antimony_results/extensions_v2", "backend": meta["engine"],
        "accepted_groups": 194, "accepted_branches": 421, "accepted_comparisons": 227,
        "shared_runner_sha256": meta["shared_runner_sha256"], "native_model_sha256": model_hashes,
        "canonical_literal_sha256": meta["canonical_literal_sha256"],
        "canonical_runnable_sha256": meta["canonical_runnable_sha256"],
        "source_data_sha256": {n: sha(RUN / n) for n in ["all_pairs.json", "summary.json",
            "fresh_canonical_reference.json", "metadata.json", "representative_qualification.json"] +
            [f"trajectories/{finite_case}_{b}.json" for b in ("off", "on")] +
            [f"trajectories/{comp_case}_{b}.json" for b in ("off", "matrix", "external")]},
        "plotting_code_sha256": sha(Path(__file__)), "old_outputs_used": False,
        "plotting_code_in_supplementary_simulation_code": False,
        "physical_size_inches": [8.3, 6.0], "PNG_dpi": 300,
        "figures": ["R5_Finite_OAA", "R6_Compartment_Placement", "S7_Common_Horizon_Trajectories", "S8_Carbon_Bookkeeping"]}
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    manifest = [{"path": p.name, "size": p.stat().st_size, "sha256": sha(p)}
                for p in sorted(OUT.iterdir()) if p.is_file()]
    (OUT / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n")
    bundle = BUNDLE
    bundle.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(bundle, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for p in sorted(OUT.iterdir()):
            if p.is_file():
                z.write(p, p.name)
    with zipfile.ZipFile(bundle) as z:
        assert z.testzip() is None
        for entry in manifest:
            data = z.read(entry["path"])
            assert len(data) == entry["size"] and hashlib.sha256(data).hexdigest() == entry["sha256"]
    print(json.dumps({"bundle": str(bundle), "size": bundle.stat().st_size,
                      "sha256": sha(bundle), "figures": provenance["figures"], "manifest_entries": len(manifest)}))


if __name__ == "__main__":
    main()
