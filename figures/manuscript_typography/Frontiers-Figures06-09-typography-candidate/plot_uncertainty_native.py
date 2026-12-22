# Author: Narayanan Puthillathu
"""Publication figures R4, S5 and S6 from accepted native results only."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import zipfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable


COLORS = ["#1f5a85", "#b85f2f", "#627d38"]
MODEL_KEYS = [("effective", "first_order"), ("pingpong", "first_order"), ("pingpong", "bilateral")]
MODEL_LABELS = ["Effective AAT / first-order export", "Ping-pong AAT / first-order export", "Ping-pong AAT / bilateral exchange"]
UNIT = r"nmol min$^{-1}$ mg$^{-1}$ reference protein"
SHORT_UNIT = r"nmol min$^{-1}$ mg$^{-1}$"
SCENARIOS = ["independent", "A", "A_marginals_preserved", "B", "B_marginals_preserved"]
SCENARIO_LABELS = ["Independent", "A, transformed", "A, ranks preserved", "B, transformed", "B, ranks preserved"]
SCENARIO_COLORS = [COLORS[2], COLORS[0], COLORS[0], COLORS[1], COLORS[1]]
SCENARIO_STYLES = ["-", "--", "-", "--", "-"]
SCENARIO_MARKERS = [".", "x", "o", "+", "^"]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def read_csv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def values(rows, key):
    return np.asarray([float(r[key]) for r in rows], dtype=float)


def ecdf(ax, data, **kw):
    x = np.sort(np.asarray(data))
    ax.step(x, np.arange(1, len(x) + 1) / len(x), where="post", **kw)


def axis(ax, title):
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#dddddd", linewidth=.55)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=10.5, colors="black")


def save(fig, out, stem):
    for extension in ("png", "pdf", "svg"):
        fig.savefig(out / f"{stem}.{extension}", dpi=300, facecolor="white", bbox_inches=None)
    plt.close(fig)


def native_rows(rows):
    accepted = [r for r in rows if r["accepted"] == "True" and r["eligibility"] == "numerically_accepted"]
    return accepted


def compact_vector(row):
    key = (row["law"], row["transport"])
    return {"formulation": MODEL_LABELS[MODEL_KEYS.index(key)], "sample": int(float(row["meta_sample"])),
        "dependency_scenario": row.get("meta_scenario", "") or "original independent design",
        "AAT_OFF_nmol_min_mg_reference": float(row["aat_off"]),
        "AAT_ON_nmol_min_mg_reference": float(row["aat_on"]),
        "AAT_difference_nmol_min_mg_reference": float(row["aat_difference"]),
        "NAA_synthesis_nmol_min_mg_reference": float(row["aspnat_on"]),
        "relative_change_percent": float(row["relief_pct"]),
        "OAA_mM": float(row["parameter_OAA"]), "acetyl_CoA_mM": float(row["parameter_AcCoA"]),
        "aspartate_export_coefficient_per_min": float(row["parameter_k_export"]),
        "ASPNAT_effective_capacity": float(row["parameter_Vmax_ASPNAT"])}


def figure_r4(rows, out):
    data = [r for r in rows if r["family"] == "independent_5000"]
    groups = [[r for r in data if (r["law"], r["transport"]) == key] for key in MODEL_KEYS]
    assert [len(g) for g in groups] == [5000, 5000, 5000]
    assert all(r["relative_comparison_reportable"] == "True" for r in data)
    fig, axes = plt.subplots(2, 2, figsize=(8.3, 8.0))
    fig.subplots_adjust(left=.10, right=.98, bottom=.16, top=.84, wspace=.34, hspace=.48)
    a, b, c, d = axes.ravel()
    for ax, title in zip((a, b, c, d), ("A  Absolute AAT throughput", "B  Absolute response", "C  Relative response", "D  Threshold exceedance")):
        axis(ax, title)
    ecdf(a, values(groups[0], "aat_off"), color="black", ls=":", lw=2.5)
    threshold_rows = []
    for i, (g, color) in enumerate(zip(groups, COLORS)):
        ecdf(a, values(g, "aat_on"), color=color, lw=2.5, ls=["-", "--", "-."][i])
        ecdf(b, values(g, "aat_difference"), color=color, lw=2.5, ls=["-", "--", "-."][i])
        ecdf(c, values(g, "relief_pct"), color=color, lw=2.5, ls=["-", "--", "-."][i])
        for j, threshold in enumerate((10, 20, 30)):
            fraction = 100 * np.mean(values(g, "relief_pct") > threshold)
            x = j + (i - 1) * .31
            d.scatter(x, fraction, s=40, c=color, marker=["o", "s", "^"][i], zorder=4)
            d.text(x, fraction + 3.5 + (i % 2) * 11, f"{fraction:.1f}", ha="center", va="bottom", fontsize=10.3, color=color)
            threshold_rows.append({"formulation": MODEL_LABELS[i], "threshold_percent": threshold,
                                   "vectors_above_threshold": int(np.sum(values(g, "relief_pct") > threshold)),
                                   "total_vectors": 5000, "percent_vectors": fraction})
    for ax in (a, b, c):
        ax.set_ylim(0, 1.015)
        ax.set_ylabel("Cumulative fraction")
    a.set_xlabel("AAT flux\n(" + "nmol min⁻¹ mg⁻¹" + ")")
    a.set_xlim(0, max(max(values(g, "aat_on")) for g in groups) * 1.04)
    a.text(.97, .12, "Dotted black = shared OFF\nColored curves = ON", ha="right", va="bottom", transform=a.transAxes, fontsize=10.3, linespacing=1.5)
    b.set_xlabel(r"$\Delta$AAT flux" + "\n(" + "nmol min⁻¹ mg⁻¹" + ")")
    b.set_xlim(0, max(max(values(g, "aat_difference")) for g in groups) * 1.05)
    c.set_xscale("log")
    c.set_xlim(2, 300)
    c.set_xticks([3, 10, 30, 100, 300], ["3", "10", "30", "100", "300"])
    c.set_xlabel("ON-minus-OFF change (%)\nLogarithmic horizontal scale")
    d.set_ylim(0, 109)
    d.set_xlim(-.55, 2.55)
    d.set_xticks([0, 1, 2], [">10%", ">20%", ">30%"])
    d.set_ylabel("Parameter vectors (%)")
    d.set_xlabel("Relative-response threshold")
    handles = [Line2D([0], [0], color=color, lw=2, ls=["-", "--", "-."][i], label=MODEL_LABELS[i]) for i, color in enumerate(COLORS)]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .995), frameon=False, ncol=1, fontsize=10.5,
               handlelength=3, labelspacing=.25)
    fig.text(.10, .025, "The same 5,000 parameter vectors are reused in all three formulations.", fontsize=10.5)
    for ax in (a, b, c, d):
        ax.tick_params(axis="both", pad=6)
        ax.xaxis.label.set_linespacing(1.5)
        ax.yaxis.label.set_linespacing(1.5)
    save(fig, out, "R4_independent_distributions")
    write_csv(out / "R4_independent_vectors.csv", [compact_vector(r) for r in data])
    write_csv(out / "R4_threshold_exceedance.csv", threshold_rows)
    return {"vectors_per_formulation": 5000, "formulations": 3, "native_pairs": 15000,
            "medians_percent": [float(np.median(values(g, "relief_pct"))) for g in groups]}


def figure_s5(rows, out):
    data = [r for r in rows if r["family"] == "correlated_1000"]
    assert len(data) == 10000
    fig, axes = plt.subplots(2, 3, figsize=(8.3, 8.3))
    fig.subplots_adjust(left=.13, right=.965, top=.93, bottom=.19, wspace=.52, hspace=.62)
    formulations = [("effective", "first_order"), ("pingpong", "bilateral")]
    max_abs = max(max(values(data, "aat_off")), max(values(data, "aat_on"))) * 1.04
    max_delta = max(values(data, "aat_difference")) * 1.04
    letters = iter("ABCDEF")
    scenario_summary = []
    for row_index, formulation in enumerate(formulations):
        subset = [r for r in data if (r["law"], r["transport"]) == formulation]
        for j, ax in enumerate(axes[row_index]):
            label = ("Paired fluxes", "Absolute change", "Relative change")[j]
            axis(ax, next(letters) + "  " + label)
        for i, scenario in enumerate(SCENARIOS):
            g = [r for r in subset if r["meta_scenario"] == scenario]
            assert len(g) == 1000
            color = SCENARIO_COLORS[i]
            marker = SCENARIO_MARKERS[i]
            axes[row_index, 0].scatter(values(g, "aat_off"), values(g, "aat_on"), s=4.5,
                color=color, marker=marker, alpha=.22, linewidths=.30, rasterized=True)
            ecdf(axes[row_index, 1], values(g, "aat_difference"), color=color, lw=1.4, ls=SCENARIO_STYLES[i])
            ecdf(axes[row_index, 2], values(g, "relief_pct"), color=color, lw=1.4, ls=SCENARIO_STYLES[i])
            if row_index == 0:
                scenario_summary.append({"scenario": SCENARIO_LABELS[i], "vectors": 1000,
                    "OAA_acetyl_CoA_Spearman_rho": float(g[0]["meta_rho_oaa_accoa"]),
                    "OAA_export_Spearman_rho": float(g[0]["meta_rho_oaa_export"]),
                    "marginals_preserved": g[0]["meta_marginals_preserved"],
                    "random_seed": 123})
        a, b, c = axes[row_index]
        a.plot([0, max_abs], [0, max_abs], color="#777777", lw=1, ls=":", zorder=0)
        a.set_xlim(0, max_abs)
        a.set_ylim(0, max_abs)
        a.set_xlabel("OFF AAT flux\n(" + SHORT_UNIT + ")")
        a.set_ylabel("ON AAT flux\n(" + SHORT_UNIT + ")")
        b.set_xlim(0, max_delta)
        b.set_ylim(0, 1.015)
        b.set_xlabel(r"$\Delta$AAT flux" + "\n(" + SHORT_UNIT + ")")
        b.set_ylabel("Cumulative fraction")
        c.set_xscale("log")
        c.set_xlim(1.5, 350)
        c.set_xticks([3, 10, 30, 100, 300], ["3", "10", "30", "100", "300"])
        c.set_ylim(0, 1.015)
        c.set_ylabel("Cumulative fraction")
        c.set_xlabel("Relative change (%)\nLogarithmic scale")
    fig.text(.13, .982, "Effective AAT with first-order export", fontsize=12, fontweight="bold", va="top")
    fig.text(.13, .535, "Ping-pong AAT with bilateral exchange", fontsize=12, fontweight="bold", va="top")
    handles = [Line2D([0], [0], color=SCENARIO_COLORS[i], ls=SCENARIO_STYLES[i], marker=SCENARIO_MARKERS[i],
                      ms=5, lw=1.5, label=SCENARIO_LABELS[i]) for i in range(5)]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52, .045), frameon=False, ncol=3, fontsize=10,
               columnspacing=1.1, handlelength=2.6)
    fig.text(.13, .018, "Each scenario reuses 1,000 parameter vectors across both formulations.", fontsize=10)
    save(fig, out, "S5_dependency_scenarios")
    write_csv(out / "S5_dependency_vectors.csv", [compact_vector(r) for r in data])
    write_csv(out / "S5_dependency_design.csv", scenario_summary)
    return {"scenarios": 5, "vectors_per_scenario": 1000, "formulations": 2, "native_pairs": 10000,
            "dependency_design": scenario_summary}


def figure_s6(rows, out):
    sinks = [r for r in rows if r["family"] == "sink_control"]
    microscopic = [r for r in rows if r["family"] == "microscopic_family"]
    assert len(sinks) == 27 and len(microscopic) == 18
    fig, axes = plt.subplots(2, 2, figsize=(8.3, 8.6))
    fig.subplots_adjust(left=.11, right=.96, bottom=.19, top=.92, wspace=.38, hspace=.55)
    a, b, c, d = axes.ravel()
    axis(a, "A  Matched sink controls")
    axis(b, "B  Sink and AAT response")
    limits = max(max(values(sinks, "aat_off")), max(values(sinks, "aat_on"))) * 1.1
    max_sink = max(values(sinks, "sink_on")) * 1.08
    for i, sink in enumerate(("aspnat", "generic_linear", "generic_saturable")):
        group = [r for r in sinks if r["sink_type"] == sink]
        label = ("ASPNAT", "Linear sink", "Saturable sink")[i]
        kw = dict(color=COLORS[i], marker=("o", "s", "^")[i], s=36, alpha=.85, edgecolors="white", linewidths=.35)
        a.scatter(values(group, "aat_off"), values(group, "aat_on"), label=label, **kw)
        b.scatter(values(group, "sink_on"), values(group, "aat_difference"), **kw)
    a.plot([0, limits], [0, limits], color="#777777", lw=1, ls=":")
    a.set(xlim=(0, limits), ylim=(0, limits), xlabel="OFF AAT flux\n(" + SHORT_UNIT + ")", ylabel="ON AAT flux\n(" + SHORT_UNIT + ")")
    b.plot([0, max_sink], [0, max_sink], color="#777777", lw=1, ls=":")
    b.set(xlim=(0, max_sink), ylim=(0, max_sink), xlabel="Additional aspartate sink\n(" + SHORT_UNIT + ")", ylabel=r"$\Delta$AAT flux" + "\n(" + SHORT_UNIT + ")")
    b.text(.97, .93, r"Dotted line is $\Delta$AAT = sink", ha="right", va="top", transform=b.transAxes, fontsize=9)
    fig.legend(*a.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(.5, .995), ncol=3, frameon=False, fontsize=11)
    lo, hi = min(values(microscopic, "aat_difference")), max(values(microscopic, "aat_difference"))
    span = max(hi - lo, .0001)
    norm = Normalize(lo - .08 * span, hi + .08 * span)
    cmap = LinearSegmentedColormap.from_list("native_blue", ["#eef3f7", COLORS[0]])
    micro_rows = []
    for ax, tr, title in ((c, "first_order", "C  Ping-pong, first-order export"), (d, "bilateral", "D  Ping-pong, bilateral exchange")):
        group = [r for r in microscopic if r["transport"] == tr]
        matrix = np.zeros((3, 3))
        fractions = [.1, .5, .9]
        cells = {}
        for row in group:
            f = float(row["parameter_pp_forward_fraction"])
            reverse = float(row["parameter_pp_reverse_fraction"])
            i, j = fractions.index(reverse), fractions.index(f)
            matrix[i, j] = float(row["aat_difference"])
            cells[(i, j)] = float(row["relief_pct"])
            micro_rows.append({"transport": "first-order export" if tr == "first_order" else "bilateral exchange",
                "forward_residence_fraction": f, "reverse_residence_fraction": reverse,
                "AAT_OFF": float(row["aat_off"]), "AAT_ON": float(row["aat_on"]),
                "AAT_difference": matrix[i, j], "relative_change_percent": cells[(i, j)]})
        ax.imshow(matrix, origin="lower", cmap=cmap, norm=norm, aspect="equal")
        ax.set_title(title, loc="left", fontsize=11.2, fontweight="bold", pad=8)
        ax.set_xticks(range(3), ["0.1", "0.5", "0.9"])
        ax.set_yticks(range(3), ["0.1", "0.5", "0.9"])
        ax.set_xlabel("Forward residence fraction")
        ax.set_ylabel("Reverse residence fraction")
        for (i, j), pct in cells.items():
            color = "white" if norm(matrix[i, j]) > .55 else "black"
            ax.text(j, i, f"{matrix[i,j]:.5f}\n{pct:.2f}%", ha="center", va="center", fontsize=9.5, color=color)
    color_ax = fig.add_axes([.30, .070, .44, .012])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=color_ax, orientation="horizontal")
    cb.set_label(r"$\Delta$AAT flux (" + SHORT_UNIT + ")", fontsize=9.5, labelpad=2)
    cb.ax.tick_params(labelsize=8.5, pad=2)
    save(fig, out, "S6_sink_and_microscopic_controls")
    sink_rows = [{"sink": {"aspnat": "ASPNAT", "generic_linear": "linear", "generic_saturable": "saturable"}[r["sink_type"]],
        "OAA_mM": float(r["parameter_OAA"]), "export_coefficient_per_min": float(r["parameter_k_export"]),
        "AAT_OFF": float(r["aat_off"]), "AAT_ON": float(r["aat_on"]), "AAT_difference": float(r["aat_difference"]),
        "sink_flux": float(r["sink_on"]), "export_change": float(r["export_change"]),
        "relative_change_percent": float(r["relief_pct"])} for r in sinks]
    write_csv(out / "S6_sink_controls.csv", sink_rows)
    write_csv(out / "S6_microscopic_family.csv", micro_rows)
    return {"sink_conditions": 27, "microscopic_family_conditions": 18,
            "microscopic_delta_range": [lo, hi], "microscopic_percent_range": [min(values(microscopic, "relief_pct")), max(values(microscopic, "relief_pct"))]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    root = args.root.resolve()
    args.out.mkdir(parents=True, exist_ok=False)
    integrity_path = root / "antimony_analysis/core_integrity_v1/verification.json"
    integrity = json.loads(integrity_path.read_text())
    if integrity["passed"] is not True:
        raise RuntimeError("Completed native result integrity gate has not passed")
    sources = {"uncertainty": root / "antimony_results/core_uncertainty_v2/paired_fluxes.csv",
               "deterministic": root / "antimony_results/core_deterministic_v1/paired_fluxes.csv"}
    for p in sources.values():
        manifest = json.loads((p.parent / "manifest.json").read_text())
        if sha(p) != manifest[p.name]:
            raise RuntimeError("Native plotting input identity changed")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11.5, "axes.labelsize": 11.5,
        "text.color": "black", "axes.labelcolor": "black", "axes.edgecolor": "black",
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})
    uncertainty = native_rows(read_csv(sources["uncertainty"]))
    deterministic = native_rows(read_csv(sources["deterministic"]))
    result = {"R4": figure_r4(uncertainty, args.out), "S5": figure_s5(uncertainty, args.out),
              "S6": figure_s6(deterministic, args.out)}
    captions = """# Native simulation figure captions

## Figure R4. Distributions across the original independent parameter design

The same 5,000 frozen ten-parameter vectors are evaluated in three formulations. These are 15,000 paired native Antimony calculations. A shows cumulative distributions of the shared OFF throughput and the formulation-specific ON throughput. B shows the absolute ON-minus-OFF AAT change. C shows the relative change with a logarithmic horizontal scale so that the complete range is retained. D shows the percentage of parameter vectors exceeding prespecified relative-response thresholds. All 5,000 pairs in each formulation passed the same numerical and continuation criteria. The sampled ASPNAT capacity prior is 5 to 100 under the stated effective matrix-volume convention. It excludes the separate low assay-transfer capacity cases of 23/60 and 27/60. The vectors are modeled scenarios, not biological replicates or experimental confidence intervals. Absolute rates are nmol/min/mg reference protein under the assumed 1 microlitre/mg matrix-volume convention. No empirical neuronal protein-to-tissue conversion is implied.

## Figure S5. Effects of imposed parameter dependencies

Each of five dependency scenarios contains 1,000 parameter vectors evaluated with the effective AAT/first-order-export formulation and with the ping-pong AAT/bilateral-exchange formulation. The top and bottom rows show these formulations separately. The paired-flux panels show every OFF/ON pair and a dotted identity line. The remaining panels show empirical cumulative distributions of absolute and relative AAT changes. Relative axes are logarithmic. Scenario A imposes an inverse OAA/acetyl-CoA dependency. Scenario B adds a positive OAA/export dependency. Transformed scenarios alter selected marginal distributions through clipped scores. Rank-preserved scenarios retain each original sampled marginal exactly. The construction is shared across formulations, giving 10,000 paired calculations. All pass the numerical gates. These dependencies are imposed sensitivity assumptions, not measured correlations. Colors and symbols identify design scenarios, not experimental groups. Exact realized rank correlations and all vectors are supplied in the source tables. Absolute rates use the same reference-protein convention as R4.

## Figure S6. Product-removal controls and microscopic AAT nonidentifiability

A compares native OFF/ON AAT rates for ASPNAT and two generic aspartate sinks across three OAA values and three export coefficients. The linear and saturable sinks are matched to the freshly integrated original ON ASPNAT flux at its corresponding aspartate concentration. Their parameters are then fixed across the structural controls. The dotted identity line marks zero AAT change. B compares the additional sink flux with the absolute AAT response. The dotted line marks complete conversion of added sink flux into additional AAT throughput. Points below it also displace existing aspartate export. C and D show nine positive microscopic ping-pong realizations with the same apparent capacities, affinities and equilibrium constant. The free forward and reverse residence fractions each take values 0.1, 0.5 and 0.9. C uses first-order export and D uses bilateral exchange. Heatmap color and first-line cell numbers show the absolute AAT difference. The second line gives the corresponding relative change. Every microscopic case is matched to the same native original OFF point. All 27 sink comparisons and 18 microscopic comparisons passed the numerical gates. These are structural sensitivity scenarios, not identified neuronal elementary constants. Absolute rates are nmol/min/mg reference protein under the assumed volume convention.
"""
    (args.out / "captions.md").write_text(captions)
    provenance = {"native_results_only": True, "integrity_gate_sha256": sha(integrity_path),
        "plotting_script_sha256": sha(Path(__file__)),
        "sources": {name: {"relative_file": str(p.relative_to(root)), "sha256": sha(p)} for name, p in sources.items()},
        "figures": result, "style": {"colors": COLORS, "width_inches": 8.3, "png_dpi": 300},
        "plotting_runs_biological_simulations": False}
    (args.out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    manifest = {p.name: sha(p) for p in args.out.iterdir() if p.is_file()}
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"out": str(args.out), "figures": result, "file_count": len(manifest)}))


if __name__ == "__main__":
    main()
