# Author: Narayanan Puthillathu
"""Run mitochondrial aspartate–NAA simulations and export numerical results."""

import argparse
import csv
import json
from pathlib import Path

import mitochondrial_aspartate_node as model


def write_json(path, values):
    """Serialize model outputs without rounding floating-point values."""
    with path.open("w", encoding="utf-8") as stream:
        json.dump(model.to_builtin(values), stream, indent=2)
        stream.write("\n")


def baseline():
    """Return matched steady states with ASPNAT active and inactive."""
    results = {}
    for active, label in ((True, "ON"), (False, "OFF")):
        solution = model.run(model.PARAMS, model.INIT, active)
        concentrations, fluxes = model.steady_state(
            solution, model.PARAMS, active
        )
        results[label] = {
            "concentrations": concentrations,
            "fluxes": fluxes,
            "convergence": solution.solver_metadata,
        }
    return results


def write_lhs_pairs(path, results):
    """Export paired fluxes and convergence for the independent ensemble."""
    rows = []
    for index, parameters in enumerate(results["parameter_sets"]):
        flux_on = float(results["aat_on"][index])
        flux_off = float(results["aat_off"][index])
        row = {
            "sample": index + 1,
            **parameters,
            "AAT_ON": flux_on,
            "AAT_OFF": flux_off,
            "AAT_ON_minus_OFF": flux_on - flux_off,
            "relative_relief_percent": float(results["reliefs"][index]),
        }
        for label, key in (("ON", "convergence_on"),
                           ("OFF", "convergence_off")):
            convergence = results[key][index]
            row[f"converged_{label}"] = convergence["steady_state_success"]
            row[f"max_abs_derivative_{label}"] = convergence.get(
                "final_residual"
            )
        rows.append(row)
    if rows:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--suite",
        choices=("baseline", "main", "covariance", "perturbations",
                 "figure10", "all"),
        default="all",
        help="Simulation group to run (default: all).",
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results"),
        help="Directory for numerical results (default: results).",
    )
    args = parser.parse_args()
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=True)

    if args.suite == "baseline":
        write_json(output / "baseline.json", baseline())

    if args.suite in ("main", "all"):
        results, ensemble = model.run_all_simulations()
        write_json(output / "simulation_results.json", results)
        write_lhs_pairs(output / "independent_lhs_paired_outputs.csv", ensemble)

    if args.suite in ("covariance", "all"):
        from correlated_lhs_robustness import run_covariance_simulations

        write_json(output / "covariance_results.json",
                   run_covariance_simulations())

    if args.suite in ("perturbations", "all"):
        from perturbation_simulations import run_all_perturbations

        write_json(output / "perturbation_results.json",
                   run_all_perturbations())

    if args.suite == "figure10":
        from perturbation_simulations import deficiency_conditions

        write_json(output / "deficiency_conditions.json",
                   deficiency_conditions())

    print(f"Completed {args.suite} simulations.")


if __name__ == "__main__":
    main()
