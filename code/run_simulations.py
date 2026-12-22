#!/usr/bin/env python3
# Author: Narayanan Puthillathu
"""Reproduce the native Antimony simulation suites in fresh output directories."""

from pathlib import Path
import argparse
import hashlib
import importlib.metadata as metadata
import json
import os
import platform
import subprocess
import sys
import sysconfig
import time


ROOT = Path(__file__).resolve().parent


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify_sources():
    manifest = read_json(ROOT / "package_manifest.json")
    for relative, expected in manifest["files"].items():
        path = ROOT / relative
        actual = hashlib.sha256(path.read_bytes()).hexdigest()
        if actual != expected["sha256"] or path.stat().st_size != expected["bytes"]:
            raise RuntimeError(f"Package file changed: {relative}")
    return len(manifest["files"])


def runtime_check():
    recorded = read_json(ROOT / "environment.json")
    actual = {name: metadata.version(name) for name in recorded["direct_dependencies"]}
    mismatches = {name: {"expected": value, "actual": actual[name]}
                  for name, value in recorded["direct_dependencies"].items()
                  if actual[name] != value}
    if platform.python_version() != recorded["python"]:
        mismatches["Python"] = {"expected": recorded["python"],
                                "actual": platform.python_version()}
    if mismatches:
        raise RuntimeError("Use the recorded runtime versions: " + json.dumps(mismatches))
    return {"python": platform.python_version(), "dependencies": actual}


def native_environment():
    environment = dict(os.environ)
    environment["PYTHONDONTWRITEBYTECODE"] = "1"
    environment.setdefault("MPLBACKEND", "Agg")
    # Native modules can depend on the interpreter's shared libpython. Set the
    # search path before importing them in the child interpreter.
    if sys.platform.startswith("linux"):
        candidates = [Path(sys.prefix) / "lib", Path(sys.base_prefix) / "lib"]
        library_dir = sysconfig.get_config_var("LIBDIR")
        if library_dir:
            candidates.append(Path(library_dir))
        paths = list(dict.fromkeys(str(p) for p in candidates if p.is_dir()))
        existing = environment.get("LD_LIBRARY_PATH")
        if existing:
            paths.append(existing)
        environment["LD_LIBRARY_PATH"] = os.pathsep.join(paths)
    return environment


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=["verify", "qualify", "deterministic",
                        "uncertainty", "assay", "physiology", "extensions",
                        "standards", "all"], default="qualify")
    parser.add_argument("--out", type=Path, help="A new output directory; required except for verify")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    count = verify_sources()
    if args.stage == "verify":
        print(json.dumps({"package_files_verified": count, "passed": True}))
        return
    if args.out is None:
        parser.error("--out is required for simulation or qualification")
    runtime = runtime_check()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    logs = out / "logs"
    logs.mkdir()
    environment = native_environment()
    receipt = {"stage": args.stage, "runtime": runtime,
               "package_files_verified": count, "steps": [], "passed": False}

    def save():
        (out / "reproduction_receipt.json").write_text(
            json.dumps(receipt, indent=2) + "\n", encoding="utf-8")

    def run(label, script, *arguments):
        started = time.monotonic()
        command = [sys.executable, str(ROOT / script), *map(str, arguments)]
        print(f"Running {label}; log: {logs / (label + '.log')}", flush=True)
        with (logs / (label + ".log")).open("w", encoding="utf-8") as handle:
            completed = subprocess.run(command, cwd=ROOT, env=environment,
                                       stdout=handle, stderr=subprocess.STDOUT)
        receipt["steps"].append({"name": label, "script": script,
                                 "exit_code": completed.returncode,
                                 "elapsed_seconds": time.monotonic() - started})
        save()
        if completed.returncode:
            raise RuntimeError(f"{label} failed; inspect {logs / (label + '.log')}")

    try:
        source_gate = out / "source_qualification" / "qualification.json"
        run("source_qualification", "antimony_execution/core/qualify_native.py",
            "--out", source_gate.parent)
        needs_core = args.stage in {"qualify", "deterministic", "uncertainty", "assay", "all"}
        needs_extensions = args.stage in {"qualify", "extensions", "all"}
        if needs_core:
            kinetics_gate = out / "kinetics_qualification" / "qualification.json"
            run("kinetics_qualification", "antimony_execution/kinetics/qualify_kinetics.py",
                "--out", kinetics_gate.parent)
        if needs_extensions:
            extension_gate = out / "extension_qualification" / "qualification.json"
            run("extension_qualification", "antimony_execution/extensions/validate_models.py",
                "--output", extension_gate)
        if args.stage in {"qualify", "all"}:
            run("physiology_qualification", "antimony_execution/physiology/run_physiology.py",
                "--profile", "smoke", "--out", out / "physiology_qualification")
        if args.stage in {"qualify", "standards", "all"}:
            run("sbml_serialization", "antimony_execution/standards/export_native.py",
                "--source-gate", source_gate, "--out", out / "sbml_serialization")
        for group in ("deterministic", "uncertainty", "assay"):
            if args.stage in {group, "all"}:
                run(group, "antimony_execution/core/run_core.py", "--group", group,
                    "--source-gate", source_gate, "--kinetics-gate", kinetics_gate,
                    "--workers", args.workers, "--out", out / group)
        if args.stage in {"physiology", "all"}:
            run("physiology", "antimony_execution/physiology/run_physiology.py",
                "--profile", "full", "--out", out / "physiology")
        if args.stage in {"extensions", "all"}:
            run("extensions", "antimony_execution/extensions/run_extensions.py",
                "--source-gate", source_gate, "--extension-gate", extension_gate,
                "--workers", args.workers, "--output", out / "extensions")
        receipt["passed"] = True
        save()
        print(json.dumps({"passed": True, "stage": args.stage,
                          "steps_completed": len(receipt["steps"])}), flush=True)
    except BaseException as error:
        receipt["error"] = f"{type(error).__name__}: {error}"
        save()
        raise


if __name__ == "__main__":
    main()
