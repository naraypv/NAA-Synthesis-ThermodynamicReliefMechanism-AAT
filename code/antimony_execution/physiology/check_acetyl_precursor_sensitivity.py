# Author: Narayanan Puthillathu
"""Replay central acetyl labeling sensitivity through the native model."""
import hashlib
import json
from pathlib import Path
import sys

import tellurium

PACKAGE = Path(__file__).resolve().parents[3]
PHYSIOLOGY = PACKAGE / "code/antimony_execution/physiology"
sys.path.insert(0, str(PHYSIOLOGY))
from run_physiology import FIT_MODEL, TRACER, fit_observation, tracer_uniform


def main():
    total_residence = 8.0 / 0.70
    by_lag = []
    for lag in (0.0, 0.5, 1.0, 2.0):
        fits = []
        for clearance in (0.003, 0.01, 0.03, 0.1):
            external_residence = total_residence - 1 / (60 * clearance)
            assert external_residence > 0
            curve, _ = tracer_uniform(clearance, external_residence, lag, 19.0)
            matched, _ = fit_observation(curve[:, 4], lag, 19.0)
            step, _ = fit_observation(curve[:, 4], 0.0, 19.0)
            fits.append(dict(clearance_per_min=clearance,
                             precursor_aware_h=matched["tau_h"], step_fit_h=step["tau_h"]))
        aware_count = sum(12 <= row["precursor_aware_h"] <= 16 for row in fits)
        step_count = sum(12 <= row["step_fit_h"] <= 16 for row in fits)
        by_lag.append(dict(precursor_lag_h=lag, aware_in_band=aware_count,
                           step_in_band=step_count, fits=fits))
    assert [row["aware_in_band"] for row in by_lag] == [0, 0, 0, 0]
    assert [row["step_in_band"] for row in by_lag] == [0, 0, 2, 3]
    sources = [PHYSIOLOGY / "run_physiology.py", TRACER, FIT_MODEL]
    print(json.dumps(dict(success=True, tellurium=tellurium.__version__,
                          input_sha256={str(p.relative_to(PACKAGE)): hashlib.sha256(p.read_bytes()).hexdigest()
                                        for p in sources}, lag_results=by_lag), indent=2))


if __name__ == "__main__":
    main()
