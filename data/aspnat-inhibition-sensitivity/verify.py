# Author: Narayanan Puthillathu
import json
import math
from pathlib import Path

rows = json.loads((Path(__file__).resolve().parent / "cases.json").read_text())
assert len(rows) == 12
assert len({(r["law"], r["capacity"], r["clearance"]) for r in rows}) == 12
baseline = {}
for row in rows:
    off, on = (row["branches"][key] for key in ("off", "on"))
    assert row["accepted"] and off["accepted"] and on["accepted"]
    naa = on["concentrations"]["NAA"]
    assert math.isclose(on["fluxes"]["J_ASPNAT"], row["clearance"] * naa, rel_tol=1e-6)
    first, last = (branch["fluxes"]["J_AAT"] for branch in (off, on))
    if row["capacity"] == 29 and row["clearance"] == .01:
        baseline[row["law"]] = [round(naa, 2), round(100 * (last - first) / first, 2)]
assert baseline == {"empirical": [7.92, 30.92], "substrate_dependent": [13.51, 56.99]}
print(json.dumps({"check": "ASPNAT substrate inhibition sensitivity",
                  "native_pairs": len(rows), "reference_endpoints": baseline}))
