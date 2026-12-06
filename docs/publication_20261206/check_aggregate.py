"""Check the historical aggregate synthesis; no individual data or model fitting."""
from pathlib import Path
import csv
import math

path = Path(__file__).with_name("aggregate_contrasts.csv")
with path.open(newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 41
keys = set()
for r in rows:
    key = (r["study"], r["target"], r["reference"], r["augmented"])
    assert key not in keys, key
    keys.add(key)
    b, m = float(r["base"]), float(r["model"])
    assert b > 0 and m >= 0 and int(r["n"]) > 0
    delta = m - b
    assert math.isclose(delta, float(r["delta_mae"]), abs_tol=1e-6)
    assert math.isclose(100 * delta / b, float(r["relative_delta_pct"]), abs_tol=6e-5)
    assert bool(r["lo"]) == bool(r["hi"]) == bool(r["interval"])
    if r["lo"]:
        assert float(r["lo"]) <= delta <= float(r["hi"]), key
    for name in r["source"].split(";"):
        assert (path.parent.parent / name).is_file(), name
clinical = [r for r in rows if r["level"] == "clinical_PK" and r["kind"] == "incremental"]
assert len(clinical) == 4 and len({r["study"] for r in clinical}) == 2
for r in clinical:
    print(r["target"], r["n"], r["relative_delta_pct"] + "%")
print("Checked", len(rows), "aggregate contrasts; no pooled inference.")
