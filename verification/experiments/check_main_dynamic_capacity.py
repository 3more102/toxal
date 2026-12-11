"""Check conservative heat controls and equality of the optimized solver's diagnostics."""
import csv
import math
from pathlib import Path
import sys

budget = 1e-6
expected = {
    ("wrong", 786432): ("physical_reject", 3, 10_000, 65*65*33),
    ("absolute", 786432): ("balance_reject", 1, 100_000_000, 65*65*33),
    ("moving", 786432): ("pass", 3, 100_000_000, 65*65*33),
    ("moving", 6291456): ("pass", 3, 100_000_000, 129*129*65),
}
physical_keys = ("max_field_K", "max_storage_J", "max_weak_reaction_J",
                 "max_wall_flux_J", "max_source_J", "max_robin_J", "max_balance_J")
rows = {}
with open(sys.argv[1], newline="") as f:
    for row in csv.DictReader(f):
        assert None not in row and None not in row.values(), row
        case = row["mode"], int(row["cells"])
        outcome, frames, contrast, nodes = expected[case]
        label = {("wrong",786432): "wrong", ("absolute",786432): "absolute",
                 ("moving",786432): "wide", ("moving",6291456): "huge"}[case]
        version = row["version"]
        assert version in ("previous", "candidate") and (version, case) not in rows, row
        rows[version, case] = row
        assert row["outcome"] == outcome and int(row["callbacks"]) == frames, row
        assert float(row["K_ratio"]) == contrast, row
        trace = Path(sys.argv[1]).parent / f"{version}.{label}.trace"
        assert trace.stat().st_size == 8 * frames * nodes, row
        for metric in ("solver_s", "peak_RSS_KiB", "peak_virtual_KiB"):
            value = float(row[metric])
            assert math.isfinite(value) and value > 0, row
        if outcome == "balance_reject":
            assert int(row["rejected_step"]) == 1 and float(row["rejected_time_s"]) == .375, row
            v = float(row["rejected_residual_J"])
            assert math.isfinite(v) and abs(v) > budget, row
            continue
        assert 0 < float(row["max_cg_gate_fraction"]) <= 1, row
        values = {k: float(row[k]) for k in physical_keys}
        assert all(math.isfinite(v) and v >= 0 for v in values.values()), row
        if outcome == "physical_reject":
            # Wrong physics should be demonstrated even though the discrete gate passed.
            assert values["max_balance_J"] <= budget, row
            assert values["max_field_K"] > 1.0 and values["max_source_J"] > 1.0, row
        else:
            assert values["max_field_K"] <= 2e-7 and values["max_storage_J"] <= 1e-5, row
            assert all(values[k] <= budget for k in physical_keys[2:]), row
assert len(rows) == 2 * len(expected), rows.keys()
ignore = {"version", "solver_s", "peak_RSS_KiB", "peak_virtual_KiB"}
for case in expected:
    a, b = rows["previous", case], rows["candidate", case]
    assert all(a[k] == b[k] for k in a.keys() - ignore), (a, b)
print("Verified 8 previous/candidate cases: exact ledgers, exact trace sizes, and both negative controls.")
