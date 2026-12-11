"""Check the thermal contrast acceptance matrix and reject malformed evidence."""
import csv
import math
import sys

wide, mega = 786432, 4718592
expected = {
    (wide, ratio, mode, 0, 0): outcome
    for ratio, outcomes in [
        (10_000, ("pass", "pass", "pass")),
        (1_000_000, ("physical_reject", "pass", "pass")),
        (100_000_000, ("physical_reject", "physical_reject", "pass")),
        (10_000_000_000, ("physical_reject", "physical_reject", "pass")),
    ]
    for mode, outcome in zip(("absolute", "constant", "moving"), outcomes)
}
expected.update({
    (wide, 1_000_000, "absolute", 1, 0): "linear_reject",
    (wide, 1_000_000, "moving", 1, 0): "pass",
    (wide, 1_000_000, "absolute", 0, 1): "balance_reject",
    (wide, 1_000_000, "moving", 0, 1): "pass",
    (mega, 10_000_000_000, "absolute", 0, 0): "physical_reject",
    (mega, 10_000_000_000, "moving", 0, 0): "pass",
    (mega, 10_000_000_000, "absolute", 0, 1): "balance_reject",
    (mega, 10_000_000_000, "moving", 0, 1): "pass",
})
budget = 1e-6
metrics = {
    "max_field_K": 2e-7, "max_storage_J": 1e-5,
    "max_weak_reaction_J": budget, "max_wall_flux_J": budget,
    "max_balance_J": budget, "max_source_J": budget, "max_robin_J": budget,
}
rows = {}
for expected_mesh, name in zip((wide, mega), sys.argv[1:], strict=True):
    with open(name, newline="") as f:
        for row in csv.DictReader(f):
            assert None not in row and None not in row.values(), row
            cells, ratio = int(row["cells"]), int(float(row["K_ratio"]))
            assert cells == expected_mesh, row
            key = cells, ratio, row["mode"], int(row["tight"]), int(row["checked"])
            assert key not in rows and row["outcome"] == expected[key], row
            rows[key] = row
            outcome, callbacks = row["outcome"], int(row["callbacks"])
            if outcome == "balance_reject":
                assert callbacks == int(row["rejected_step"]) == 1, row
                assert float(row["rejected_time_s"]) == .375, row
                signed = float(row["rejected_residual_J"])
                assert math.isfinite(signed) and abs(signed) > budget, row
            elif outcome == "linear_reject":
                assert callbacks in (1, 2), row
            else:
                cg = float(row["max_cg_gate_fraction"])
                assert callbacks == 3 and 0 < cg <= 1, row
                values = {k: float(row[k]) for k in metrics}
                assert all(math.isfinite(v) and v >= 0 for v in values.values()), row
                assert (outcome == "pass") == all(values[k] <= metrics[k] for k in metrics), row
                if outcome == "physical_reject":
                    assert values["max_balance_J"] > budget, row
                    assert values["max_wall_flux_J"] > budget, row

assert set(rows) == set(expected), set(expected) - set(rows)
for cells, ratio in [(wide, 1_000_000), (mega, 10_000_000_000)]:
    regular = rows[cells, ratio, "moving", 0, 0]
    checked = rows[cells, ratio, "moving", 0, 1]
    assert all(regular[k] == checked[k] for k in metrics | {
        "total_iterations": 0, "max_cg_gate_fraction": 0,
        "max_exact_rounded_wall_flux_J": 0, "max_weak_vs_wall_J": 0,
    }), checked
    bad = rows[cells, ratio, "absolute", 0, 0]
    assert abs(float(bad["max_wall_flux_J"])) > 10 * float(
        bad["max_exact_rounded_wall_flux_J"]), bad
print(f"Verified {len(rows)} field/flux qualification cases, including two typed pre-publication rejections.")
