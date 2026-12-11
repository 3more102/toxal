"""Validate binary field and ledger replay from the conservative capacity witness."""
import csv
import hashlib
import math
from pathlib import Path
import sys

run = Path(sys.argv[1])
cells, nodes, total, split = {
    "wide": (786432, 65*65*33, 4, 2),
    "huge": (6291456, 129*129*65, 10, 6),
    "max": (12582912, 129**3, 4, 2),
}[sys.argv[2]]
frame_bytes = nodes * 8
ledger_keys = ("time_s", "heat_J", "source_J", "neumann_J", "robin_J",
               "weak_reaction_J", "balance_J", "iterations", "residual_norm",
               "initial_residual_norm", "geometric_reaction_J")
metrics = ("cells", "ratio", "mode", "status", "frames", "iterations",
           "cg_gate_fraction", "field_K", "heat_J", "weak_J", "wall_J",
           "rounded_wall_J", "weak_vs_wall_J", "balance_J", "source_J",
           "robin_J", "reject_step", "reject_time", "reject_residual",
           "solver_s", "rss_KiB", "virtual_KiB")
digests = {}
for name, count in (("full", total+1), ("resume", total-split+1), ("fault", 1)):
    path = run/f"{name}.trace"
    assert path.stat().st_size == count * frame_bytes, name
    with path.open("rb") as f:
        digests[name] = hashlib.file_digest(f, "sha256").hexdigest()
    if name == "fault":
        row = next(csv.reader((run/"fault.csv").read_text().splitlines()))
        assert row == ["capacity_reject", str(cells), str(cells*4), "1"], row
        assert (run/"fault.ledger").stat().st_size == 0
        assert "capacity" in (run/"fault.err").read_text()
        continue
    row = next(csv.reader((run/f"{name}.csv").read_text().splitlines()))
    m = dict(zip(metrics, row, strict=True))
    assert (m["status"], int(m["cells"]), int(m["frames"])) == ("pass", cells, count), m
    assert 0 < float(m["field_K"]) <= 2e-7 and 0 < float(m["cg_gate_fraction"]) <= 1, m
    for key in ("weak_J", "wall_J", "balance_J", "source_J", "robin_J"):
        v = float(m[key])
        assert math.isfinite(v) and 0 <= v <= 1e-6, (key, v)

with (run/"full.trace").open("rb") as full, (run/"resume.trace").open("rb") as resume:
    full.seek(split*frame_bytes)
    for frame in range(total-split+1):
        assert full.read(frame_bytes) == resume.read(frame_bytes), frame
with (run/"full.trace").open("rb") as full:
    full.seek(split*frame_bytes)
    assert full.read(frame_bytes) == (run/"fault.trace").read_bytes()
full_ledger = (run/"full.ledger").read_bytes().splitlines()
replayed_ledger = (run/"resume.ledger").read_bytes().splitlines()
assert len(full_ledger) == total and full_ledger[split:] == replayed_ledger
for k, row in enumerate(csv.reader(l.decode() for l in full_ledger), start=1):
    d = dict(zip(ledger_keys, row, strict=True))
    assert float(d["time_s"]) == .25+k*.125
    expected = -.125*.125*(40+20*(float(d["time_s"])-.0625))
    assert abs(float(d["weak_reaction_J"])-expected) <= 1e-6
    assert abs(float(d["geometric_reaction_J"])-expected) <= 1e-6
    assert abs(float(d["balance_J"])) <= 1e-6
if sys.argv[2] in ("huge", "max") or (run/"truncated.exit").is_file():
    assert (run/"truncated.exit").read_text().strip() == "1"
    assert (run/"truncated.trace").stat().st_size == 0
    assert not (run/"truncated.ledger").exists()
    assert "checkpoint" in (run/"truncated.err").read_text().lower()
print(f"{cells} elements, {total} accepted steps, {total-split} exact resumed steps; "
      f"rejected the last of {cells*4} capacity samples without publishing a new field")
for kind, sha in digests.items():
    print(f"{kind}_sha256={sha}")
