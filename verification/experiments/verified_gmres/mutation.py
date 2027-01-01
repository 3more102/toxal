#!/usr/bin/env python3
"""Negative controls: the independent oracle must reject altered evidence."""
import csv
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

src=Path(sys.argv[1]); oracle=Path(__file__).with_name("oracle.py")
with tempfile.TemporaryDirectory() as temporary:
    for name,changes in [
        ("false-success",{"converged":"1","status":"0"}),
        ("rounded-zero",{"final_lo":"0x0p+0","final_hi":"0x0p+0"}),
        ("budget-ledger",{"iterations":"99999"}),
        ("target-corruption",{"target_lo":"0x1p+0","target_hi":"0x1p+0"}),
    ]:
        dst=Path(temporary)/name;shutil.copytree(src,dst)
        p=dst/"cases.csv"
        with p.open() as f: rows=list(csv.DictReader(f))
        row=next(r for r in rows if r["kind"]=="false_zero_scalar")
        row.update(changes)
        with p.open("w") as f:
            writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
        result=subprocess.run([sys.executable,str(oracle),str(dst)],capture_output=True,text=True)
        assert result.returncode!=0 and "AssertionError" in result.stderr, name
        print("Rejected", name)
