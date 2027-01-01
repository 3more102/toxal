#!/usr/bin/env python3
"""Corrupt numeric evidence, keeping reversal parity; require oracle rejection."""
import csv,subprocess,sys,tempfile,shutil
from pathlib import Path
source=Path(sys.argv[1]);oracle=Path(__file__).with_name("oracle.py")
with tempfile.TemporaryDirectory() as temp:
    for label,key in [("false-sequential","sequential"),("false-grouped","grouped")]:
        p=Path(temp)/label;shutil.copytree(source,p)
        q=p/"queries.csv"
        with q.open() as f: rows=list(csv.DictReader(f))
        # Table 4 is first high-contrast long plateau; full interval first.
        row=next(r for r in rows if r["table"]=="4")
        row[key]=row["reverse_"+key]="0x1p+0"
        with q.open("w") as f:
            writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
        r=subprocess.run([sys.executable,str(oracle),str(p)],capture_output=True,text=True)
        assert r.returncode!=0 and "AssertionError" in r.stderr,label
        print("Rejected",label)
