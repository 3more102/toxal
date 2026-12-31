"""Reject version/key/count/nonfinite/value corruption of a real v1 dataset."""
import csv, tempfile, pathlib, sys
from oracle import validate
source=pathlib.Path(sys.argv[1])
with source.open(newline='') as f:original=list(csv.reader(f))
def clone():return [r.copy() for r in original]
def rejection(rows,p):
    with p.open('w',newline='') as f:csv.writer(f).writerows(rows)
    try:validate(p,p.with_suffix('.metrics'))
    except (AssertionError,ValueError,KeyError):return
    raise AssertionError("corrupt dataset unexpectedly accepted")
with tempfile.TemporaryDirectory() as d:
    p=pathlib.Path(d)/'bad.csv';tests=[]
    r=clone();r[0][2]='2';tests.append(r)
    r=clone();r.append(r[-1]);tests.append(r)
    r=clone();r.pop();tests.append(r)
    r=clone();r[1][-1]='nan';tests.append(r)
    r=clone();r[2][6]=str(float(r[2][6])*1.01);tests.append(r)
    r=clone();r[2][0]='unknown';tests.append(r)
    r=clone();r[1].pop();tests.append(r)
    for r in tests:rejection(r,p)
print(len(tests),'corrupted v1 datasets rejected')
