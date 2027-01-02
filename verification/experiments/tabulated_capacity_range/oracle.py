#!/usr/bin/env python3
"""Independent exact Fraction oracle for binary64 table data and intervals."""
import csv
import math
import sys
from collections import defaultdict,Counter
from fractions import Fraction as F
from pathlib import Path

def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def frac(s):return F.from_float(float.fromhex(s))
def value(t,c,x):
    # Exact interpolant, using independent nonnegative barycentric weights.
    for i in range(len(t)-1):
        if t[i]<=x<=t[i+1]:
            return (c[i]*(t[i+1]-x)+c[i+1]*(x-t[i]))/(t[i+1]-t[i])
    raise ValueError(x)
def exact(t,c,u,v):
    a,b=sorted((u,v))
    if a==b:return value(t,c,a)
    total=F(0)
    for i in range(len(t)-1):
        l,r=max(a,t[i]),min(b,t[i+1])
        if l<r:total+=(value(t,c,l)+value(t,c,r))*(r-l)/2
    return total/(b-a)
root=Path(sys.argv[1])
old=Path(sys.argv[2]) if len(sys.argv)>2 else None
tables=defaultdict(list);kinds={}
for r in read(root/"tables.csv"):
    tables[r["table"]].append((frac(r["temperature"]),frac(r["capacity"])))
    kinds[r["table"]]=r["kind"]
if old:
    assert (old/"tables.csv").read_bytes()==(root/"tables.csv").read_bytes()
    before=read(old/"queries.csv")
else:before=None
cases=read(root/"queries.csv")
assert len(tables)==100 and len(cases)>1700
summary=Counter();maxerr=defaultdict(float);oldmax=defaultdict(float)
for k,r in enumerate(cases):
    ti=r["table"];t,c=zip(*tables[ti]);u,v=frac(r["left"]),frac(r["right"]);expect=exact(t,c,u,v)
    assert expect>0
    assert r["sequential"]==r["reverse_sequential"] and r["grouped"]==r["reverse_grouped"]
    summary["reverse_parity"]+=2
    if before:
        prior=before[k]
        assert all(prior[key]==r[key] for key in ("table","query","left","right"))
    for method in ("sequential","grouped"):
        actual=frac(r[method]);error=abs(actual-expect)/expect
        assert math.isfinite(float(actual)) and actual>0
        assert min(c)<=actual<=max(c)
        # Quantified check of exercised data, not an all-input rounding proof.
        assert error<=F(1,10**12),(ti,r["query"],method,float(error))
        summary["candidate_checks"]+=1;maxerr[method]=max(maxerr[method],float(error))
        if before:
            old_value=frac(prior[method]);old_error=abs(old_value-expect)/expect
            oldmax[method]=max(oldmax[method],float(old_error))
            if old_error>F(1,10**12):summary["legacy_outside_tolerance"]+=1
            if error<old_error:summary["improved"]+=1
            if error>old_error:summary["rounded_worse"]+=1
            if kinds[ti]=="ordinary":
                summary["ordinary_observations"]+=1
                if r[method]==prior[method]:summary["ordinary_byte_parity"]+=1
print("tables",len(tables),"queries",len(cases),"checks",dict(summary))
print("max candidate relative errors",dict(maxerr))
if before:
    print("max legacy relative errors",dict(oldmax))
    assert summary["legacy_outside_tolerance"]>=20
