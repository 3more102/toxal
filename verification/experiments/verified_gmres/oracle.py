#!/usr/bin/env python3
"""Independent exact Fraction residual and target checks on emitted binary64 inputs."""
import csv
import math
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path

root = Path(sys.argv[1])
def rows(name):
    with (root / name).open() as handle:
        return list(csv.DictReader(handle))
def frac(s):
    return F.from_float(float.fromhex(s))
def group(name):
    out = defaultdict(list)
    for row in rows(name):
        out[row["id"]].append(row)
    return out
def check_bracket(value, lo, hi):
    l, h = float.fromhex(lo), float.fromhex(hi)
    assert l >= 0 and l <= h and F.from_float(l) <= value
    assert math.isinf(h) or value <= F.from_float(h)
    assert l == h or math.nextafter(l, math.inf) == h
    # Singleton bracket iff exact representability; otherwise adjacent endpoints.
    if l != h:
        assert F.from_float(l) < value
        assert math.isinf(h) or value < F.from_float(h)
def residual(a, b, x):
    return max(abs(b[i]-sum(a[i][j]*x[j] for j in range(len(x)))) for i in range(len(x)))

def solve(a, b):
    n=len(b)
    m=[list(row)+[val] for row,val in zip(a,b)]
    for j in range(n):
        k=next((i for i in range(j,n) if m[i][j]),None)
        if k is None: return None
        m[j],m[k]=m[k],m[j]
        div=m[j][j];m[j]=[x/div for x in m[j]]
        for i in range(n):
            if i!=j:
                f=m[i][j];m[i]=[x-f*y for x,y in zip(m[i],m[j])]
    return [row[-1] for row in m]
matrices,vectors,steps=map(group,["matrix.csv","vectors.csv","steps.csv"])
counts=Counter();case_records=[];status=Counter();forward=[]
for c in rows("cases.csv"):
    cid,n=c["id"],int(c["n"]);a=[[F(0) for _ in range(n)] for _ in range(n)]
    for e in matrices[cid]:
        a[int(e["row"])][int(e["col"])]=frac(e["value"])
    v=sorted(vectors[cid],key=lambda v:int(v["index"]))
    assert len(v)==n
    b,x0,x=([frac(w[k]) for w in v] for k in ("b","x_initial","x_final"))
    ri,rf=residual(a,b,x0),residual(a,b,x)
    target=max(frac(c["abs_tol"]),frac(c["rel_tol"])*max(map(abs,b)))
    for value,prefix in ((ri,"initial"),(rf,"final"),(target,"target")):
        check_bracket(value,c[prefix+"_lo"],c[prefix+"_hi"]);counts["exact_brackets"]+=1
    assert rf<=ri
    assert bool(int(c["converged"]))==(rf<=target)
    assert (c["status"]=="0")==bool(int(c["converged"]))
    counts["acceptance_and_monotonicity"]+=3
    assert int(c["iterations"])==sum(int(s["inner_iterations"]) for s in steps[cid])
    assert int(c["evaluations"])==1+sum(int(s["evaluations"]) for s in steps[cid])
    assert len(steps[cid])<=int(c["outer_limit"])
    counts["budget_ledgers"]+=3
    status[c["kind"],"accepted" if c["status"]=="0" else "withheld"]+=1
    if c["legacy_converged"]=="1":
        assert all(w["x_legacy"] for w in v)
        oldr=residual(a,b,[frac(w["x_legacy"]) for w in v])
        counts["legacy_converged"]+=1
        if oldr>target: counts["legacy_false_success"]+=1
    exact=solve(a,b)
    if exact is not None and c["status"]=="0":
        err=max(abs(u-v) for u,v in zip(exact,x))
        scale=max(map(abs,exact))
        forward.append(float(err/max(F(1),scale)))
        counts["independent_exact_solution"]+=1
    case_records.append(c)
assert len(case_records)==130
assert counts["legacy_false_success"]>=5
assert sum(c["converged"]=="1" and c["kind"]=="hidden_triangular" for c in case_records)==4
assert all(c["status"]!="0" for c in case_records if c["kind"] in {"false_zero_scalar","subnormal_reject","overflow_reject","singular_hold"})
assert all(c["status"]=="0" for c in case_records if c["kind"]=="subnormal_equal")
print(dict(counts))
print("status by case class",sorted(status.items()))
print("max accepted scaled forward error (not a certificate):",max(forward))
