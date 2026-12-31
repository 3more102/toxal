import csv, pathlib, sys, json, math, fractions
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
D=pathlib.Path(sys.argv[1])
cases=list(csv.DictReader((D/'cases.csv').open()))
points=np.genfromtxt(D/'points.csv',delimiter=',',names=True)
results=[];checks=0;conds={}
for c in cases:
    n=int(c['n']);idx=int(c['id']);a=float(c['advection'])
    p=points[points['id']==idx]
    b=p['b'];x=p['x'];ax=p['ax'];expected=p['expected']
    A=diags([np.full(n-1,-1-a),np.full(n,2+a),np.full(n-1,-1.)],[-1,0,1],format='csr')
    # Separate sparse direct solve of the normalized system and known dyadic field.
    direct=spsolve(A,b)
    assert np.allclose(direct,expected,rtol=0,atol=2e-12)
    assert np.array_equal(A@expected,b)
    assert np.all(np.isfinite(x))
    assert 0<=int(c['iterations'])<=int(c['budget'])
    # True native residual is recomputed using exported binary64 matrix product.
    # Independently evaluate exact dyadic row products to quantify binary64 floor.
    exact=[]
    F=fractions.Fraction
    for i in range(n):
        xx=F.from_float(float(x[i]))
        val=F.from_float(2+a)*xx
        mag=abs((2+a)*float(x[i]))
        if i:val-=F.from_float(1+a)*F.from_float(float(x[i-1]));mag+=abs((1+a)*float(x[i-1]))
        if i+1<n:val-=F.from_float(float(x[i+1]));mag+=abs(float(x[i+1]))
        exact.append(float(F.from_float(float(b[i]))-val))
        assert abs(float(val)-ax[i])<=8*np.finfo(float).eps*max(1,mag)
    rn=math.hypot(*(b-ax));initial=math.hypot(*b);high=math.hypot(*exact)
    assert math.isclose(rn,float(c['reported']),rel_tol=2e-15,abs_tol=1e-300)
    assert math.isclose(initial,float(c['initial']),rel_tol=2e-15,abs_tol=1e-300)
    threshold=float(c['tol'])*float(c['initial'])
    assert bool(int(c['converged']))==(float(c['reported'])<=threshold)
    key=(n,a)
    if key not in conds:conds[key]=float(np.linalg.cond(A.toarray()))
    checks+=3*n+4
    results.append(dict(id=idx,n=n,advection=a,exponent=int(c['exponent']),jacobi=int(c['jacobi']),tol=float(c['tol']),budget=int(c['budget']),converged=int(c['converged']),iterations=int(c['iterations']),native_norm=rn,exact_binary_input_residual=high,threshold=threshold,exact_residual_meets_threshold=int(high<=threshold),field_max_error=float(np.max(np.abs(expected-x))),sparse_reference_max_error=float(np.max(np.abs(direct-x))),condition_2=conds[key]))
with (D/'oracle.csv').open('w') as f:
   w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
print(json.dumps(dict(cases=len(results),checks=checks,converged=sum(r['converged'] for r in results),exact_certified=sum(r['exact_residual_meets_threshold'] and r['converged'] for r in results),max_solution_error=max(r['field_max_error'] for r in results),condition_range=[min(conds.values()),max(conds.values())],stagnation_messages=sum('stagnated' in c['message'] for c in cases)),indent=2))
