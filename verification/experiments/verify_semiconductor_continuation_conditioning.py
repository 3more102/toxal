"""Condition numbers of the final unscaled discrete equilibrium Jacobian.
These are numerical sensitivity diagnostics, not nonlinear convergence
guarantees or physical device stability measurements."""
import csv, pathlib, sys,json
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
d=pathlib.Path(sys.argv[1]);cases=np.genfromtxt(d/'cases.csv',delimiter=',',names=True);nodes=np.genfromtxt(d/'nodes.csv',delimiter=',',names=True)
out=[]
for c in cases:
    n=nodes[nodes['id']==c['id']]
    u=n['last_V'][1:-1]/c['vt'];gamma=(c['ld']/(c['length']/c['n']))**2
    diagonal=2*gamma+np.cosh(u);off=np.full(len(u)-1,-gamma)
    smallest=float(eigvalsh_tridiagonal(diagonal,off,select='i',select_range=(0,0))[0])
    largest=float(eigvalsh_tridiagonal(diagonal,off,select='i',select_range=(len(u)-1,len(u)-1))[0])
    assert 0<smallest<=largest
    out.append(dict(id=int(c['id']),jacobian_min_eigenvalue=smallest,jacobian_max_eigenvalue=largest,unscaled_condition_2=largest/smallest))
with (d/'conditioning.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
print(json.dumps(dict(cases=len(out),minimum=min(x['unscaled_condition_2'] for x in out),maximum=max(x['unscaled_condition_2'] for x in out)),indent=2))
