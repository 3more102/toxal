"""Independent exact Fraction polynomial expansion, not Bernstein products."""
import csv
import itertools
import math
import sys
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path

out=Path(sys.argv[1])
edges=list(itertools.combinations(range(4),2))
def unit(i):
    return tuple(int(j==i) for j in range(4))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def square_integral(poly, det):
    return sum((c*d*F(math.prod(math.factorial(k) for k in add(p,q)),
                       math.factorial(3+sum(p)+sum(q)))*det
                for p,c in poly.items() for q,d in poly.items()),F(0))
def grad(poly,g,axis):
    res=defaultdict(F)
    for p,c in poly.items():
        for i,n in enumerate(p):
            if n:
                q=list(p);q[i]-=1
                res[tuple(q)]+=c*n*g[i][axis]
    return res
def root(x):
    with localcontext() as ctx:
        ctx.prec=90
        return (Decimal(x.numerator)/Decimal(x.denominator)).sqrt()
def read(x):return F(float(x))
maximum=Decimal(0)
checks=0
with (out/'native.csv').open() as inp,(out/'reference.csv').open('w') as dest:
    writer=csv.writer(dest, lineterminator='\n')
    writer.writerow(['id','expected_l2','expected_semi','expected_h1','max_relative_error'])
    for r in csv.DictReader(inp):
        a,b,c,s,t,u=(read(r[x]) for x in ('a','b','c','s','t','u'))
        # Inverse of upper triangular coordinate transform.
        g=[None,(1/a,-s/(a*b),(s*u-b*t)/(a*b*c)),(F(0),1/b,-u/(b*c)),(F(0),F(0),1/c)]
        g[0]=tuple(-sum(q[i] for q in g[1:]) for i in range(3))
        poly={unit(i):read(r[f'd{i}']) for i in range(4)}
        for i,j in edges:poly[add(unit(i),unit(j))]=4*read(r[f'e{i}{j}'])
        l2=square_integral(poly,a*b*c)
        semi=sum((square_integral(grad(poly,g,axis),a*b*c) for axis in range(3)),F(0))
        ex=[root(l2),root(semi),root(l2+semi)]
        errors=[]
        for name,value in zip(('l2','semi','h1'),ex):
            actual=Decimal.from_float(float(r[name]))
            error=abs(actual-value)/abs(value) if value else abs(actual)
            assert error < Decimal('3e-15'),(r['id'],name,error,actual,value)
            errors.append(error);checks+=1
        maximum=max(maximum,*errors)
        writer.writerow([r['id'],*[str(v) for v in ex],str(max(errors))])
with (out/'convergence.csv').open() as inp:
    for r in csv.DictReader(inp):
        n=int(r['n'])
        l2=root(F(1,30*n**4));semi=root(F(1,3*n**2)); h1=root(F(1,30*n**4)+F(1,3*n**2))
        for name,value in zip(('l2','semi','h1'),(l2,semi,h1)):
            err=abs(Decimal.from_float(float(r[name]))-value)/value
            assert err<Decimal('3e-15'),(n,name,err)
            maximum=max(maximum,err);checks+=1
(out/'summary.txt').write_text(f'128 exact rational skew tetrahedra, five cube meshes, {checks} norm comparisons; max relative error {maximum:.6E}\n')
print((out/'summary.txt').read_text(),end='')
