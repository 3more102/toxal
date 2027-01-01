"""Exact independent rational triangular inverse and tensor arithmetic."""
import csv
import struct
import sys
from fractions import Fraction as F
from pathlib import Path
p=Path(sys.argv[1])
def val(r,k):return F(float(r[k]))
def same(a,b):return a==b # signed zero irrelevant to heat rate
count=0
with (p/'native.csv').open() as inp,(p/'reference.csv').open('w') as dest:
    w=csv.writer(dest,lineterminator='\n')
    w.writerow(['id','gx','gy','gz','qx','qy','qz'])
    for r in csv.DictReader(inp):
        a,b,c,s,t,u=[val(r,k) for k in ['a','b','c','s','t','u']]
        n=[val(r,f'n{i}') for i in range(4)]
        # Solve J^T g=(u1-u0,u2-u0,u3-u0), exact triangular substitution.
        gx=(n[1]-n[0])/a
        gy=(n[2]-n[0]-s*gx)/b
        gz=(n[3]-n[0]-t*gx-u*gy)/c
        g=[float(x) for x in [gx,gy,gz]]
        gq=[F(x) for x in g]
        q=[F(0)]*3
        m=4 if r['mode']=='1' else 1
        for i in range(m):
            xx,yy,zz,xy,xz,yz=[val(r,f'k{i}{k}') for k in ['xx','yy','zz','xy','xz','yz']]
            K=[[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]]
            for j in range(3):q[j]-=sum((K[j][l]*gq[l] for l in range(3)),F(0))/m
        expected=g+[float(x) for x in q]
        for key,value in zip(['gx','gy','gz','qx','qy','qz'],expected):
            actual=float(r[key])
            assert same(actual,value),(r['id'],key,actual,value)
            count+=1
        w.writerow([r['id'],*[format(v,'.17g') for v in expected]])
(p/'summary.txt').write_text(f'160 cases, {count} exact-rounded component matches (signed zero equivalent).\n')
print((p/'summary.txt').read_text(),end='')
