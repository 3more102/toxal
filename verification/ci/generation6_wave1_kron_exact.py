"""Independent rational repro for n=8 cases. Parse original binary64 inputs exactly."""
from fractions import Fraction as F
import csv,sys
def f(x):return F.from_float(float(x))
def solve(a,b):
    n=len(b);a=[row[:] + [q] for row,q in zip(a,b)]
    for k in range(n):
        p=a[k][k]
        for i in range(k+1,n):
            z=a[i][k]/p
            for j in range(k,n+1):a[i][j]-=z*a[k][j]
    x=[F(0)]*n
    for k in range(n-1,-1,-1):x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,n)))/a[k][k]
    return x
cases=checks=0;mx=F(0)
def verify(rows):
    global cases,checks,mx
    n=int(rows[0][2])
    if n!=8:return
    a=[[F(0)]*n for _ in range(n)];q=[F(0)]*n;x=[F(0)]*n
    for row in rows[1:]:
        if row[0]=='node':
            i=int(row[1]);a[i][i]+=f(row[2]);q[i]=f(row[3]);x[i]=f(row[4])
        elif row[0]=='edge':
            i,j=int(row[1]),int(row[2]);g=f(row[3]);a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
    y=solve(a,q)
    for t,z in zip(y,x):
        error=abs(t-z);assert error<F(1,10**12);mx=max(mx,error);checks+=1
    cases+=1
rows=[]
for row in csv.reader(open(sys.argv[1])):
    if row[0]=='case' and rows:verify(rows);rows=[]
    rows.append(row)
if rows:verify(rows)
assert cases==48 and checks==384
print(f'{cases} independent exact rational full solves, {checks} field checks, maximum discrepancy {float(mx):.17g}')
