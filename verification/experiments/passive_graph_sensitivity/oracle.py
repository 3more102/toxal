import csv,sys
import numpy as np
from scipy.linalg import solve
from fractions import Fraction as F
def ff(v):return F.from_float(float(v))
def rational_solve(a,b):
    n=len(b);a=[row[:]+[q] for row,q in zip(a,b)]
    for k in range(n):
        for i in range(k+1,n):
            f=a[i][k]/a[k][k]
            for j in range(k,n+1):a[i][j]-=f*a[k][j]
    x=[F(0)]*n
    for k in range(n-1,-1,-1):x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,n)))/a[k][k]
    return x
cases=checks=exact_cases=exact_checks=fd_checks=0
mx=ex=fd=identity=pr=ar=0.
def verify(rows):
    global cases,checks,exact_cases,exact_checks,fd_checks,mx,ex,fd,identity,pr,ar
    kind,n,mode,scale,obj,pres,ares,fw,tw,peak=rows[0][1:];n=int(n);scale=float(scale);obj=float(obj)
    a=np.zeros((n,n));q=np.zeros(n);c=np.zeros(n);x=np.zeros(n);y=np.zeros(n);ds=np.zeros(n);dq=np.zeros(n);edges=[];raw_nodes=[];raw_edges=[]
    for z in rows[1:]:
        if z[0]=='node':
            i=int(z[1]);s,source,c[i],x[i],y[i],ds[i],dq[i]=map(float,z[2:]);a[i,i]+=s/scale;q[i]=source/scale;y[i]*=scale;ds[i]*=scale;dq[i]*=scale;raw_nodes.append(z)
        else:
            i,j=int(z[1]),int(z[2]);g,d=map(float,z[3:]);g/=scale;d*=scale
            a[i,i]+=g;a[j,j]+=g;a[i,j]-=g;a[j,i]-=g;edges.append((i,j,g,d));raw_edges.append(z)
    u=solve(a,q,assume_a='pos');v=solve(a,c,assume_a='pos')
    errors=[np.max(abs(x-u)),np.max(abs(y-v)),np.max(abs(ds+u*v)),np.max(abs(dq-v)),abs(obj-c@u)]
    errors.extend(abs(d+(u[i]-u[j])*(v[i]-v[j])) for i,j,g,d in edges)
    mx=max(mx,*errors);assert max(errors)<1e-10
    checks+=4*n+1+len(edges);pr=max(pr,float(pres));ar=max(ar,float(ares))
    # Euler identity under common conductance scaling; source kept fixed.
    sink=a.sum(axis=1)
    defect=abs(obj+sink@ds+sum(g*d for i,j,g,d in edges));identity=max(identity,defect);assert defect<1e-10
    # Independent central differences for one edge and one positive sink.
    for (i,j,g,d) in [edges[len(edges)//2],(0,0,sink[0],ds[0])]:
        z=np.zeros(n);z[i]=1
        if i!=j:z[j]=-1
        h=1e-5*g
        dp=(c@solve(a+h*np.outer(z,z),q,assume_a='pos')-c@solve(a-h*np.outer(z,z),q,assume_a='pos'))/(2*h)
        error=abs(dp-d);fd=max(fd,error);fd_checks+=1;assert error<2e-7
    if n==8:
        aa=[[F(0)]*n for _ in range(n)];qq=[F(0)]*n;cc=[F(0)]*n
        for z in raw_nodes:
            i=int(z[1]);aa[i][i]+=ff(z[2]);qq[i]=ff(z[3]);cc[i]=ff(z[4])
        for z in raw_edges:
            i,j=int(z[1]),int(z[2]);g=ff(z[3]);aa[i][i]+=g;aa[j][j]+=g;aa[i][j]-=g;aa[j][i]-=g
        uu=rational_solve(aa,qq);vv=rational_solve(aa,cc);sf=ff(scale)
        diffs=[]
        for z in raw_nodes:
            i=int(z[1]);diffs.extend([abs(ff(z[5])-uu[i]),abs((ff(z[6])-vv[i])*sf),abs((ff(z[7])+uu[i]*vv[i])*sf),abs((ff(z[8])-vv[i])*sf)])
        for z in raw_edges:
            i,j=int(z[1]),int(z[2]);diffs.append(abs((ff(z[4])+(uu[i]-uu[j])*(vv[i]-vv[j]))*sf))
        diffs.append(abs(ff(rows[0][5])-sum(a*b for a,b in zip(cc,uu))))
        err=max(map(float,diffs));assert err<1e-11;ex=max(ex,err);exact_cases+=1;exact_checks+=len(diffs)
    cases+=1
rows=[]
for row in csv.reader(open(sys.argv[1])):
    if row[0]=='case' and rows:verify(rows);rows=[]
    rows.append(row)
if rows:verify(rows)
assert cases==144 and exact_cases==36
print(f'{cases} native sensitivity cases; {checks} independent dense comparisons max scaled discrepancy {mx:.17g}; {exact_cases} exact rational pairs/{exact_checks} checks max {ex:.17g}; {fd_checks} central differences max {fd:.17g}; Euler defect {identity:.17g}; observed residuals primal {pr:.17g}, adjoint {ar:.17g}')
