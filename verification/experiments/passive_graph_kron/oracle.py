import csv,sys
import numpy as np
from scipy.linalg import solve
cases=nodes=matrix_entries=sources=0
mx=mr=ms=mq=mb=0.
def verify(rows):
    global cases,nodes,matrix_entries,sources,mx,mr,ms,mq,mb
    kind,n,k,scale,work,peak=rows[0][1:]
    n,k,scale=int(n),int(k),float(scale)
    a=np.zeros((n,n));q=np.zeros(n);x=np.zeros(n);r=np.zeros((k,k));b=np.zeros(k);keep=np.zeros(k,dtype=int)
    for z in rows[1:]:
        tag,i,j,*data=z;i=int(i)
        if tag=='node':
            a[i,i]+=float(j)/scale;q[i]=float(data[0])/scale;x[i]=float(data[1])
        elif tag=='retained':
            keep[i]=int(j);r[i,i]+=float(data[0])/scale;b[i]=float(data[1])/scale
        else:
            j=int(j);g=float(data[0])/scale;assert g>0
            mat=a if tag=='edge' else r
            mat[i,i]+=g;mat[j,j]+=g;mat[i,j]-=g;mat[j,i]-=g
    exact=solve(a,q,assume_a='pos');err=np.max(np.abs(x-exact));res=np.max(np.abs(a@x-q))
    bal=abs(np.sum(a@x)-np.sum(q));mx=max(mx,err);mr=max(mr,res);mb=max(mb,bal)
    assert err<1e-10 and res<1e-11 and bal<1e-10
    if k:
        elim=np.setdiff1d(np.arange(n),keep)
        ae=a[np.ix_(elim,elim)];ak=a[np.ix_(keep,elim)]
        rr=a[np.ix_(keep,keep)]-ak@solve(ae,ak.T,assume_a='pos')
        bb=q[keep]-ak@solve(ae,q[elim],assume_a='pos')
        se=np.max(abs(rr-r));qe=np.max(abs(bb-b));ms=max(ms,se);mq=max(mq,qe)
        assert se<1e-10 and qe<1e-10
    cases+=1;nodes+=n;matrix_entries+=k*k;sources+=k
rows=[]
for row in csv.reader(open(sys.argv[1])):
    if row[0]=='case' and rows:verify(rows);rows=[]
    rows.append(row)
if rows:verify(rows)
assert cases==192
print(f'{cases} independent SPD full solves, {nodes} reconstructed nodes; {matrix_entries} Schur entries, {sources} reduced sources; max field abs={mx:.17g}, residual={mr:.17g}, Schur={ms:.17g}, source={mq:.17g}, balance={mb:.17g}')
