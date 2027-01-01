"""Exact rational active-mask enumeration: independent of native root/secant strategy."""
import csv,itertools,sys
from fractions import Fraction as Q
from collections import defaultdict,Counter
from pathlib import Path
def F(x):return Q.from_float(float(x))
def rows(p):
    with p.open(newline="")as h:return list(csv.DictReader(h))
def linear(a,b):
    n=len(b);a=[row[:] + [z] for row,z in zip(a,b)]
    for i in range(n):
        k=next((j for j in range(i,n)if a[j][i]),None)
        if k is None:return None
        a[i],a[k]=a[k],a[i];v=a[i][i];a[i]=[q/v for q in a[i]]
        for j in range(n):
            if i!=j:
                v=a[j][i]
                if v:a[j]=[x-v*y for x,y in zip(a[j],a[i])]
    return [row[-1]for row in a]
def root(s,h,t,q,e):
    n=len(q);sol=set();attempts=0
    for mask in itertools.product((0,1),repeat=n):
        a=[[Q(0)for _ in range(n)]for _ in range(n)];b=q[:]
        for j in range(n):
            a[j][j]=s[j]+h[j]*mask[j];b[j]+=h[j]*t[j]*mask[j]
        for i,j,g in e:
            a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
        x=linear(a,b);attempts+=1
        if x is None:continue
        if all(x[j]>=t[j]if mask[j] else x[j]<=t[j]for j in range(n)):sol.add(tuple(x))
    assert len(sol)==1,(sol,s,h,q)
    return next(iter(sol)),attempts
def main(out):
    ns=defaultdict(list);es=defaultdict(list);bs=defaultdict(list)
    for r in rows(out/"nodes.csv"):ns[int(r["case"])].append(r)
    for r in rows(out/"edges.csv"):es[int(r["case"])].append(r)
    for r in rows(out/"bounds.csv"):bs[int(r["case"])].append(r)
    stats=Counter();comparisons=secants=attempts=0;improved=fields_improved=0;maxreduce=0.;lines=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);status=int(r["status"]);stats[status]+=1;s=[F(x["baseline"])for x in ns[i]];h=[F(x["activated"])for x in ns[i]];t=[F(x["threshold"])for x in ns[i]]
        a=[F(x["source_before"])for x in ns[i]];b=[F(x["source_after"])for x in ns[i]]
        e=[(int(x["a"]),int(x["b"]),F(x["conductance"]))for x in es[i]]
        x,m=root(s,h,t,a,e);y,k=root(s,h,t,b,e);attempts+=m+k
        if status not in (0,1):
            assert not bs[i];lines.append((i,status,0,0,0));continue
        assert len(bs[i])==len(x);max_reduction=0.;im=False
        for j,z in enumerate(bs[i]):
            exact=y[j]-x[j];l,u=F(z["lower"]),F(z["upper"]);dl,du=F(z["direct_lower"]),F(z["direct_upper"])
            assert dl<=l<=exact<=u<=du,(i,j,l,exact,u)
            comparisons+=1
            if status==0 and exact:
                alpha=(max(Q(0),y[j]-t[j])-max(Q(0),x[j]-t[j]))/exact
                diag=s[j]+h[j]*alpha
                assert F(z["secant_lower"])<=diag<=F(z["secant_upper"]),(i,j,diag)
                secants+=1
            if du-dl:
                reduction=float(1-(u-l)/(du-dl));max_reduction=max(max_reduction,reduction)
                if reduction>0:im=True;fields_improved+=1
        if im:improved+=1
        maxreduce=max(maxreduce,max_reduction)
        lines.append((i,status,len(x),int(r["comparison_solves"]),max_reduction))
    with (out/"independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case status exact_difference_fields comparison_solves max_relative_width_reduction".split());w.writerows(lines)
    print("exact rational cases",len(lines),"active masks solved",attempts,"statuses",dict(stats),
          "difference comparisons",comparisons,"secant coefficient checks",secants,"cases tightened",improved,
          "fields tightened",fields_improved,"maximum relative reduction",maxreduce)
if __name__=="__main__":main(Path(sys.argv[1]))
