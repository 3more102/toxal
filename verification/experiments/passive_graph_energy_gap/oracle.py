"""Independent exact rational Fenchel conjugates and active-set primal minima."""
import csv,itertools,sys
from fractions import Fraction as Q
from collections import defaultdict,Counter
from pathlib import Path
def F(x):return Q.from_float(float(x))
def rows(p):
    with p.open(newline="")as h:return list(csv.DictReader(h))
def phi(s,h,t,q,x,edges):
    return sum(g*(x[a]-x[b])**2/2 for a,b,g,p in edges)+sum(a*v*v/2+b*max(0,v-c)**2/2-d*v for a,b,c,d,v in zip(s,h,t,q,x))
def linear(a,b):
    n=len(b);a=[r[:]+[z] for r,z in zip(a,b)]
    for i in range(n):
        k=next((j for j in range(i,n)if a[j][i]),None)
        if k is None:return None
        a[i],a[k]=a[k],a[i];v=a[i][i];a[i]=[u/v for u in a[i]]
        for j in range(n):
            if i!=j:
                v=a[j][i]
                if v:a[j]=[x-v*y for x,y in zip(a[j],a[i])]
    return [r[-1]for r in a]
def minimum(s,h,t,q,e):
    n=len(q);active=set();count=0
    for mask in itertools.product((0,1),repeat=n):
        A=[[Q(0)for _ in range(n)]for _ in range(n)];b=q[:]
        for j in range(n):
            A[j][j]=s[j]+h[j]*mask[j];b[j]+=h[j]*t[j]*mask[j]
        for a,c,g,p in e:
            A[a][a]+=g;A[c][c]+=g;A[a][c]-=g;A[c][a]-=g
        x=linear(A,b);count+=1
        if x is not None and all(v>=t[j] if mask[j] else v<=t[j] for j,v in enumerate(x)):active.add(tuple(x))
    assert len(active)==1
    return phi(s,h,t,q,next(iter(active)),e),count
def main(out):
    ns=defaultdict(list);es=defaultdict(list)
    for r in rows(out/"nodes.csv"):ns[int(r["case"])].append(r)
    for r in rows(out/"edges.csv"):es[int(r["case"])].append(r)
    stats=Counter();nodechecks=edgechecks=dualchecks=minchecks=maskchecks=feasible_withheld=domain_invalid=exact_zero=0
    maxratio=0.;maxzero=0.;output=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);status=int(r["status"]);stats[status]+=1
        s=[F(x["baseline"])for x in ns[i]];h=[F(x["activated"])for x in ns[i]];t=[F(x["threshold"])for x in ns[i]]
        q=[F(x["source"])for x in ns[i]];x=[F(x["field"])for x in ns[i]]
        edges=[(int(z["a"]),int(z["b"]),F(z["conductance"]),F(z["flux"]))for z in es[i]]
        y=q[:];domain=True
        for a,b,g,p in edges:
            if not g and p:domain=False
            y[a]-=p;y[b]+=p
        for a,b,v in zip(s,h,y):
            if not a and ((not b and v)or(b and v<0)):domain=False
        if not domain:
            domain_invalid+=1;assert status!=0,(i,status);output.append((i,status,0,0,0));continue
        if status!=0:
            feasible_withheld+=1;output.append((i,status,0,0,0));continue
        edge_gap=[];node_gap=[];conjugates=[]
        for a,b,g,p in edges:
            d=x[a]-x[b];edge_gap.append((g*d-p)**2/(2*g)if g else Q(0))
        for a,b,c,v,w in zip(s,h,t,y,x):
            if not a and not b:conj=Q(0)
            else:
                if a and v<=a*c:ymin=v/a
                else:ymin=(v+b*c)/(a+b)
                conj=v*ymin-a*ymin*ymin/2-b*max(0,ymin-c)**2/2
            f=a*w*w/2+b*max(0,w-c)**2/2
            node_gap.append(f+conj-v*w);conjugates.append(conj)
        exact=sum(edge_gap)+sum(node_gap);primal=phi(s,h,t,q,x,edges)
        dual=-sum(p*p/(2*g)for a,b,g,p in edges if g)-sum(conjugates)
        assert exact==primal-dual and exact>=0
        upper=F(r["gap_upper"]);assert upper>=exact,(i,upper,exact)
        for j,z in enumerate(ns[i]):
            assert F(z["dual_lower"])<=y[j]<=F(z["dual_upper"])
            assert F(z["node_upper"])>=node_gap[j]>=0;nodechecks+=1;dualchecks+=1
        for j,z in enumerate(es[i]):
            assert F(z["edge_upper"])>=edge_gap[j]>=0;edgechecks+=1
        if all(a>0 for a in s):
            opt,m=minimum(s,h,t,q,edges);maskchecks+=m;minchecks+=1
            assert 0<=primal-opt<=exact<=upper
        if exact:
            ratio=float(upper/exact);maxratio=max(maxratio,ratio)
        else:
            exact_zero+=1;maxzero=max(maxzero,float(upper));ratio=0.
        output.append((i,status,float(exact),float(upper),ratio))
    with (out/"independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case status exact_fenchel_gap certified_upper upper_exact_ratio".split());w.writerows(output)
    print("exact rational cases",len(output),"statuses",dict(stats),"node checks",nodechecks,"edge checks",edgechecks,"dual checks",dualchecks,
          "independent grounded primal minima",minchecks,"active masks",maskchecks,"actual dual invalid",domain_invalid,
          "feasible dual withheld",feasible_withheld,"exact-zero gaps",exact_zero,"max zero-gap upper",maxzero,"max upper/exact",maxratio)
if __name__=="__main__":main(Path(sys.argv[1]))
