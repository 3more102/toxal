"""Independent brute-force exact overlap matrix and its two algebraic adjoints."""
import csv,itertools,sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
def F(x):return Fraction.from_float(float(x))
def rows(p):
    with p.open(newline="") as h:return list(csv.DictReader(h))
def prod(seq):
    x=Fraction(1)
    for y in seq:x*=y
    return x
def cells(a):return [tuple((a[j][i],a[j][i+1]) for j,i in enumerate((x,y,z))) for z,y,x in itertools.product(range(len(a[2])-1),range(len(a[1])-1),range(len(a[0])-1))]
def vol(a):return prod(u-l for l,u in a)
def overlap(a,b):return prod(max(Fraction(0),min(u,v)-max(l,k)) for (l,u),(k,v) in zip(a,b))
def error(actual,exact,scale):return float(abs(actual-exact)/max(Fraction(1),scale))
def main(out):
    geo=defaultdict(lambda:defaultdict(list));src=defaultdict(list);dst=defaultdict(list)
    for r in rows(out/"faces.csv"):geo[int(r["case"]),int(r["grid"])][int(r["axis"])].append(F(r["coord"]))
    for r in rows(out/"source.csv"):src[int(r["case"])].append(r)
    for r in rows(out/"destination.csv"):dst[int(r["case"])].append(r)
    nsrc=ndst=terms=0;mf=mt=ma=mm=md=0.;ind=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);sc,dc=cells(geo[i,1]),cells(geo[i,0]);s,d=src[i],dst[i]
        c=[F(a["capacity"]) for a in s];u=[F(a["input"]) for a in s];v=[F(a["probe"]) for a in d]
        sm=[vol(a)*c[j] for j,a in enumerate(sc)]
        w=[[overlap(a,b)*c[j] for j,b in enumerate(sc)] for a in dc]
        dm=[sum(row) for row in w]
        assert all(sum(row[j] for row in w)==sm[j] for j in range(len(sm)))
        assert sum(sm)==sum(dm)
        count=sum(sum(x>0 for x in row) for row in w);assert count==int(r["terms"])
        p=[sum(x*a for x,a in zip(row,u))/m for row,m in zip(w,dm)]
        t=[sum(row[j]*v[k]/dm[k] for k,row in enumerate(w)) for j in range(len(sm))]
        a=[sum(row[j]*v[k] for k,row in enumerate(w))/sm[j] for j in range(len(sm))]
        assert sum(x*y for x,y in zip(p,v))==sum(x*y for x,y in zip(u,t))
        assert sum(x*y*z for x,y,z in zip(p,v,dm))==sum(x*y*z for x,y,z in zip(u,a,sm))
        pv=[F(z["forward"]) for z in d];tv=[F(z["transpose"]) for z in s];av=[F(z["weighted_adjoint"]) for z in s]
        ef=max(error(x,y,max(abs(z) for z in u)) for x,y in zip(pv,p))
        et=max(error(x,y,max(abs(z) for z in t)) for x,y in zip(tv,t))
        ea=max(error(x,y,max(abs(z) for z in v)) for x,y in zip(av,a))
        em=max([error(Fraction(z["mass"]),y,abs(y))for z,y in zip(s,sm)]+[error(Fraction(z["mass"]),y,abs(y))for z,y in zip(d,dm)])
        lhs=sum(x*y for x,y in zip(pv,v));rhs=sum(x*y for x,y in zip(u,tv))
        wl=sum(x*y*z for x,y,z in zip(pv,v,dm));wr=sum(x*y*z for x,y,z in zip(u,av,sm))
        ed=max(error(lhs,rhs,sum(abs(x*y) for x,y in zip(pv,v))),
               error(wl,wr,sum(abs(x*y*z) for x,y,z in zip(pv,v,dm))))
        assert max(ef,et,ea,em,ed)<3e-14,(i,ef,et,ea,em,ed)
        assert float(r["column_mass_defect"])<3e-14
        mf=max(mf,ef);mt=max(mt,et);ma=max(ma,ea);mm=max(mm,em);md=max(md,ed)
        nsrc+=len(sc);ndst+=len(dc);terms+=count
        ind.append((i,len(sc),len(dc),count,ef,et,ea,em,ed))
    with (out/"independent.csv").open("w",newline="") as h:
        w=csv.writer(h,lineterminator="\n");w.writerow("case source_cells destination_cells overlaps forward_error transpose_error weighted_adjoint_error mass_error duality_defect".split());w.writerows(ind)
    print("exact rational cases",len(ind),"source/destination cells",nsrc,ndst,"nonzero overlaps",terms,
          "max forward/transpose/adjoint/mass/duality",mf,mt,ma,mm,md)
if __name__=="__main__":main(Path(sys.argv[1]))
