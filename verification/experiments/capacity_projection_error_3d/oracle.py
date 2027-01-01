"""Independent exact rational geometric intersections and projection identities."""
import csv,itertools,sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
def f(x):return Fraction.from_float(float(x))
def rows(path):
    with path.open(newline="") as h:return list(csv.DictReader(h))
def cells(a):
    return [tuple((a[k][i],a[k][i+1]) for k,i in enumerate((x,y,z)))
            for z,y,x in itertools.product(range(len(a[2])-1),range(len(a[1])-1),range(len(a[0])-1))]
def prod(seq):
    z=Fraction(1)
    for x in seq:z*=x
    return z
def overlap(a,b):return prod(max(Fraction(0),min(u,v)-max(l,k)) for (l,u),(k,v) in zip(a,b))
def vol(a):return prod(u-l for l,u in a)
def rel(y,x):return float(abs(y-x)/abs(x)) if x else float(abs(y-x))
def main(out):
    geo=defaultdict(lambda:defaultdict(list));src=defaultdict(list);dst=defaultdict(list)
    for r in rows(out/"faces.csv"):geo[int(r["case"]),int(r["grid"])][int(r["axis"])].append(f(r["coordinate"]))
    for r in rows(out/"source.csv"):src[int(r["case"])].append((f(r["capacity"]),f(r["field"])))
    for r in rows(out/"destination.csv"):dst[int(r["case"])].append(r)
    maxmean=maxloss=maxglobal=maxideal=maxrounded=0.;count=terms=0;output=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);assert int(r["status"])==0
        sc,dc=cells(geo[i,1]),cells(geo[i,0]);p=s=d=pi=Fraction(0);nterms=0;cm=cl=0.
        for a,rr in zip(dc,dst[i]):
            weights=[overlap(a,b)*c for b,(c,u) in zip(sc,src[i])]
            assert sum(overlap(a,b) for b in sc)==vol(a)
            nterms+=sum(w>0 for w in weights);mass=sum(weights)
            u=[v for c,v in src[i]];mu=sum(w*x for w,x in zip(weights,u))/mass
            v=f(rr["trial"]);rounded=f(rr["projected"])
            pp=sum(w*(x-rounded)**2 for w,x in zip(weights,u))
            ss=mass*(rounded-v)**2
            dd=sum(w*(x-v)**2 for w,x in zip(weights,u))
            ideal=sum(w*(x-mu)**2 for w,x in zip(weights,u))
            assert dd==ideal+mass*(v-mu)**2
            assert pp==ideal+mass*(rounded-mu)**2
            # Native diagnostics around the actually returned binary64 mean,
            # not the ideal rational mean that cannot always be represented.
            err=max(rel(Fraction(rr["projection_loss"]),pp),rel(Fraction(rr["mismatch"]),ss),rel(Fraction(rr["direct"]),dd))
            assert err<1e-14,(i,err)
            cm=max(cm,float(abs(rounded-mu)/max(Fraction(1),max(abs(x) for x in u))))
            cl=max(cl,err);p+=pp;s+=ss;d+=dd;pi+=ideal;count+=1
        assert nterms==int(r["terms"])
        terms+=nterms
        globalerr=max(rel(Fraction(r["projection_loss"]),p),rel(Fraction(r["mismatch"]),s),rel(Fraction(r["direct"]),d))
        assert globalerr<1e-14
        roundeddef=abs(d-p-s)/max(d,p+s) if max(d,p+s) else Fraction(0)
        assert abs(float(r["identity_defect"])-float(roundeddef))<1e-14
        if i==1:assert p==pi==d==1
        if i==2:assert cm<1e-35
        if i==3:assert roundeddef==Fraction(2,3),roundeddef
        # Large rounded defect is not hidden: it is a legitimate loss of
        # representability of a halfway mean, not physical error.
        maxmean=max(maxmean,cm);maxloss=max(maxloss,cl);maxglobal=max(maxglobal,globalerr)
        maxideal=max(maxideal,float((p-pi)/max(Fraction(1),p)))
        maxrounded=max(maxrounded,float(roundeddef))
        output.append((i,len(dc),nterms,cm,cl,globalerr,float(roundeddef)))
    assert count>1000
    with (out/"independent.csv").open("w",newline="") as h:
        w=csv.writer(h,lineterminator="\n");w.writerow("case destination_cells overlap_terms normalized_mean_error max_local_diagnostic_error max_global_diagnostic_error exact_rounded_identity_defect".split());w.writerows(output)
    print("exact rational cases",len(output),"cells",count,"overlaps",terms,"max normalized mean error",maxmean,
          "local/global diagnostic error",maxloss,maxglobal,"maximum rounded identity defect",maxrounded,"max normalized projection excess",maxideal)
if __name__=="__main__":main(Path(sys.argv[1]))
