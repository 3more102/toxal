"""Independent brute-force exact rational intersection of all source/destination cells."""
import csv
import itertools
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
def F(v):return Fraction.from_float(float(v))
def rows(path):
    with path.open(newline="") as h:return list(csv.DictReader(h))
def cell_list(f):
    # x fastest, matching documented file indexing; independent brute-force geometry.
    return [tuple((f[a][i],f[a][i+1]) for a,i in enumerate((x,y,z)))
            for z,y,x in itertools.product(range(len(f[2])-1),range(len(f[1])-1),range(len(f[0])-1))]
def prod(x):
    r=Fraction(1)
    for y in x:r*=y
    return r
def volume(a):return prod(u-l for l,u in a)
def ov(a,b):return prod(max(Fraction(0),min(u,v)-max(l,k)) for (l,u),(k,v) in zip(a,b))
def rel(a,b):return float(abs(a-b)/abs(b)) if b else float(abs(a-b))
def main(out):
    geo=defaultdict(lambda:defaultdict(list));src=defaultdict(list);dst=defaultdict(list)
    for r in rows(out/"faces.csv"):geo[(int(r["case"]),int(r["grid"]))][int(r["axis"])].append(F(r["coordinate"]))
    for r in rows(out/"source.csv"):src[int(r["case"])].append((F(r["capacity"]),F(r["temperature"])))
    for r in rows(out/"destination.csv"):dst[int(r["case"])].append((F(r["capacity"]),F(r["temperature"]),F(r["baseline_temperature"])))
    maxc=maxt=maxe=maxmass=maxglobalenergy=0.;maxold=0.;maxnew=0.;checks=0;withheld=0;terms=0;better=0;lines=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);status=int(r["status"])
        sc=cell_list(geo[i,1]);dc=cell_list(geo[i,0])
        assert len(sc)==len(src[i])==int(r["source_cells"])
        assert len(dc)==int(r["destination_cells"])
        m0=sum(volume(a)*c for a,(c,t) in zip(sc,src[i]));e0=sum(volume(a)*c*t for a,(c,t) in zip(sc,src[i]))
        if status!=0:
            assert i in (98,99) and not dst[i],(i,status)
            withheld+=1;continue
        assert len(dst[i])==len(dc)
        m1=e1=old=Fraction(0);casec=caset=casee=0.;nterm=0
        for a,(cr,tr,baseline) in zip(dc,dst[i]):
            ws=[ov(a,b) for b in sc];nterm+=sum(w>0 for w in ws)
            assert sum(ws)==volume(a)
            mass=sum(w*c for w,(c,t) in zip(ws,src[i]));energy=sum(w*c*t for w,(c,t) in zip(ws,src[i]))
            ctrue=mass/volume(a);ttrue=energy/mass
            ce,te,ee=rel(cr,ctrue),rel(tr,ttrue),rel(cr*tr*volume(a),energy)
            assert max(ce,te,ee)<5e-15,(i,ce,te,ee)
            casec=max(casec,ce);caset=max(caset,te);casee=max(casee,ee)
            m1+=cr*volume(a);e1+=cr*tr*volume(a);old+=cr*baseline*volume(a)
            checks+=1
        assert nterm==int(r["terms"]),(i,nterm,r["terms"])
        terms+=nterm
        mc,ec,eb=rel(m1,m0),rel(e1,e0),rel(old,e0)
        assert max(mc,ec)<5e-15
        assert abs(float(r["capacity_defect"])-mc)<5e-15 and abs(float(r["energy_defect"])-ec)<5e-15
        assert abs(float(r["max_local_energy_defect"])-casee)<5e-15
        if eb>ec+1e-13:better+=1
        if i==0:assert eb>0.28 and ec==0
        maxc=max(maxc,casec);maxt=max(maxt,caset);maxe=max(maxe,casee)
        maxmass=max(maxmass,mc);maxglobalenergy=max(maxglobalenergy,ec);maxold=max(maxold,eb);maxnew=max(maxnew,ec)
        lines.append((i,len(dc),nterm,casec,caset,casee,mc,ec,eb))
    assert checks>1000 and 1<=withheld<=2
    with (out/"independent.csv").open("w",newline="") as h:
        w=csv.writer(h,lineterminator="\n");w.writerow("case cells overlap_terms max_capacity_error max_temperature_error max_local_energy_error global_capacity_error global_energy_error old_average_global_energy_error".split());w.writerows(lines)
    print("exact rational cases",len(lines),"withheld",withheld,"cell comparisons",checks,"overlap terms",terms,
          "max capacity/local temperature/local energy",maxc,maxt,maxe,"global capacity/energy",maxmass,maxglobalenergy,
          "unweighted temperature baseline max energy error",maxold,"weighted improved cases",better)
if __name__=="__main__":main(Path(sys.argv[1]))
