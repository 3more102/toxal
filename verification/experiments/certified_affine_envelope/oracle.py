"""Exact rational real envelope integral and independent interval containment audit."""
import csv,itertools,sys
from fractions import Fraction as Q
from collections import defaultdict
from pathlib import Path
def F(x):return Q.from_float(float(x))
def rows(p):
    with p.open(newline="") as h:return list(csv.DictReader(h))
def exact(lines):
    l=[(sgn*a,sgn*(b-a))for a,b in lines for sgn in (1,-1)]
    knots={Q(0),Q(1)}
    for (a,u),(b,v) in itertools.combinations(l,2):
        if u!=v:
            t=(b-a)/(u-v)
            if 0<t<1:knots.add(t)
    knots=sorted(knots);vals=[max(a+u*t for a,u in l)for t in knots]
    return sum((b-a)*(u+v)/2 for a,b,u,v in zip(knots,knots[1:],vals,vals[1:]))
def main(out):
    lines=defaultdict(list)
    for r in rows(out/"lines.csv"):lines[int(r["case"])].append((F(r["left"]),F(r["right"])))
    references={i:exact(v) for i,v in lines.items()}
    counts=defaultdict(int);results=[];pairs=0;maxwidth=0.;tolcount=0;improved=0;group=defaultdict(list)
    for r in rows(out/"results.csv"):
        i=int(r["case"]);v=lines[i];bound=references[i];scale=max(abs(x) for pair in v for x in pair);status=int(r["status"]);counts[status]+=1
        assert status in (0,1,2),(i,status)
        if status==2:
            assert F(r["lower"])==0 and F(r["upper"])==0
            results.append((i,int(r["budget"]),status,"withheld","withheld"));continue
        l,u=F(r["lower"]),F(r["upper"]);assert 0<=l<=bound<=u<=scale,(i,status,l,bound,u)
        assert int(r["leaves"])<=int(r["budget"])
        width=u-l;tolerance=F(r["absolute_tol"])+F(r["relative_tol"])*scale
        if status==0:
            assert width<=tolerance,(i,width,tolerance);tolcount+=1
        relative=float(width/scale) if scale else 0.
        maxwidth=max(maxwidth,relative);group[i].append((int(r["budget"]),width))
        results.append((i,int(r["budget"]),status,relative,int(r["linear_leaves"])))
    for i,g in group.items():
        if len(g)==4 and g[-1][1]<g[0][1]:improved+=1
    pairs=sum(len(v)*(2*len(v)-1)for v in lines.values())
    with (out/"independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case budget status relative_enclosure_width proven_linear_leaves".split());w.writerows(results)
    print("exact references",len(references),"pair candidates",pairs,"budget cases",len(results),"statuses",dict(counts),"successful exact tolerance checks",tolcount,"improved cases",improved,"max relative width",maxwidth)
if __name__=="__main__":main(Path(sys.argv[1]))
