"""Offline Dirichlet reaction audit of stationary P1 rectangular heat verification cases."""
from argparse import ArgumentParser
import csv
import json
import math
from pathlib import Path
import tempfile

from verify_heated_plate import A,B,C,Q,expected_axis_power,project
from verify_thermal_project import near,require,solve

def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def cross(x,y):return tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))
def dot(x,y):return math.fsum(a*b for a,b in zip(x,y))

def consistent_load(area, densities):
    """Integrate each P1 test function against a P1 outward flux density."""
    total=math.fsum(densities)
    return tuple(area*(total+value)/12 for value in densities)

def reconstruct(data,faces,source,loads=()):
    """Recover nodal weak reactions; area-weight fixed face contributions at shared nodes.

    Assumes homogeneous volumetric generation, linear tetrahedra, and zero Neumann
    on unlisted faces. Mixed loads are (axis, coordinate, outward_flux, value,
    ambient) or (axis, coordinate, convection, h, ambient). In the first form
    ambient is unused. This is an offline rectangular verification helper.
    """
    pts,cells,temperatures,fluxes=data
    planes=[(axis,coord) for axis,coord,*_ in (*faces,*loads)]
    require(len(planes)==len(set(planes)),"Repeated boundary plane")
    require(len(temperatures)==len(pts) and all(map(math.isfinite,temperatures)),
            "Incomplete or non-finite nodal temperatures")
    external=[[] for _ in loads]
    face_keys=[set() for _ in planes]
    require(len(cells)==len(fluxes) and all(len(c)==4 for c in cells),"Incomplete P1 tetrahedron flux field")
    nodal=[[] for _ in pts]
    byface=[{} for _ in pts]
    direct=[[] for _ in faces]
    sums=[0.]*len(faces)
    for tet,q in zip(cells,fluxes):
        p=[pts[t] for t in tet]
        a,b,c=(sub(z,p[0]) for z in p[1:])
        scaled=[cross(b,c),cross(c,a),cross(a,b)]
        det=dot(a,scaled[0]); vol=abs(det)/6
        require(vol>0 and math.isfinite(vol) and all(map(math.isfinite,q)),"Invalid cell volume or flux")
        # V*grad(lambda_i) are exact cross products /6, including the orientation.
        bases=[tuple(x*math.copysign(1.,det)/6 for x in u) for u in scaled]
        first=tuple(-math.fsum(g[k] for g in bases) for k in range(3))
        for node,g in zip(tet,[first,*bases]):
            nodal[node].append(source*vol/4+dot(q,g))
        for j,(axis,coord) in enumerate(planes):
            ids=[i for i in tet if abs(pts[i][axis]-coord)<2e-10]
            if len(ids)!=3:continue
            u,v,w=[pts[i] for i in ids]
            area=math.hypot(*cross(sub(v,u),sub(w,u)))/2
            key=tuple(sorted(ids))
            require(area>0 and key not in face_keys[j],"Invalid or duplicate boundary triangle")
            face_keys[j].add(key)
            if j<len(faces):
                sums[j]+=area
                direct[j].append(faces[j][2]*q[axis]*area)
                for i in ids:byface[i][j]=byface[i].get(j,0)+area/3
            else:
                k=j-len(faces)
                _,_,kind,value,ambient=loads[k]
                require(kind in ("outward_flux","convection"),"Unsupported mixed boundary")
                rho=[value if kind=="outward_flux" else value*(temperatures[i]-ambient)
                     for i in ids]
                require(all(map(math.isfinite,rho)),"Non-finite mixed boundary flux")
                weights=consistent_load(area,rho)
                external[k].extend(weights)
                for i,weight in zip(ids,weights):
                    nodal[i].append(-weight)
    require(all(face_keys),"A requested boundary plane has no mesh triangles")
    nodal=[math.fsum(a) for a in nodal]
    recovered=[[] for _ in faces];equal=[[] for _ in faces]
    constrained=[v for v,w in zip(nodal,byface) if w]
    free=[v for v,w in zip(nodal,byface) if not w]
    for v,w in zip(nodal,byface):
        total=math.fsum(w.values())
        for j,a in w.items():
            recovered[j].append(v*a/total)
            equal[j].append(v/len(w))
    return dict(face_area=sums,external_out=[math.fsum(z) for z in external],direct=[math.fsum(z) for z in direct],
                weighted=[math.fsum(z) for z in recovered],equal=[math.fsum(z) for z in equal],
                fixed_sum=math.fsum(constrained),free_abs_max=max(map(abs,free),default=0),
                shared_nodes=sum(len(w)>1 for w in byface),
                double_count_total=math.fsum(v*len(w) for v,w in zip(nodal,byface)))

def wall(n):
    return f"""TOXAL_PROJECT 1
project signed-wall-audit
geometry body box {A} {B} {C}
mesh grid body structured_tet {n} {n} {max(2,n//2)}
material solid isotropic 4
study steady steady_heat grid solid
source steady 0
solver steady cg ic0 2000 1e-12 1e-14
boundary steady body xmin temperature 322
boundary steady body xmax temperature 300
end
"""

def evaluate(runner,output):
    rows=[]
    with tempfile.TemporaryDirectory() as d:
        p,v=(Path(d)/"plate.toxal",Path(d)/"plate.vtk")
        for n in (4,8,16,24):
            p.write_text(project(n),encoding="ascii")
            res,data=solve(runner,p,v)
            report=reconstruct(data,((0,0.,-1),(0,A,1),(1,0.,-1),(1,B,1)),Q)
            near(math.fsum(report["weighted"]),res["fixed_out_W"],2e-7,"Area split vs native aggregate")
            near(math.fsum(report["equal"]),res["fixed_out_W"],2e-7,"Equal split vs native aggregate")
            near(report["fixed_sum"],res["fixed_out_W"],2e-7,"Independent fixed reaction")
            near(report["free_abs_max"],0.,1e-7,"Free node residual")
            row={"n":n,"cells":len(data[1]),"shared":report["shared_nodes"],"fixed_native_W":res["fixed_out_W"],
                 "free_max_W":report["free_abs_max"],
                 "double_count_mutant_error_W":report["double_count_total"]-res["fixed_out_W"]}
            for k in ("direct","weighted","equal"):
                row[k+"_x_W"]=math.fsum(report[k][:2])
                row[k+"_y_W"]=math.fsum(report[k][2:])
                row[k+"_xmin_W"],row[k+"_xmax_W"],row[k+"_ymin_W"],row[k+"_ymax_W"]=report[k]
            rows.append(row)
        p.write_text(wall(8),encoding="ascii")
        res,data=solve(runner,p,v)
        control=reconstruct(data,((0,0.,-1),(0,A,1)),0.)
        for observed,want in zip(control["weighted"],(-4*22/A*B*C,4*22/A*B*C)):
            near(observed,want,2e-8,"Signed fixed-temperature wall")
        require(control["shared_nodes"]==0,"Parallel fixed faces share no vertices")
        # Assigning an entire shared-node reaction to each face would overcount.
        require(rows[-1]["shared"]>0 and rows[-1]["double_count_mutant_error_W"]>.01,
                "Double-assignment mutant must fail global energy closure")
    exact=expected_axis_power()
    for axis,want in zip(("x","y"),exact):
        require(abs(rows[-1]["weighted_"+axis+"_W"]-want)<abs(rows[-1]["direct_"+axis+"_W"]-want),
                f"Fine {axis} recovery must improve raw gradient")
        require(abs(rows[-1]["weighted_"+axis+"_W"]-want)<.04*want,f"Fine {axis} reaction partition misses oracle")
    report=dict(reference={"x_W":exact[0],"y_W":exact[1]},rows=rows,wall_control=control)
    if output:
        output.mkdir(exist_ok=True,parents=True)
        (output/"reactions.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")
        with (output/"face_reactions.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    p=ArgumentParser(description=__doc__);p.add_argument("runner",type=Path);p.add_argument("--output",type=Path)
    a=p.parse_args();evaluate(a.runner.resolve(),a.output)
