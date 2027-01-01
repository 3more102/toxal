"""Native mesh quality checks against an independent exact-coordinate oracle.

Oriented face normals and their cross products use Fraction from the actual
binary64 coordinates; atan2 is evaluated only after a scale-safe conversion.
This reference does not use the candidate determinant/shared-edge identity.
"""
import argparse
import csv
from fractions import Fraction as F
from itertools import combinations
import math
from pathlib import Path
import re
import subprocess
import tempfile


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def exact_quality(points, tetrahedra):
    p={i:tuple(F(v) for v in xyz) for i,xyz in points.items()}
    min_angle=math.pi
    min_ratio=1.0
    volume=F(0)
    for tet in tetrahedra:
        q=[p[i] for i in tet]
        edges=[sub(q[j],q[i]) for i,j in combinations(range(4),2)]
        det=dot(sub(q[1],q[0]),cross(sub(q[2],q[0]),sub(q[3],q[0])))
        require(det != 0,"degenerate reference tetrahedron")
        volume+=abs(det)/6
        scale=max(abs(x) for e in edges for x in e)
        d=float(abs(det)/scale**3)
        l2=sum(float(dot(e,e)/scale**2) for e in edges)
        ratio=12*(d/2)**(2/3)/l2
        min_ratio=min(min_ratio,ratio)
        normals=[]
        for i in range(4):
            a,b,c=[q[j] for j in range(4) if j!=i]
            normal=cross(sub(b,a),sub(c,a))
            if dot(normal,sub(q[i],a))>0: normal=tuple(-v for v in normal)
            normals.append(normal)
        for n1,n2 in combinations(normals,2):
            s=cross(n1,n2)
            c=-dot(n1,n2)
            scale=max(abs(c),*(abs(v) for v in s))
            sine=math.hypot(*(float(v/scale) for v in s))
            cosine=float(c/scale)
            min_angle=min(min_angle,math.atan2(sine,cosine))
    return float(volume),min_ratio,math.degrees(min_angle)


def msh_records(path):
    lines=path.read_text(encoding="ascii").splitlines()
    ver=lines[1].split()[0]
    a=lines.index("$Nodes");b=lines.index("$EndNodes")
    c=lines.index("$Elements");d=lines.index("$EndElements")
    if ver=="2.2":
        points={}
        for row in lines[a+2:b]:
            vals=row.split(); points[int(vals[0])]=tuple(float(x) for x in vals[1:])
        tetrahedra=[]
        for row in lines[c+2:d]:
            vals=list(map(int,row.split()))
            if vals[1]==4: tetrahedra.append(tuple(vals[3+vals[2]:]))
    elif ver=="4.1":
        vals=iter(" ".join(lines[a+1:b]).split())
        blocks,n,*_=map(int,[next(vals) for _ in range(4)])
        points={}
        for _ in range(blocks):
            dim,entity,param,count=map(int,[next(vals) for _ in range(4)])
            ids=[int(next(vals)) for _ in range(count)]
            for i in ids:
                points[i]=tuple(float(next(vals)) for _ in range(3))
                if param:
                    for _ in range(dim):next(vals)
        require(len(points)==n and next(vals,None) is None,"invalid node inventory")
        vals=iter(" ".join(lines[c+1:d]).split())
        blocks,n,*_=map(int,[next(vals) for _ in range(4)])
        tetrahedra=[];seen=0
        sizes={1:2,2:3,4:4,15:1}
        for _ in range(blocks):
            dim,entity,kind,count=map(int,[next(vals) for _ in range(4)])
            for _ in range(count):
                next(vals)
                nodes=tuple(int(next(vals)) for _ in range(sizes[kind]))
                if kind==4:tetrahedra.append(nodes)
                seen+=1
        require(seen==n and next(vals,None) is None,"invalid element inventory")
    else:
        raise ValueError("unexpected MSH version")
    require(tetrahedra, "no tetrahedra in reference")
    return points,tetrahedra


def write_tetra(path,version,coordinates,order):
    ids=(10,30,50,90)
    coords=[" ".join(format(x,".17g") for x in p) for p in coordinates]
    nodes=" ".join(str(ids[i]) for i in order)
    rows=["$MeshFormat",f"{version} 0 8","$EndMeshFormat"]
    if version=="2.2":
        rows+=["$Nodes","4",*[f"{i} {line}" for i,line in zip(ids,coords)],
               "$EndNodes","$Elements","1",f"200 4 0 {nodes}","$EndElements"]
    else:
        rows+=["$Nodes","1 4 10 90","3 1 0 4","10 30 50 90",*coords,
               "$EndNodes","$Elements","1 1 200 200","3 1 4 1",f"200 {nodes}","$EndElements"]
    path.write_text("\n".join(rows)+"\n",encoding="ascii")


def invoke(exe,*args):
    return subprocess.run([str(exe),*map(str,args)],text=True,capture_output=True,timeout=30)


def runner_values(result):
    require(result.returncode==0,result.stderr)
    fields={}
    for line in result.stdout.splitlines():
        for name in ("volume","minimum_mean_ratio","minimum_dihedral_degrees"):
            if line.startswith(name+" "):fields[name]=float(line.split()[1])
    require(len(fields)==3,"runner quality fields missing")
    return tuple(fields[k] for k in ("volume","minimum_mean_ratio","minimum_dihedral_degrees"))


def example_values(result):
    require(result.returncode==0,result.stderr)
    fields=[]
    for key in ("Total tetrahedral volume [m^3]","Minimum mean ratio","Minimum dihedral angle [degrees]"):
        m=re.search(r"^"+re.escape(key)+r":\s+(\S+)$",result.stdout,re.M)
        require(m is not None,f"missing example quality field {key}")
        fields.append(float(m[1]))
    return tuple(fields)


def check_case(runner,example,mesh,shape,scale,height,perm,baseline=None):
    points,tets=msh_records(mesh)
    ref=exact_quality(points,tets)
    observed=runner_values(invoke(runner,"inspect-mesh",mesh))
    alternate=example_values(invoke(example,mesh,"--check-mesh"))
    require(alternate==observed,"runner and native example disagree")
    require(observed[2]>0,"validated tetrahedral angle must be positive")
    # The general geometry case is not an interval determinant certificate:
    # absolute tolerance includes cancellation in the finite-precision input.
    volume_rel=abs(observed[0]/ref[0]-1)
    ratio_rel=abs(observed[1]/ref[1]-1)
    if shape=="axis":
        require(volume_rel<1e-12 and ratio_rel<1e-12,"scale invariance volume/ratio")
        require(abs(observed[2]/ref[2]-1)<1e-12,"axis small angle relative error")
    else:
        # Near the declared degeneracy threshold, the raw determinant can
        # already be ill-conditioned; modest absolute input-roundoff bound.
        condition=max(1e-12, 8e-14/max(ref[2],1e-300))
        require(volume_rel<condition and ratio_rel<condition,"general volume/ratio reference")
        require(abs(observed[2]-ref[2]) < 8e-13+2e-12*ref[2],"general angle absolute error")
    old=None
    if baseline:
        old=runner_values(invoke(baseline,"inspect-mesh",mesh))
        require(old[:2]==observed[:2],"unrelated quality metrics changed")
    return (mesh.read_text().splitlines()[1].split()[0],shape,scale,height,perm,len(points),len(tets),
            ref[0],observed[0],ref[1],observed[1],ref[2],observed[2],
            "" if old is None else old[2],abs(observed[2]-ref[2]),abs(observed[2]/ref[2]-1))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner",type=Path);parser.add_argument("example",type=Path)
    parser.add_argument("--baseline-runner",type=Path)
    parser.add_argument("--gmsh",type=Path)
    parser.add_argument("--csv",type=Path)
    args=parser.parse_args()
    runner=args.runner.resolve(strict=True);example=args.example.resolve(strict=True)
    baseline=args.baseline_runner.resolve(strict=True) if args.baseline_runner else None
    rows=[];rejected=0
    with tempfile.TemporaryDirectory() as folder:
        root=Path(folder)
        for shape in ("axis","shear"):
            for scale in (1.,1e-90,1e80):
                heights=(1.,1e-3,1e-6,1e-9,1e-12,1e-13) if shape=="axis" else (1.,1e-3,1e-6,1e-9,1e-12)
                for h in heights:
                    xyz=[(0.,0.,0.),(1.,0.,0.),(0.,1.,0.),(1.,1.,h)]
                    if shape=="shear":
                        xyz=[(x+.25*y+.5*z,.5*x+y+.25*z,.25*x+.5*y+z) for x,y,z in xyz]
                    xyz=[tuple(v*scale for v in p) for p in xyz]
                    for version in ("2.2","4.1"):
                        for perm,order in enumerate(((0,1,2,3),(1,0,3,2),(2,0,3,1))):
                            mesh=root/"sliver.msh"
                            write_tetra(mesh,version,xyz,order)
                            rows.append(check_case(runner,example,mesh,shape,scale,h,perm,baseline))
        for version in ("2.2","4.1"):
            for h in (0.,1e-16,1e-15):
                mesh=root/"degenerate.msh"
                write_tetra(mesh,version,[(0,0,0),(1,0,0),(0,1,0),(1,1,h)],(0,1,2,3))
                for cli,opts in ((runner,("inspect-mesh",mesh)),(example,(mesh,"--check-mesh"))):
                    r=invoke(cli,*opts)
                    require(r.returncode!=0 and "degenerate" in r.stderr,"near-degenerate input accepted")
                    rejected+=1
        if args.gmsh:
            gmsh=args.gmsh.resolve(strict=True)
            geo=root/"quality.geo"
            geo.write_text('SetFactory("OpenCASCADE");\nBox(1)={0,0,0,1,0.4,0.2};\n'
                           'Physical Volume("solid",11)={1};\nMesh.CharacteristicLengthMin=0.10;\n'
                           'Mesh.CharacteristicLengthMax=0.10;\nMesh.ElementOrder=1;\n')
            for fmt in ("msh2","msh41"):
                mesh=root/f"cad-{fmt}.msh"
                proc=invoke(gmsh,geo,"-3","-format",fmt,"-o",mesh,"-nt",1,"-v",2)
                require(proc.returncode==0 and mesh.is_file(),proc.stderr)
                rows.append(check_case(runner,example,mesh,"real_gmsh",1,0,0,baseline))
    if args.csv:
        with args.csv.open("w",newline="") as f:
            writer=csv.writer(f,lineterminator="\n")
            writer.writerow(("MSH","shape","scale","height","permutation","nodes","cells",
                             "exact_volume","actual_volume","exact_mean_ratio","actual_mean_ratio",
                             "exact_angle_deg","actual_angle_deg","baseline_angle_deg","angle_error_deg","angle_rel_error"))
            writer.writerows(rows)
    old_zero=sum(row[13]==0.0 for row in rows)
    axis=max(row[15] for row in rows if row[1]=="axis")
    general=max(row[14] for row in rows if row[1]!="axis")
    print(f"{len(rows)} independently checked native mesh cases, {2*len(rows)} matching runner/example observations, "
          f"{rejected} degeneracy controls; baseline zero angles {old_zero}; "
          f"max axis relative error {axis:.12g}, max general absolute angle error {general:.12g} deg")


if __name__=="__main__":
    main()
