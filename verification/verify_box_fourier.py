"""Cross-check heat flux attached to every exported P1 box cell."""
import argparse
from itertools import permutations
import json
import math
from pathlib import Path
import tempfile
import time

from verify_thermal_project import invoke, read_vtk


def project_spec(canonical):
    rows = {words[0]: words for line in canonical.splitlines() if (words := line.split())}
    if rows.get("TOXAL_PROJECT") not in (["TOXAL_PROJECT", "1"], ["TOXAL_PROJECT", "2"]):
        raise ValueError("an ordinary native box project is required")
    dims = tuple(map(float, rows["geometry"][3:6]))
    grid = tuple(map(int, rows["mesh"][4:7]))
    kind, *data = rows["material"][2:]
    if kind == "isotropic":
        k, = map(float, data)
        tensor = ((k,0,0),(0,k,0),(0,0,k))
    elif kind == "anisotropic":
        a,b,c,d,e,f = map(float, data)
        tensor = ((a,d,e),(d,b,f),(e,f,c))
    else:
        raise ValueError("unsupported box material")
    return dims,grid,tensor


def slopes(points, values, cell):
    # The native box's tetrahedra follow a monotone chain from one voxel
    # corner to its opposite. Each step advances exactly one physical axis.
    chain = sorted(cell,key=points.__getitem__)
    gradient, step_sizes = [None]*3,[None]*3
    for a,b in zip(chain,chain[1:]):
        changes = [d for d in range(3) if points[a][d] != points[b][d]]
        if len(changes) != 1:
            raise ValueError("not a native axis-aligned monotone box tetrahedron")
        d, = changes
        h = points[b][d]-points[a][d]
        if h <= 0 or gradient[d] is not None:
            raise ValueError("invalid axis step in box tetrahedron")
        gradient[d] = (values[b]-values[a])/h
        step_sizes[d] = h
    return gradient,step_sizes,max(math.ulp(values[i]) for i in cell)


def audit(data, spec):
    points,cells,temps,flux = data
    dimensions,grid,K = spec
    if len(points)!=math.prod(n+1 for n in grid) or len(cells)!=6*math.prod(grid):
        raise ValueError("VTK counts disagree with the project geometry")
    if len(temps)!=len(points) or len(flux)!=len(cells):
        raise ValueError("VTK field sizes are incomplete")
    for d,length in enumerate(dimensions):
        values = [p[d] for p in points]
        if not all(map(math.isfinite,values)) or min(values)!=0 or max(values)!=length:
            raise ValueError("VTK coordinate bounds disagree with the project")
    if not all(math.isfinite(t) and t>=0 for t in temps):
        raise ValueError("VTK temperatures must be finite nonnegative kelvin")
    largest, ratio, failures, first = 0.,0.,0,None
    for i,(cell,q) in enumerate(zip(cells,flux,strict=True)):
        g,h,ulp_t = slopes(points,temps,cell)
        if len(q)!=3 or not all(map(math.isfinite,(*g,*q))):
            raise ValueError(f"nonfinite or incomplete flux or slope at cell {i}")
        failed = False
        for axis,k in enumerate(K):
            derived = -math.fsum(f*v for f,v in zip(k,g,strict=True))
            error = abs(q[axis]-derived)
            # Coordinate differences are the actual serialized endpoints.
            # Allow for rounding in the native basis-gradient sum and the
            # separate componentwise multiplication here. Limit each
            # component by its tensor row rather than a dataset-wide floor.
            bound = 64*(math.fsum(abs(f)*ulp_t/s for f,s in zip(k,h,strict=True))
                        + math.ulp(max(abs(derived),abs(q[axis]))))
            if not math.isfinite(derived) or not math.isfinite(bound) or bound<=0:
                raise ValueError(f"unrepresentable consistency bound at cell {i}")
            largest = max(largest,error)
            ratio = max(ratio,error/bound)
            failed = failed or error>bound
        if failed:
            failures += 1
            if first is None:
                first = i
    return dict(ok=failures==0,cells=len(cells),failed_cells=failures,first_failed_cell=first,
                max_error_W_m2=largest,max_error_to_roundoff_bound=ratio)


def load(runner, project, vtk):
    return read_vtk(vtk), project_spec(invoke(runner, "show", project))


def swapped_vtk(source, output, i, j):
    lines = source.read_text(encoding="ascii").splitlines(keepends=True)
    start = lines.index("VECTORS heat_flux double\n")+1
    lines[start+i],lines[start+j] = lines[start+j],lines[start+i]
    output.write_text("".join(lines),encoding="ascii")


def check(runner,sample_dir):
    sample_dir.mkdir(parents=True,exist_ok=True)
    rows = []
    fixtures = Path(__file__).resolve().parents[1]/"examples/projects"
    for stem in ("convecting_wall","internally_heated_cube","anisotropic_wall"):
        path = fixtures/(stem+".toxal")
        vtk = sample_dir/(stem+".vtk")
        invoke(runner,"solve",path,"--vtk",vtk)
        data,spec = load(runner,path,vtk)
        result = audit(data,spec)
        if not result["ok"]:
            raise AssertionError(f"{stem}: {result}")
        rows.append(dict(case=stem,**result))
        if stem != "internally_heated_cube":
            continue
        # A mistaken cell ordering leaves the temperatures, solver summary,
        # and the set/aggregate of finite flux vectors unchanged.
        original = data[3]
        i=0
        j=max(range(len(original)),key=lambda j:math.dist(original[i],original[j]))
        modified=sample_dir/"reordered_flux.vtk"
        swapped_vtk(vtk,modified,i,j)
        reordered,_=load(runner,path,modified)
        assert data[:3]==reordered[:3]
        assert sorted(original)==sorted(reordered[3])
        mutant=audit(reordered,spec)
        if mutant["ok"] or mutant["failed_cells"]!=2:
            raise AssertionError(f"Two wrong cell associations must be detected: {mutant}")
        rows.append(dict(case="swapped_two_flux_vectors",swapped_cells=[i,j],**mutant))
    # Exact input-flux association is independent of the corner ordering
    # chosen by the VTK writer for a native tetrahedron.
    pts=[(0.,0.,0.),(1.,0.,0.),(1.,2.,0.),(1.,2.,3.)]
    values=[300.,301.,305.,314.]
    for permutation in permutations(range(4)):
        gradients,_,_=slopes(pts,values,permutation)
        if gradients != [1.,2.,3.]:
            raise AssertionError(f"corner order changed the oracle: {permutation}")
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner",type=Path)
    p.add_argument("--project",type=Path)
    p.add_argument("--vtk",type=Path)
    p.add_argument("--self-test",action="store_true")
    args=p.parse_args()
    if args.self_test and args.project is None and args.vtk is None:
        with tempfile.TemporaryDirectory(prefix="toxal-fourier-") as d:
            rows=check(args.runner.resolve(strict=True),Path(d))
        print(json.dumps(rows,indent=2))
        return 0
    if args.self_test or args.project is None or args.vtk is None:
        p.error("provide --self-test or both --project and --vtk")
    try:
        start=time.monotonic()
        data,spec=load(args.runner.resolve(strict=True),args.project,args.vtk)
        result=audit(data,spec)
    except (ValueError,AssertionError,OSError,KeyError,IndexError,OverflowError) as error:
        p.exit(1,f"Fourier audit refused: {error}\n")
    print(json.dumps(dict(result,wall_time_s=round(time.monotonic()-start,6)),indent=2))
    return not result["ok"]


if __name__=="__main__":
    raise SystemExit(main())
