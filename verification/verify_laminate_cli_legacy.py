"""Optional byte-parity gate against the previously qualified unmodified Runner."""
import sys,subprocess,tempfile
from pathlib import Path
old,new,root=(Path(x).resolve()for x in sys.argv[1:4])
project=root/'examples/projects/convecting_wall.toxal';other=root/'examples/projects/anisotropic_wall.toxal';mesh=root/'examples/gmsh_diffusion_3d/two_layer_wall.msh'
def call(exe,*args):return subprocess.run([str(exe),*map(str,args)],capture_output=True,timeout=60)
count=0
def same(*args):
    global count
    a,b=(call(e,*args)for e in (old,new));assert (a.returncode,a.stdout,a.stderr)==(b.returncode,b.stdout,b.stderr),(args,a.returncode,b.returncode,a.stderr,b.stderr)
    assert a.returncode==0,(args,a.stderr);count+=1
with tempfile.TemporaryDirectory(prefix='toxal-legacy-parity-')as td:
    t=Path(td)
    for args in [('--version',),('check',project),('show',project),('solve',project),('solve',other),
                 ('sweep-conductivity',project,'2','4','6'),('sweep-film',project,'xmax','3','12'),
                 ('sweep-source',project,'0','10','-10'),('inspect-mesh',mesh),
                 ('inspect-mesh',mesh,'--min-mean-ratio','0.01')]:same(*args)
    for cmd in [('save-as',project),('solve',project,'--vtk'),
            ('solve-mesh',mesh,'--conductivity','2','--temperature','101','400','--temperature','102','300','--vtk'),
            ('solve-mesh',mesh,'--conductivity-tensor','2','3','4','0','0','0','--temperature','101','400','--temperature','102','300','--vtk')]:
        suffix='.toxal' if cmd[0]=='save-as' else '.vtk';p=t/('output'+suffix)
        a=call(old,*cmd,p);assert a.returncode==0,(cmd,a.stderr);before=p.read_bytes();p.unlink()
        b=call(new,*cmd,p);assert (a.returncode,a.stdout,a.stderr)==(b.returncode,b.stdout,b.stderr) and p.read_bytes()==before,(cmd,a.stderr,b.stderr)
        p.unlink();count+=1
    # Existing invalid solver and argument cases must still fail with identical status/message.
    for args in [('check',t/'missing'),('sweep-conductivity',project,'0'),('sweep-source',project,'NaN'),('inspect-mesh',mesh,'--min-mean-ratio','2')]:
        a,b=(call(e,*args)for e in (old,new));assert (a.returncode,a.stdout,a.stderr)==(b.returncode,b.stdout,b.stderr)
        assert a.returncode!=0;count+=1
    a,b=(call(e,'--help')for e in (old,new))
    assert a.returncode==b.returncode==0 and not a.stderr and not b.stderr
    assert b.stdout.replace(b'       toxal-run laminate-sensitivity PROJECT\n',b'',1)==a.stdout
    count+=1
print(f'{count} existing Runner parity checks: version, help-only appended line, thermal/mesh, sample sweeps, saved project and VTK bytes, and representative errors.')
