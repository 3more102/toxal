"""Actual runner integration gate: independent exact KKT references and parser boundaries."""
import subprocess,sys,tempfile,json,math,csv
from fractions import Fraction as F
from pathlib import Path
run=Path(sys.argv[1]).resolve();example=Path(sys.argv[2]).resolve()
evidence=Path(sys.argv[3]) if len(sys.argv)>3 else None
def invoke(*args):
    return subprocess.run([str(run),*map(str,args)],capture_output=True,timeout=30)
def good(path):
    r=invoke("laminate-sensitivity",path)
    assert r.returncode==0 and not r.stderr,(r.returncode,r.stderr)
    assert r.stdout.endswith(b'\n') and r.stdout.count(b'\n')==1
    v=json.loads(r.stdout,parse_constant=lambda s: (_ for _ in ()).throw(ValueError(s)))
    assert v['schema']=='toxal.laminate_sensitivity.v1' and v['status']=='ok'
    assert v['model']=='flat_periodic_static_cell_fixed_mean_gradient' and v['units']=='thermal_si'
    assert v['tensor_order']==['xx','yy','zz','xy','xz','yz']
    return r.stdout,v
def fail(path):
    r=invoke("laminate-sensitivity",path)
    assert r.returncode==1 and not r.stdout and r.stderr.startswith(b'toxal-run: '),(r.returncode,r.stdout,r.stderr)
    assert len(r.stderr)<400
def solve(a,b):
    n=len(a);m=[list(a[i])+[b[i]]for i in range(n)]
    for k in range(n):
        j=next(j for j in range(k,n) if m[j][k]);m[k],m[j]=m[j],m[k]
        d=m[k][k];m[k]=[x/d for x in m[k]]
        for i in range(n):
            if i!=k:
                d=m[i][k]
                if d:m[i]=[x-d*y for x,y in zip(m[i],m[k])]
    return [r[-1]for r in m]
def exact(v):return F.from_float(float(v))
def mat(v):
    a,b,c,d,e,f=map(exact,v);return [[a,d,e],[d,b,f],[e,f,c]]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(a,b):return [dot(x,b) for x in a]
def ref(phases,n,g):
    K=[mat(v)for w,v in phases];w=[exact(w)for w,v in phases];f=[x/sum(w)for x in w];N=len(K)
    a=[[F(0)]*(N+1)for _ in range(N+1)]
    for j,k in enumerate(K):a[j][j]=k[n][n];a[j][-1]=-F(1);a[-1][j]=f[j]
    def field(g):
        rhs=[-sum(k[n][t]*g[t]for t in range(3)if t!=n)for k in K]+[g[n]]
        x=solve(a,rhs);G=[list(g)for _ in range(N)]
        for j in range(N):G[j][n]=x[j]
        flux=[mv(k,v)for k,v in zip(K,G)]
        return x[-1],G,flux
    q,G,flux=field(g);E=[dot(u,v)for u,v in zip(G,flux)];energy=dot(f,E)
    H=[e-2*q*u[n]for e,u in zip(E,G)];h=[v-dot(f,H)for v in H]
    t=[(wz*h0,h0,[wz*u[0]**2,wz*u[1]**2,wz*u[2]**2,2*wz*u[0]*u[1],2*wz*u[0]*u[2],2*wz*u[1]*u[2]])for wz,h0,u in zip(f,h,G)]
    eff=[]
    for j in range(3):
        basis=[F(i==j)for i in range(3)]
        _,_,flux=field(basis);eff.append([dot(f,[u[i]for u in flux])for i in range(3)])
    return energy,[eff[0][0],eff[1][1],eff[2][2],eff[0][1],eff[0][2],eff[1][2]],t
def project(n,g,phases):
    return 'TOXAL_LAMINATE 1\nunits thermal_si\nnormal '+'xyz'[n]+'\ngradient '+' '.join(format(v,'.17g')for v in g)+'\n'+''.join('phase '+' '.join(format(v,'.17g')for v in [w,*K])+'\n'for w,K in phases)
def near(native,reference,scale):
    assert type(native) in (int,float) and math.isfinite(native)
    denom=max(abs(reference),abs(scale)*F(1,10**11),F(1,10**300))
    err=float(abs(exact(native)-reference)/denom)
    assert err<3e-7,(native,float(reference),err)
    return err
with tempfile.TemporaryDirectory(prefix='toxal-laminate-') as td:
    root=Path(td)
    valid=invalid=checks=0;worst=0.;records=[]
    sample,data=good(example);assert data['effective_energy_W_K_per_m3']==3.2
    assert data['phases'][0]['tensor_derivatives_K2_per_m2'][0]==1.28
    for n in range(3):
      for family in range(8):
       for scale in range(4):
        N=1+family%4;g=[1.,-.75,2.] if family!=7 else [0.,0.,0.]
        if scale==1:g[n]*=-1
        ps=[]
        for j in range(N):
            k=2.**(100 if scale==2 else -100 if scale==3 else 0)
            K=[(4+j)*k,(5+2*j)*k,(7+j)*k,(1 if j%2==0 else -.5)*k,-.5*k,.25*k]
            if family in (0,1):K=[(j+2)*k]*3+[0.]*3
            w=0. if family==6 and j==N-1 else (j+1)*2.**(100 if scale==3 else 0)
            ps.append((w,K))
        f=root/'project λ.thermal-laminate';f.write_text(project(n,g,ps),encoding='ascii')
        raw,d=good(f);raw2,_=good(f);assert raw==raw2
        E,K,R=ref(ps,n,list(map(exact,g)))
        assert d['normal_axis']=='xyz'[n] and d['mean_gradient_K_per_m']==g
        err=near(d['effective_energy_W_K_per_m3'],E,E);checks+=1
        Kscale=max(map(abs,K));Dscale=max((abs(v)for _,_,v6 in R for v in v6),default=F(0))
        Hscale=max((max(abs(a),abs(b))for a,b,_ in R),default=F(0))
        for v,k in zip(d['effective_tensor_W_per_mK'],K):err=max(err,near(v,k,Kscale));checks+=1
        assert len(d['phases'])==N
        for j,(v,(rw,ins,der))in enumerate(zip(d['phases'],R)):
            assert v['index']==j and v['thickness_weight']==ps[j][0] and v['tensor_W_per_mK']==ps[j][1]
            for a,b in zip(v['tensor_derivatives_K2_per_m2'],der):err=max(err,near(a,b,Dscale));checks+=1
            err=max(err,near(v['fraction_insertion_derivative_W_K_per_m3'],ins,Hscale),near(v['relative_weight_derivative_W_K_per_m3'],rw,Hscale));checks+=2
        valid+=1;worst=max(worst,err);records.append([n,family,scale,N,d['effective_energy_W_K_per_m3'],err])
    # Positive parser limits and format variants.
    baseline=example.read_bytes()
    f=root/'crlf';f.write_bytes(baseline.replace(b'\n',b'\r\n'));assert good(f)[0]==sample
    f=root/'no-final-newline';f.write_bytes(baseline.rstrip(b'\n'));assert good(f)[0]==sample
    f=root/'maxbytes';f.write_bytes(baseline+b'#'+b' '* (65536-len(baseline)-1));assert good(f)[0]==sample
    f=root/'maxphases';f.write_text(project(0,[1.,0.,0.],[(1.,[2.,2.,2.,0.,0.,0.])]*256));assert len(good(f)[1]['phases'])==256
    # Errors: invalid framing, duplicated/missing fields, extra tokens, strict numeric
    # grammar, non-ASCII/NUL/control bytes, unsupported units, resource limits, model/range.
    bad=[
        b'',b' # only comment\n',baseline.replace(b'TOXAL_LAMINATE 1',b'TOXAL_LAMINATE 2'),
        baseline.replace(b'TOXAL_LAMINATE 1',b'TOXAL_LAMINATE 1 junk'),
        baseline.replace(b'units thermal_si',b'units arbitrary'),
        baseline.replace(b'units thermal_si\n',b''),
        baseline.replace(b'normal x',b'normal q'),baseline.replace(b'normal x',b'normal x extra'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1 0 0 extra'),
        baseline.replace(b'gradient 1 0 0',b'gradient nan 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient inf 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1e999 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1e-999 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1abc 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 0x1p0 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient +1 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1\r 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1\x00 0 0'),
        baseline.replace(b'gradient 1 0 0',b'gradient 1\x0b 0 0'),
        baseline+b'# nonascii \xc3\xa9\n',
        baseline.rstrip(b'\n')+b'\r',baseline+b'normal y\n',
        baseline+b'unknown extra\n',baseline+b'phase 1 2 2 2 0 0\n',
        baseline+b'phase 1 2 2 2 0 0 0 extra\n',
        baseline+b'phase -1 2 2 2 0 0 0\n',baseline+b'phase 1 nan 2 2 0 0 0\n',
        baseline+b'phase 1 2 2 2 3 0 0\n',
        baseline.replace(b'phase 1',b'phase 0'),
        baseline.split(b'# phase')[0],
        project(0,[1e200,0,0],[(1.,[1e-300]*3+[0.,0.,0.])]).encode(),
        project(0,[1.,0.,0.],[(1.,[2.,2.,2.,0.,0.,0.])]*257).encode(),
        baseline+b'#'+b' '*(65537-len(baseline)-1),
    ]
    for i,content in enumerate(bad):
        f=root/f'bad-{i}';f.write_bytes(content);fail(f);invalid+=1
    fail(root/'missing');fail(root);invalid+=2
    for args in [('laminate-sensitivity',),('laminate-sensitivity',example,'extra')]:
        r=invoke(*args);assert r.returncode==2 and not r.stdout;invalid+=1
    h=invoke('--help');assert h.returncode==0 and b'laminate-sensitivity PROJECT' in h.stdout and b'solve-mesh' in h.stdout
    ver=invoke('--version');assert ver.returncode==0 and ver.stdout.startswith(b'toxal-run ')
    if evidence is not None:
        evidence.mkdir(parents=True,exist_ok=True)
        with (evidence/'exact-reference.csv').open('w',newline='') as f:
            wr=csv.writer(f,lineterminator='\n');wr.writerow(['normal','family','scale','phases','energy','max_scaled_error']);wr.writerows(records)
        (evidence/'example.json').write_bytes(sample)
    print(f'{valid} independently reconstructed CLI cases, {checks} numerical comparisons, {valid} byte-exact repeats, 4 valid parser boundary controls, {invalid} rejected input/usage controls, max scaled error {worst:.12g}')
