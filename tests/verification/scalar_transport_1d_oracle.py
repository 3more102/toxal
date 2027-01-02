"""Independent continuous Decimal solution (SG) and dense discrete upwind oracle."""
from decimal import Decimal as Q, localcontext
from itertools import product
import argparse,csv,json,math,subprocess
from pathlib import Path

def dec(x):
    return Q.from_float(float(x))

def analytical(n,length,velocity,diff,left,right):
    # Constant solution of -(D c')'+a c'=0 at each cell center.
    p=abs(dec(velocity))*dec(length)/dec(diff)
    u,v=map(dec,(left,right))
    if velocity<0:
        u,v=v,u
    out=[]
    for i in range(n):
        x=(Q(i)+Q('.5'))/n
        # Rescale exp so no positive exponential overflow.
        beta=x if not p else ((-p*(1-x)).exp()-(-p).exp())/(1-(-p).exp())
        out.append(float((1-beta)*u+beta*v))
    return out[::-1] if velocity<0 else out

def upwind_matrix(n,length,velocity,diff,left,right):
    # Independent tridiagonal Gaussian elimination of physical x-coordinate
    # conservative upwind face stencil, without prefix/transfer composition.
    h=dec(length)/n
    a=dec(velocity);d=dec(diff)
    L=[]; R=[]
    for i in range(n+1):
        g=d/(h/2 if i in (0,n) else h)
        L.append(g+max(a,0)); R.append(g-min(a,0))
    diag=[R[i]+L[i+1] for i in range(n)]
    low=[-L[i] for i in range(1,n)]
    up=[-R[i+1] for i in range(n-1)]
    b=[Q(0)]*n;b[0]+=L[0]*dec(left); b[-1]+=R[-1]*dec(right)
    for i in range(1,n):
        f=low[i-1]/diag[i-1]
        diag[i]-=f*up[i-1];b[i]-=f*b[i-1]
    x=[Q(0)]*n;x[-1]=b[-1]/diag[-1]
    for i in range(n-2,-1,-1): x[i]=(b[i]-up[i]*x[i+1])/diag[i]
    return list(map(float,x))

def run():
    parser=argparse.ArgumentParser()
    parser.add_argument('probe');parser.add_argument('output',type=Path)
    args=parser.parse_args()
    rows=list(product((1,2,4,8,16,32,64),(.5,1.,2.),(0.,1e-8,.2,2.,8.,40.,200.,1000.,-1e-8,-.2,-2.,-8.,-40.,-200.,-1000.),((0.,1.),(1.,0.),(.15,.75),(.6,.6)),(0,1)))
    cases=[(n,length,velocity,1.,left,right,scheme) for n,length,velocity,(left,right),scheme in rows]
    inputs=''.join(' '.join(map(str,row))+'\n' for row in cases)
    results=subprocess.run([args.probe],input=inputs,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(results)==len(cases)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'inputs.txt').write_text(inputs)
    (args.output/'native.txt').write_text('\n'.join(results)+'\n')
    max_error=[0.,0.];max_resid=[0.,0.];bad=hold=outside=0; comps=[0,0]
    with (args.output/'errors.csv').open('w',newline='') as f,localcontext() as ctx:
        ctx.prec=90
        writer=csv.writer(f);writer.writerow(['cells','length','vel','D','left','right','scheme','max_absolute_error','normalized_max_local_flux_defect'])
        for case,line in zip(cases,results):
            n,length,a,d,left,right,scheme=case
            if line=='HOLD':hold+=1;continue
            vals=list(map(float,line.split(',')[1:]))
            assert len(vals)==2*n+3
            u=vals[:n];flux=vals[n:2*n+1];defect,net=vals[-2:]
            ref=(analytical if scheme else upwind_matrix)(n,length,a,d,left,right)
            err=max(abs(x-y) for x,y in zip(u,ref)); max_error[scheme]=max(max_error[scheme],err);comps[scheme]+=n
            true_def=max(abs(y-x) for x,y in zip(flux,flux[1:]))
            assert true_def==defect and flux[-1]-flux[0]==net
            scale=max(abs(a),d*n*2/length)
            res=true_def/scale
            max_resid[scheme]=max(max_resid[scheme],res)
            outside+=sum(x<min(left,right)-1e-15 or x>max(left,right)+1e-15 for x in u)
            bad+=err>1e-12 or res>1e-12
            writer.writerow([*case,err,res])
    summary=dict(cases=len(cases),hold=hold,bad=bad,outside=outside,scalar_comparisons=comps,
                 maximum_absolute_concentration_error=max_error,maximum_normalized_flux_defect=max_resid)
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
    assert not (hold or bad or outside)
if __name__=='__main__':run()
