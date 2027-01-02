"""Independent exact one-cell heat balance; actual native probe, no solver reuse."""
import argparse
import itertools
import subprocess
from fractions import Fraction
import json

parser=argparse.ArgumentParser()
parser.add_argument('probe')
args=parser.parse_args()
cases=[]
for dim in (2,3):
    for a,p,n in itertools.permutations(range(dim*2),3):
        for exponent in (0,20,53,64,100,500,1000):
            for source,temperature in ((1,300),(-1,300),(0,300),(2**-20,0),(2**20,0)):
                cases.append((dim,a,p,n,exponent,source,temperature))
inputs=''.join(' '.join(map(str,c))+'\n' for c in cases)
outputs=subprocess.run([args.probe],input=inputs,text=True,capture_output=True,check=True).stdout.splitlines()
assert len(outputs)==len(cases)
hold=0; errors=[0]*5; maxerr=[0.]*5
for case,line in zip(cases,outputs):
    dim,a,p,n,e,source,temp=case
    expected=(float(Fraction(temp)+Fraction(source)/2),float(source),float(source),0.,0.)
    if line=='HOLD':
        hold+=1
        continue
    values=list(map(float,line.split(',')))
    for i,(actual,reference) in enumerate(zip(values,expected,strict=True)):
        err=abs(actual-reference)
        maxerr[i]=max(maxerr[i],err)
        errors[i]+=err>1e-12*max(abs(reference),1.)
print(json.dumps(dict(cases=len(cases),hold=hold,errors=errors,max_abs_error=maxerr),indent=2))
