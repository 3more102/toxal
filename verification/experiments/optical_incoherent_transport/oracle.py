"""Independent arbitrary precision local coherent transfer + global intensity linear solve."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
sections=collections.defaultdict(list);layers=collections.defaultdict(list)
for r in csv.DictReader((p/'sections.csv').open()):sections[int(r['case'])].append(r)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case']),int(r['section'])].append(r)
def local(a,ni,ne,wl):
 if not a:
  t=4*ni*ne/(ni+ne)**2;r=((ni-ne)/(ni+ne))**2
  return r,t,mp.mpf(0)
 E,H=mp.mpc(1),mp.mpc(ne)
 for z in reversed(a):
  n=mp.mpc(f(z['nreal']),f(z['nimag']));delta=2*mp.pi/wl*n*f(z['width']);co,si=mp.cos(delta),mp.sin(delta)
  E,H=co*E-1j*si/n*H,-1j*n*si*E+co*H
 den=E+H/ni;r=abs((E-H/ni)/den)**2;t=abs(2/den)**2*ne/ni
 return r,t,1-r-t
out=[];maxlog=maxlin=maxledger=maxrec=0;under=extreme=0
for row in rows:
 k=int(row['case']);sec=sections[k]
 # 500 digits resolves reflectance complements down to ~1e-300.
 mp.mp.dps=500 if int(row['kind']) in (0,1) else 120
 wl=f(row['wavelength']);coeff=[]
 for q in sec:
  j=int(q['section']);ni=f(q['left']);ne=f(q['right'])
  if int(q['kind'])==1:
   dep=f(q['depth']);v=(mp.mpf(0),mp.exp(-dep),-mp.expm1(-dep));coeff.append((v,v))
  else:
   a=layers[k,j];coeff.append((local(a,ni,ne,wl),local(a[::-1],ne,ni,wl)))
 n=len(coeff)
 # Solve all forward/backward incoming intensities simultaneously.
 # Not a repeat of the adding recursion. F0 and B_{N-1} are prescribed.
 M=mp.eye(2*n)
 for i in range(n):
  if i>0:
   L,R=coeff[i-1];M[i,i-1]=-L[1];M[i,n+i-1]=-R[0]
  if i<n-1:
   L,R=coeff[i+1];M[n+i,i+1]=-L[0];M[n+i,n+i+1]=-R[1]
 refs=[]
 for left in (True,False):
  b=mp.matrix(2*n,1);b[0 if left else 2*n-1]=1
  v=mp.lu_solve(M,b);L0,R0=coeff[0];Ln,Rn=coeff[-1]
  outgoing_left=L0[0]*v[0]+R0[1]*v[n]
  outgoing_right=Ln[1]*v[n-1]+Rn[0]*v[2*n-1]
  absorb=sum(coeff[i][0][2]*v[i]+coeff[i][1][2]*v[n+i] for i in range(n))
  vals=[outgoing_left,outgoing_right,absorb] if left else [outgoing_right,outgoing_left,absorb]
  assert abs(sum(vals)-1)<mp.mpf('1e-80')
  side='L' if left else 'R'
  for name,ref in zip(('R','T','A'),vals):
   raw=float(row[name+side]);lv=float(row['log'+name+side])
   # Exact structural zero; tiny numerical coherent cancellation is not
   # used as reference zero in this benchmark, every coherent block lossy.
   if ref==0:assert raw==0 and lv==-math.inf,(k,side,name,raw,lv)
   else:
    assert ref>0,(k,side,name,ref)
    e=abs(mp.log(ref)-f(row['log'+name+side]));maxlog=max(maxlog,float(e))
    assert e<mp.mpf('2e-8')*(1+abs(mp.log(ref))),(k,side,name,e,ref,lv)
    lin=abs(ref-f(row[name+side]));maxlin=max(maxlin,float(lin))
    assert lin<mp.mpf('1e-8'),(k,side,name,lin)
    if name=='T' and float(ref)==0:under+=1;assert math.isfinite(lv)
   refs.append(float(mp.log(ref)) if ref else -math.inf)
 if int(row['kind']) in (0,1) and any(float(q['left'])>=1e20 or float(q['right'])>=1e20 for q in sec):extreme+=1
 maxledger=max(maxledger,float(row['ledger']));maxrec=max(maxrec,float(row['reciprocity']))
 out.append([k,*refs])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','logRL','logTL','logAL','logRR','logTR','logAR']);wr.writerows(out)
print(len(rows),'cases',2*len(rows),'independent global intensity solves',extreme,'extreme contrast cavities',under,'T underflows with finite log',maxlog,'max log probability error',maxlin,'max linear error',maxledger,'native ledger',maxrec,'reciprocity')
