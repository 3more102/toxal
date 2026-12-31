import csv,sys,math
import mpmath as mp
mp.mp.dps=90
rows=list(csv.reader(open(sys.argv[1])))
maxd=maxp=maxg=0.; resolved=group=withheld=0;near=0;fd=[]
out=[]
for r in rows:
 kind,family=map(int,r[:2]);w=mp.mpf(float(r[2]));band=int(r[3]); vals=[None if x=='NA' else float(x) for x in r[4:8]]; D,d,p,g=vals
 l=[(mp.mpf(float(r[i])),mp.mpf(float(r[i+1]))) for i in range(11,len(r),2)]
 period=sum(y for _,y in l)
 # Independently evaluate complex characteristic matrices, not the native
 # real normalized recurrence. Complex off-diagonals share i; trace agrees.
 def trace(x):
  M=mp.eye(2)
  for n,t in l:
   u=2*mp.pi*n*t/mp.exp(x); c,s=mp.cos(u),mp.sin(u)
   M=mp.matrix([[c,1j*s/n],[1j*n*s,c]])*M
  return mp.re((M[0,0]+M[1,1])/2)
 x=mp.log(w)
 # 90 digits enough for ordinary cells; increase precision for huge cancellation.
 with mp.workdps(180 if kind>=5 else 90):
  x=mp.log(w); ref=trace(x); dr=mp.diff(trace,x)
  if d is not None:
   de=float(abs(mp.mpf(d)-dr)/max(abs(dr),mp.mpf('1e-300')))
   assert de<2e-8,(kind,family,r[:11],de,dr)
   maxd=max(maxd,de);resolved+=1
  else:
   assert family in (2,3), r[:11]
   de=None
  if g is not None:
   assert band==0 and abs(ref)<1 and p is not None
   pr=-dr/mp.sqrt(1-ref*ref);gr=-w*pr/(2*mp.pi*period)
   pe=float(abs(mp.mpf(p)-pr)/max(abs(pr),mp.mpf('1e-300')))
   ge=float(abs(mp.mpf(g)-gr)/max(abs(gr),mp.mpf('1e-300')))
   assert max(pe,ge)<2e-8,(kind,family,r[:11],pe,ge)
   maxp=max(maxp,pe);maxg=max(maxg,ge);group+=1
  else:
   assert p is None
   pe=ge=None;withheld+=1
   if family in (1,2):near+=1
   if family==0: assert band!=0, r[:11]
  # central difference truncation order for 5-layer-family ordinary cases
  if family==0 and len(fd)<15 and g is not None and abs(dr)>mp.mpf('.01'):
   errs=[]
   for h in [mp.mpf('1e-2'),mp.mpf('1e-3'),mp.mpf('1e-4')]:
    errs.append(float(abs((trace(x+h)-trace(x-h))/(2*h)-dr)/abs(dr)))
   fd.append([kind,float(w),*errs])
 out.append([kind,family,r[2],band,de,pe,ge,int(d is not None),int(g is not None)])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(out)
with open(sys.argv[2]+'.fd.csv','w') as f:csv.writer(f).writerows(fd)
print(f'cases={len(rows)} derivative_resolved={resolved} group_resolved={group} group_withheld={withheld} edge_neighborhood_withheld={near} max_derivative_rel={maxd:.6g} max_phase_rel={maxp:.6g} max_group_rel={maxg:.6g} fd_cases={len(fd)}')
assert len(rows)==664 and resolved==653 and group==404 and near==39
