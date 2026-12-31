import csv,sys,collections,math
import mpmath as mp
mp.mp.dps=65
data=collections.defaultdict(lambda:collections.defaultdict(list))
for row in csv.reader(open(sys.argv[1])):data[int(row[1])][row[0]].append(row)
metrics=[];checks=0;sample_checks=0;brackets=0;gaps=0;unresolved=0;missed=0
for i,group in data.items():
 r=group['R'][0];kind=int(r[2]);ratio=mp.mpf(float(r[3]));lo,hi,width=map(float,r[4:7]);budget,evaluations,count,nb=map(int,r[7:11]);uw=float(r[11]);coarse,same=map(int,r[12:14])
 layers=[(mp.mpf(float(r[n])),mp.mpf(float(r[n+1]))) for n in range(14,len(r),2)]
 def tr(w):
  # Independent complex characteristic matrix in physical index convention.
  M=mp.eye(2)
  for n,d in layers:
   u=2*mp.pi*n*d/mp.mpf(float(w));c,s=mp.cos(u),mp.sin(u)
   M=mp.matrix([[c,1j*s/n],[1j*n*s,c]])*M
  return mp.re((M[0,0]+M[1,1])/2)
 it=group['I'];samples=group['S'];bs=group['B']
 assert len(it)==count and len(samples)==evaluations and len(bs)==nb and evaluations<=budget
 assert float(it[0][2])==lo and float(it[-1][3])==hi
 assert all(float(a[3])==float(b[2]) for a,b in zip(it,it[1:]))
 assert all(float(a[2])<float(a[3]) for a in it)
 assert all(float(a[2])<float(b[2]) for a,b in zip(samples,samples[1:]))
 assert float(samples[0][2])==lo and float(samples[-1][2])==hi
 u=sum(math.log1p((float(a[3])-float(a[2]))/float(a[2])) for a in it if int(a[4])==3)
 assert abs(u-uw)<1e-12
 for a in samples:
  if a[3]=='NA':continue
  d=tr(float(a[2]));band=int(a[3]);
  if band==0:assert abs(d)<1
  if band==1:assert abs(d)>1
  if a[4]!='NA' and band in (0,1,2):assert abs(float(a[4])-float(d))<1e-8*max(1,abs(float(d)))
  sample_checks+=1
 for a in it:
  l,h=float(a[2]),float(a[3]);cl,reason=map(int,a[4:6])
  if cl==3:
   unresolved+=1
   if reason==1:assert math.log1p((h-l)/l)<=width*(1+1e-8)
   if reason==2:assert evaluations==budget
   continue
  assert reason==0 and a[6]!='NA' and a[7]!='NA'
  # For declared two-layer equal-optical-thickness fixtures, independently
  # check EVERY exact ideal extremum over the whole interval. Tiny rounding
  # in declared binary thickness accounted for by the threshold margin.
  if kind in (0,2):
   delta_lo=mp.pi*mp.mpf(float(650e-9))/(2*mp.mpf(h));delta_hi=mp.pi*mp.mpf(float(650e-9))/(2*mp.mpf(l))
   A=1+(ratio+1/ratio)/2
   phases=[delta_lo,delta_hi]
   phases+= [j*mp.pi/2 for j in range(int(mp.ceil(delta_lo/(mp.pi/2))),int(mp.floor(delta_hi/(mp.pi/2)))+1)]
   vals=[1-A*mp.sin(t)**2 for t in phases]
   if cl==0:assert max(map(abs,vals))<1,(i,a,vals)
   elif cl==2:assert max(vals)<-1,(i,a,vals)
   else:raise AssertionError('unexpected positive gap in ideal bilayer')
   checks+=len(vals)
  # Additional independent exact binary-parameter complex-matrix probe
  # including five interior locations, no completeness claim for general stack.
  for j in range(7):
   w=l+(h-l)*j/6;v=tr(w)
   if cl==0:assert abs(v)<1,(i,a,w,v)
   elif cl==1:assert v>1
   else:assert v<-1
   assert float(a[6])-1e-12*max(1,abs(float(v)))<=float(v)<=float(a[7])+1e-12*max(1,abs(float(v))),(i,a,w,v)
   checks+=1
  if cl in (1,2):gaps+=1
 for a in bs:
  l,h=float(a[2]),float(a[3]);target=int(a[4]);left=int(a[5]);dl=tr(l)-target;dh=tr(h)-target
  assert dl*dh<0,(i,a,dl,dh)
  assert (abs(tr(l))>1)==bool(left)
  brackets+=1
 # For ideal quarter-wave exact roots, check coverage of every above-tolerance
 # gap root in the resolved fine scans; no blanket inference for other fixtures.
 found=expected=0;max_bracket=0
 if kind==0:
  A=1+(ratio+1/ratio)/2
  if A>2+mp.mpf('1e-12'):
   a=mp.asin(mp.sqrt(2/A));p0=mp.pi*mp.mpf(float(650e-9))/2
   roots=[]
   for order in range(16):
    for delta in (order*mp.pi+a,(order+1)*mp.pi-a):
     root=p0/delta
     if lo<root<hi:roots.append(root)
   expected=len(roots)
   found=sum(any(mp.mpf(float(b[2]))<=root<=mp.mpf(float(b[3])) for b in bs) for root in roots)
   if width<=1e-8:assert found==expected,(i,expected,found)
   if coarse==0 and nb>0:missed+=1
 if bs:max_bracket=max(math.log1p((float(b[3])-float(b[2]))/float(b[2])) for b in bs)
 if kind in (1,4):assert not bs and all(int(a[4]) not in (1,2) for a in it)
 metrics.append([i,kind,float(ratio),width,budget,evaluations,count,nb,uw,coarse,same,expected,found,max_bracket])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(metrics)
print(f'scans={len(metrics)} samples={sample_checks} exact_extrema_and_probes={checks} bracket_crossings={brackets} screened_gap_intervals={gaps} unresolved_intervals={unresolved} coarse_missed_gap_scans={missed}')
assert len(metrics)==36 and brackets>40 and missed>0
