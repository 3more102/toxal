import csv,sys,collections
import mpmath as mp
mp.mp.dps=80
out=[];errors=collections.defaultdict(list)
for x in csv.reader(open(sys.argv[1])):
 n,d1,d2,edge,offset,lo,hi,w,band,rep,mesh,R,T,rr,ri,tr,ti,bal=map(float,x)
 w=mp.mpf(w);E=mp.mpc(1);D=mp.mpc(0,1)
 for _ in range(int(rep)):
  for a,d in [(mp.mpf(1),mp.mpf(d2)),(mp.mpf(n),mp.mpf(d1))]:
   u=2*mp.pi*a*d/w;c,s=mp.cos(u),mp.sin(u)
   E,D=c*E-s*D/a,a*s*E+c*D
 t=2/(E+D/1j);r=t*E-1
 re=float(abs(mp.mpc(rr,ri)-r));te=float(abs(mp.mpc(tr,ti)-t));rerr=float(abs(mp.mpf(R)-abs(r)**2));terr=float(abs(mp.mpf(T)-abs(t)**2))
 assert abs(bal)<1e-9,(x,bal)
 errors[int(mesh)].append(max(re,te,rerr,terr))
 out.append([n,int(edge),offset,int(band),int(rep),int(mesh),re,te,rerr,terr,bal])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(out)
mx={k:max(v) for k,v in errors.items()}
print('native finite-stack cases',len(out),'max amplitude/power error',mx,'reduction',mx[8]/mx[32])
assert len(out)==48 and mx[8]/mx[32]>10 and mx[32]<.01
