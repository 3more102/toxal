"""Independent 100-digit unscaled bidirectional transfer and coherent integral."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];maxentry=maxrelative=maxeig=maxledger=maxrec=0;quads=weak=0
def direct(a,ni,ne):
 def back(E,H,n,u):
  c,si=mp.cos(n*u),mp.sin(n*u)
  return c*E-1j*si/n*H,-1j*n*si*E+c*H
 E,H=mp.mpc(1),mp.mpc(ne);mid={}
 for j in reversed(range(len(a))):
  n,u,_=a[j];mid[j]=back(E,H,n,u/2);E,H=back(E,H,n,u)
 den=E+H/ni;t=2/den;r=(E-H/ni)/den
 # Unit-power incident tangential E has relative amplitude 1/sqrt(ni).
 centers=[(t*mid[j][0]/mp.sqrt(ni),t*mid[j][1]/mp.sqrt(ni)) for j in range(len(a))]
 return r,t*mp.sqrt(ne/ni),centers
def check(native,ref,scale,key):
 global maxentry,maxrelative
 err=abs(native-ref);maxentry=max(maxentry,float(err))
 if scale>mp.mpf('1e-300'):maxrelative=max(maxrelative,float(err/scale))
 assert err<mp.mpf('1e-8')*scale+mp.mpf('1e-323'),(key,err,scale)
for row in rows:
 k=int(row['case']);wl=f(row['wavelength']);ni=f(row['incident']);ne=f(row['exit'])
 a=[(mp.mpc(f(q['nreal']),f(q['nimag'])),2*mp.pi/wl*f(q['width']),q) for q in layers[k]]
 rL,tL,ml=direct(a,ni,ne);rR,tR,mr=direct(a[::-1],ne,ni)
 mr=[(e,-h) for e,h in reversed(mr)] # common physical orientation
 A=D=mp.mpf(0);B=mp.mpc(0)
 for j,(n,u,q) in enumerate(a):
  el,hl=ml[j];er,hr=mr[j];x=n.imag*u;y=n.real*u
  if n.real and n.imag and u:
   sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
   Jc=u/2*(sh+si);Js=u/2*(sh-si)/abs(n)**2
   pref=2*n.real*n.imag
   Al=pref*(abs(el)**2*Jc+abs(hl)**2*Js)
   Ar=pref*(abs(er)**2*Jc+abs(hr)**2*Js)
   C=pref*(mp.conj(el)*er*Jc+mp.conj(hl)*hr*Js)
   # Any tiny imaginary cross residual is retained in independent complex math.
   if k%7==0 and j==0 and u<30:
    zamp=mp.exp(1j*mp.mpf('.7'))/mp.sqrt(2);lamp=1/mp.sqrt(2)
    def density(z):return abs((lamp*el+zamp*er)*mp.cos(n*z)+1j*(lamp*hl+zamp*hr)/n*mp.sin(n*z))**2
    quad=pref*mp.quad(density,[-u/2,0,u/2]);expect=Al/2+Ar/2+2*mp.re(mp.conj(lamp)*C*zamp)
    assert abs(quad-expect)<mp.mpf('1e-55')*max(Al,Ar),(k,'quadrature')
    quads+=1
  else:Al=Ar=mp.mpf(0);C=mp.mpc(0)
  scale=max(Al,Ar)
  check(f(q['left']),Al,scale,(k,j,'left'));check(f(q['right']),Ar,scale,(k,j,'right'))
  check(mp.mpc(f(q['cross_real']),f(q['cross_imag'])),C,scale,(k,j,'cross'))
  A+=Al;D+=Ar;B+=C
  out.append([k,j,float(Al),float(Ar),float(C.real),float(C.imag)])
 scale=max(A,D)
 check(f(row['left']),A,scale,(k,'left'));check(f(row['right']),D,scale,(k,'right'))
 check(mp.mpc(f(row['cross_real']),f(row['cross_imag'])),B,scale,(k,'cross'))
 eigmax=(A+D+mp.sqrt((A-D)**2+4*abs(B)**2))/2
 eigmin=(A*D-abs(B)**2)/eigmax if eigmax else 0
 if eigmin<0:
  assert abs(eigmin)<mp.mpf('1e-70')*scale;eigmin=0
 check(f(row['min']),eigmin,scale,(k,'min'));check(f(row['max']),eigmax,scale,(k,'max'))
 maxeig=max(maxeig,float(abs(f(row['min'])-eigmin)),float(abs(f(row['max'])-eigmax)))
 assert abs(tL-tR)<mp.mpf('1e-70')
 assert max(abs(A-(1-abs(rL)**2-abs(tL)**2)),abs(D-(1-abs(rR)**2-abs(tR)**2)),abs(B+mp.conj(rL)*tR+mp.conj(tL)*rR))<mp.mpf('1e-60'),(k,'ledger')
 maxledger=max(maxledger,float(row['ledger']));maxrec=max(maxrec,float(row['reciprocity']))
 if A>0 and float(A)>0 and float(row['subtraction_left'])<=0:weak+=1
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','layer','left','right','cross_real','cross_imag']);wr.writerows(out)
print(len(rows),'cases',len(out),'layer rows',quads,'coherent quadratures',weak,'weak loss cases missed by linear subtraction',maxentry,'max absolute Gram/eigen error',maxrelative,'max scale-relative error',maxeig,'max eigen error',maxledger,'native ledger',maxrec,'native reciprocity')
