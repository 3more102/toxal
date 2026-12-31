# Independent exact reference mass spectrum and high-precision spectral envelope.
import sympy as s, mpmath as mp, math, csv
mp.mp.dps=80
g=[s.Matrix([-1,-1,-1]),s.Matrix([1,0,0]),s.Matrix([0,1,0]),s.Matrix([0,0,1])]
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
q=lambda i,j:s.Rational(1+(i==j),120)
M=s.Matrix([[q(a,c)*g[b].dot(g[d])-q(a,d)*g[b].dot(g[c])-q(b,c)*g[a].dot(g[d])+q(b,d)*g[a].dot(g[c])for c,d in E]for a,b in E])
ev=M.eigenvals();assert ev=={s.Rational(1,6):1,s.Rational(1,24):4,s.Rational(1,60):1}
print("exact reference eigenvalues",ev)
maxrel=0.;checks=0
with open('analytic_controls.csv','w')as f:
 w=csv.writer(f);w.writerow(['tau','frequency','normalized_argmax','analytic_gain','float_gain','relative_difference'])
 for t_exp in range(-12,13):
  tau=10.**t_exp;t=mp.mpf(tau)
  for k in [1e-4,1.,1e4]:
   s0=mp.sqrt(4+t*t);x=s0-1;g0=mp.sqrt(x+1)/(mp.mpf(k)*mp.sqrt((x-1)**2+t*t))
   f0=math.hypot(2.,tau);delta=tau*(tau/(f0+2));v=math.sqrt(f0)/(k*math.hypot(delta,tau))
   rel=float(abs(mp.mpf(v)-g0)/g0);maxrel=max(maxrel,rel)
   w.writerow([tau,k,str(x),str(g0),v,rel])
   assert rel<5e-15
   for j in range(-12,13):
    y=mp.mpf(10)**j
    candidate=mp.sqrt(y+1)/(mp.mpf(k)*mp.sqrt((y-1)**2+t*t))
    assert candidate <= g0*(1+mp.mpf('1e-65'));checks+=1
print("75 gain evaluations and",checks,"high-precision spectrum controls; maximum relative error",maxrel)
