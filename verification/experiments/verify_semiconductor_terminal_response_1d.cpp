#include "toxal/physics/semiconductor_terminal_response_1d.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string>
using namespace toxal::physics;
constexpr double q=1.602176634e-19,kb=1.380649e-23,eps0=8.8541878128e-12;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::string path=argv[1];std::ofstream cases(path+"/cases.csv"),nodes(path+"/nodes.csv"),faces(path+"/faces.csv"),fd(path+"/finite_difference.csv");
 if(!cases||!nodes||!faces||!fd)return 3;
 for(auto* f:{&cases,&nodes,&faces,&fd})*f<<std::setprecision(17);
 cases<<"id,kind,L,A,n,T,ni,er,length,vt,ld,left,right,iterations,residual,ql,qr,edgeql,edgeqr,c00,c01,c10,c11,e00,e01,e10,e11,tres0,tres1,balance,dbal0,dbal1\n";
 nodes<<"id,node,x,doping,V,n,p,rho,t0,t1,drho0,drho1\n";faces<<"id,face,E\n";
 fd<<"id,h_u,col,row,plus,minus,edgeplus,edgeminus,central,edgecentral\n";
 std::size_t id=0;
 auto run=[&](int kind,double L,double A,int n,double T,double ni){
  SemiconductorPoisson1DProblem p;p.relative_permittivity=11.7;p.temperature_K=T;p.intrinsic_density_per_m3=ni;
  const double eps=eps0*p.relative_permittivity,vt=kb*T/q,ld=std::sqrt(eps*vt/(2*q*ni));
  p.length_m=L*ld;p.left_potential_V=0.;p.right_potential_V=0.;
  for(int i=0;i<=n;++i){double x=double(i)/n,d=0.;
   if(kind==2)d=A*std::tanh((x-.5)*12.);
   if(kind==3)d=A*std::sin(2*std::numbers::pi*x);
   p.net_doping_per_m3.push_back(2*ni*d);
  }
  if(kind==1){p.left_potential_V=A*vt;p.right_potential_V=4*vt*std::atanh(std::tanh(A/4)*std::exp(-L));}
  if(kind==2||kind==3){p.left_potential_V=1.5*vt;p.right_potential_V=-.75*vt;}
  SemiconductorPoisson1DOptions o;o.relative_tolerance=1e-12;
  const auto r=solve_semiconductor_terminal_response_1d(p,o);const auto& s=r.equilibrium;
  cases<<id<<','<<kind<<','<<L<<','<<A<<','<<n<<','<<T<<','<<ni<<','<<p.relative_permittivity<<','<<p.length_m<<','<<s.thermal_voltage_V<<','<<s.intrinsic_debye_length_m<<','<<*p.left_potential_V<<','<<*p.right_potential_V<<','<<s.newton_iterations<<','<<s.normalized_residual;
  for(double a:r.terminal_charge_C_m2)cases<<','<<a;
  for(double a:r.edge_terminal_charge_C_m2)cases<<','<<a;
  for(auto row:r.capacitance_F_m2)for(double a:row)cases<<','<<a;
  for(auto row:r.edge_capacitance_F_m2)for(double a:row)cases<<','<<a;
  for(double a:r.normalized_tangent_residual)cases<<','<<a;
  cases<<','<<r.charge_balance_defect_C_m2;for(double a:r.derivative_balance_defect_F_m2)cases<<','<<a;cases<<'\n';
  for(std::size_t j=0;j<s.potential_V.size();++j){nodes<<id<<','<<j<<','<<s.coordinates_m[j]<<','<<p.net_doping_per_m3[j]<<','<<s.potential_V[j]<<','<<s.electron_density_per_m3[j]<<','<<s.hole_density_per_m3[j]<<','<<s.charge_C_per_m3[j];for(double a:r.potential_sensitivity[j])nodes<<','<<a;for(double a:r.charge_density_sensitivity_F_m3[j])nodes<<','<<a;nodes<<'\n';}
  for(std::size_t j=0;j<s.face_electric_field_V_per_m.size();++j)faces<<id<<','<<j<<','<<s.face_electric_field_V_per_m[j]<<'\n';
  const double dx=p.length_m/n;
  const auto terminal=[&](const SemiconductorPoisson1DProblem& perturbed){
   const auto z=solve_semiconductor_poisson_1d(perturbed,o);
   if(!z.converged)throw std::runtime_error("FD equilibrium missing convergence");
   const std::array<double,2> edge{{eps*z.face_electric_field_V_per_m.front(),-eps*z.face_electric_field_V_per_m.back()}};
   return std::array<std::array<double,2>,2>{{{edge[0]-.5*dx*z.charge_C_per_m3.front(),edge[1]-.5*dx*z.charge_C_per_m3.back()},edge}};
  };
  for(double h_u:{1e-3,1e-4,1e-5})for(int col=0;col<2;++col){
   double h=vt*h_u;auto plus=p,minus=p;
   if(col==0){*plus.left_potential_V+=h;*minus.left_potential_V-=h;}else{*plus.right_potential_V+=h;*minus.right_potential_V-=h;}
   auto vp=terminal(plus),vm=terminal(minus);
   for(int row=0;row<2;++row)fd<<id<<','<<h_u<<','<<col<<','<<row<<','<<vp[0][row]<<','<<vm[0][row]<<','<<vp[1][row]<<','<<vm[1][row]<<','<<(vp[0][row]-vm[0][row])/(2*h)<<','<<(vp[1][row]-vm[1][row])/(2*h)<<'\n';
  }
  ++id;
 };
 for(double L:{.2,1.,2.,5.,10.})for(int n:{16,32,64,128,256,512})run(0,L,0,n,300,1e16);
 for(double A:{-6.,-2.,2.,6.})for(double L:{2.,10.})for(int n:{64,128,256})run(1,L,A,n,300,1e16);
 for(int kind:{2,3})for(double A:{3.,20.})for(double L:{2.,10.})for(int n:{64,128,256})run(kind,L,A,n,300,1e16);
 for(double T:{250.,300.,350.})for(double ni:{1e15,1e16,1e17})run(4,2,0,128,T,ni);
 for(int n:{1024,4096})run(5,2,0,n,300,1e16);
 std::cout<<"native terminal response cases "<<id<<'\n';
}
