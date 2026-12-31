#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_pml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <string_view>
#include <vector>
using namespace toxal::optics;
using Vec=std::array<double,3>;
namespace fs=std::filesystem;
constexpr double pi=std::numbers::pi_v<double>,wave=600e-9;
struct Mode{double tx,ty,w,weight,hx,hy;};
std::vector<Mode> modes(double tx0,double ty,double sigma,Vec s,double eps) {
 std::vector<Mode> m;double sum=0;
 for(int j=-40;j<=40;++j){
  const double tx=tx0+(j/40.)*3.8/sigma;
  const double x=s[0]*sin(tx/2),y=s[1]*sin(ty/2),norm=std::hypot(x,y);
  const double w=2*asin(norm/sqrt(eps)),weight=exp(-.5*pow(sigma*(tx-tx0),2));
  m.push_back({tx,ty,w,weight,sqrt(eps)*y/norm,-sqrt(eps)*x/norm});sum+=weight;
 }
 for(auto& z:m)z.weight/=sum;
 return m;
}
std::array<double,3> at(const std::vector<Mode>& m,double x,double y,double center,double step) {
 std::array<double,3> q{};
 for(const auto& z:m){
  const double p=z.tx*(x-center)+z.ty*y-z.w*step;
  q[0]+=z.weight*cos(p);
  q[1]+=z.weight*z.hx*cos(p+z.ty/2+z.w/2);
  q[2]+=z.weight*z.hy*cos(p+z.tx/2+z.w/2);
 }
 return q;
}
OpticalFdtd3DState blank(std::size_t count){
 OpticalFdtd3DState q;for(auto& a:q.electric)a.assign(count,0.);for(auto& a:q.scaled_magnetic_half)a.assign(count,0.);return q;
}
OpticalFdtd3DState initial(const OpticalFdtd3DGrid& g,const std::vector<Mode>& m,double center){
 const auto [nx,ny,nz]=g.shape;auto q=blank(nx*ny*nz);
 for(std::size_t y=0;y<ny;++y)for(std::size_t x=0;x<nx;++x){
  auto a=at(m,x,y,center,0.);
  for(std::size_t z=0;z<nz;++z){auto p=x+nx*(y+ny*z);q.electric[2][p]=a[0];q.scaled_magnetic_half[0][p]=a[1];q.scaled_magnetic_half[1][p]=a[2];}
 }
 return q;
}
double energy(const OpticalFdtd3DGrid& g,const OpticalFdtd3DState& q,std::size_t border=0){
 const auto[nx,ny,nz]=g.shape;long double u=0;
 for(std::size_t y=0;y<ny*nz;++y)for(std::size_t x=border;x<nx-border;++x){
  auto p=x+nx*y;for(unsigned a=0;a<3;++a){long double e=q.electric[a][p],h=q.scaled_magnetic_half[a][p];u+=g.relative_permittivity*e*e+h*h;}
 }
 return static_cast<double>(u*.5L*g.spacing_m[0]*g.spacing_m[1]*g.spacing_m[2]);
}
// At monitor i in undamped interior, time-centre Hy from Faraday's law,
// then space-centre the two neighbouring magnetic faces around Ez.
std::array<double,3> flux(const OpticalFdtd3DGrid& g,const OpticalFdtd3DState& q,
 const std::vector<Mode>& m,double center,std::size_t i,double step,double sx) {
 const auto [nx,ny,nz]=g.shape;double incident=0,total=0,difference=0;
 for(std::size_t y=0;y<ny;++y){
  const auto p=i+nx*y;const auto& E=q.electric[2];const auto& H=q.scaled_magnetic_half[1];
  const double ez=E[p],hy=(H[p-1]+H[p])*.5+sx*(E[p+1]-E[p-1])*.25;
  const auto a=at(m,i,y,center,step),b=at(m,i-1,y,center,step),c=at(m,i+1,y,center,step);
  const double er=a[0],hr=(b[2]+a[2])*.5+sx*(c[0]-b[0])*.25;
  incident-=er*hr;total-=ez*hy;difference-=(ez-er)*(hy-hr);
 }
 return {incident/ny,total/ny,difference/ny};
}
int main(int argc,char**argv) {
 if(argc<2)return 2;fs::path out=argv[1];fs::create_directories(out);
 const bool refinement=argc>2&&std::string_view(argv[2])=="refine";
 const bool quick=argc>2&&!refinement;
 std::ofstream summary(out/"summary.csv"),history(out/"monitor.csv"),samples(out/"samples.csv"),dense(out/"dense.csv"),late(out/"late.csv"),timing(out/"timing.csv");
 for(auto*f:{&summary,&history,&samples,&dense,&late,&timing})*f<<std::setprecision(17);
 summary<<"id,method,ppw,angle,group_angle,C,eps,thick,nx,ny,nz,dx,dy,dz,dt,tx,ty,sigma,center,monitor,steps,stride,rate,alpha,kappa,incident_flux_integral,backward_diff_flux_integral,forward_diff_flux_integral,monitor_reflection_fraction,energy_final_fraction,interior_final_fraction,peak_field,peak_memory\n";
 history<<"id,step,incident_exact,total,reference_difference\n";samples<<"id,stage,i,Ez,Gx,Gy\n";
 dense<<"id,nx,ny,nz,dx,dy,dz,dt,eps,C,rate,alpha,kappa,steps,i,j,k";
 for(auto p:{"E","H","F","J"})for(int a=0;a<3;++a)dense<<','<<p<<a;
 for(auto p:{"A","B","U","V"})for(int a=0;a<3;++a)for(int b=0;b<2;++b)dense<<','<<p<<a<<b;
 dense<<"\n";
 late<<"id,N,C,eps,step,total_relative,peak_field,peak_memory\n";
 timing<<"id,mode,seconds,cell_steps\n";
 unsigned id=0;
 // Cases intentionally include near-grazing incidence. Monitor flux is a
 // directional diagnostic, not the total reflected field energy.
 for(unsigned ppw:{8u,12u,16u})for(unsigned angle:{0u,45u,70u})for(unsigned width:{1u,2u})for(unsigned method:{0u,1u,2u}) {
  if((quick&&(ppw!=8||width!=1))||(!quick&&width==2&&ppw!=8)||
    (refinement&&(angle!=0||width!=1||method==0)))continue;
  ++id;double C=refinement?.65:(ppw==12?.85:.65),eps=refinement?2.25:(ppw==16?4.:2.25);
  const double ang=angle*pi/180.,tx=2*pi*cos(ang)/ppw;const std::size_t pitch=static_cast<std::size_t>(ceil(ppw/cos(ang)));
  const double dx=wave/ppw,ty=angle?2*pi/6:0.,dy=angle?sin(ty/2)*dx/(sin(tx/2)*tan(ang)):dx,dz=dx;
  const std::size_t thick=width*ppw,nx=12*pitch+2*thick,ny=angle?6:2,nz=2,monitor=thick+7*pitch;
  const OpticalFdtd3DGrid g{{nx,ny,nz},{dx,dy,dz},eps};
  const double dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx,1/dy,1/dz));
  Vec s{optical_speed_of_light*dt/dx,optical_speed_of_light*dt/dy,optical_speed_of_light*dt/dz};
  const double w=2*asin(std::hypot(s[0]*sin(tx/2),s[1]*sin(ty/2))/sqrt(eps));
  const double gv=s[0]*s[0]*sin(tx)/(eps*sin(w)),gy=s[1]*s[1]*sin(ty)/(eps*sin(w));
  const double group_angle=atan2(gy*dy,gv*dx)*180/pi;
  const double sigma=.80*pitch,center=thick+3*pitch;
  const auto m=modes(tx,ty,sigma,s,eps);const auto q=initial(g,m,center);
  const unsigned stride=ppw==8?3u:4u;
  const unsigned steps=static_cast<unsigned>(ceil(19*pitch/gv/stride))*stride;
  const double scale=refinement?8./ppw:1.;
  const double rate=.65*scale,alpha=method==2?.015*scale:0.,kappa=method==2?1.5:1.;
  OpticalCpml3DProfile p{{thick,0,0},{rate/dt,0,0},{alpha/dt,0,0},{kappa,1,1},3};
  OpticalPml3DProfile old{{thick,0,0},{rate/dt,0,0},3};
  auto cp=initialize_optical_cpml_3d(q);auto sp=split_optical_pml_3d(q);
  OpticalFdtd3DState cur=q;double e0=energy(g,q),i0=energy(g,q,thick);
  double peak=0,mem=0,inc=0,back=0,fwd=0,elapsed=0;
  std::array<double,3> last=flux(g,cur,m,center,monitor,0,s[0]);
  history<<id<<",0,"<<last[0]<<','<<last[1]<<','<<last[2]<<'\n';
  for(unsigned step=stride;step<=steps;step+=stride){
   const auto t=std::chrono::steady_clock::now();
   if(method==0){auto r=solve_optical_fdtd_pml_3d(g,dt,old,sp,stride);sp=std::move(r.state);cur=combine_optical_pml_3d(sp);peak=std::max(peak,r.peak_max_split);}
   else {auto r=solve_optical_fdtd_cpml_3d(g,dt,p,cp,stride);cp=std::move(r.state);cur=cp.field;peak=std::max(peak,r.peak_field);mem=std::max(mem,r.peak_memory);}
   elapsed+=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
   const auto f=flux(g,cur,m,center,monitor,step,s[0]);
   inc+=.5*stride*(std::max(0.,last[0])+std::max(0.,f[0]));
   // Directional residual flux: sign distinguishes returning versus
   // outgoing differences against exact forward spectral reference.
   back+=.5*stride*(std::max(0.,-last[2])+std::max(0.,-f[2]));
   fwd+=.5*stride*(std::max(0.,last[2])+std::max(0.,f[2]));
   history<<id<<','<<step<<','<<f[0]<<','<<f[1]<<','<<f[2]<<'\n';
   last=f;
  }
  summary<<id<<','<<method<<','<<ppw<<','<<angle<<','<<group_angle<<','<<C<<','<<eps<<','<<thick<<','<<nx<<','<<ny<<','<<nz<<','<<dx<<','<<dy<<','<<dz<<','<<dt<<','<<tx<<','<<ty<<','<<sigma<<','<<center<<','<<monitor<<','<<steps<<','<<stride<<','<<rate<<','<<alpha<<','<<kappa<<','<<inc<<','<<back<<','<<fwd<<','<<back/inc<<','<<energy(g,cur)/e0<<','<<energy(g,cur,thick)/i0<<','<<peak<<','<<mem<<'\n';
  timing<<id<<",pulse,"<<elapsed<<','<<nx*ny*nz*steps<<'\n';
  for(unsigned stage:{0u,1u})for(std::size_t i=0;i<nx;++i){const auto& a=stage?cur:q;samples<<id<<','<<stage<<','<<i<<','<<a.electric[2][i]<<','<<a.scaled_magnetic_half[0][i]<<','<<a.scaled_magnetic_half[1][i]<<'\n';}
  summary.flush();timing.flush();
 }
 if(quick||refinement)return 0;
 // Independent update replay: arbitrary fields and nonzero memory only
 // on active damped samples, anisotropic spacing and varied rates.
 unsigned d=0;
 for(auto shape:{std::array<std::size_t,3>{4,5,6},std::array<std::size_t,3>{5,4,3}})for(double C:{.25,.7,.95})for(double rate:{.1,1.3})for(double k:{1.,3.}) {
  ++d;const Vec dx{10e-9,14e-9,18e-9};const double eps=rate>.5?4.:1.2;const auto[nx,ny,nz]=shape;
  double dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
  OpticalFdtd3DGrid g{shape,dx,eps};OpticalCpml3DProfile pr{{1,1,1},{rate/dt,.8*rate/dt,.5*rate/dt},{.06/dt,.04/dt,.02/dt},{k,k,k},3};
  auto q=initialize_optical_cpml_3d(blank(nx*ny*nz));
  for(std::size_t z=0;z<nz;++z)for(std::size_t y=0;y<ny;++y)for(std::size_t x=0;x<nx;++x){
   const std::array<std::size_t,3> xyz{x,y,z};const auto j=x+nx*(y+ny*z);
   for(unsigned a=0;a<3;++a){
    q.field.electric[a][j]=.3*sin(.23*j+.17*(a+1));q.field.scaled_magnetic_half[a][j]=.3*cos(.17*j+.24*(a+1));
    for(unsigned b=0;b<2;++b){const auto axis=(a+b+1)%3;
     if(xyz[axis]==0)q.electric_memory[a][b][j]=.02*sin(.19*j+.4*b);
     if(xyz[axis]==0||xyz[axis]+1==shape[axis])q.magnetic_memory_half[a][b][j]=.02*cos(.13*j+.5*b);
    }
   }
  }
  auto r=solve_optical_fdtd_cpml_3d(g,dt,pr,q,43);
  const auto sub=solve_optical_fdtd_cpml_3d(g,dt,pr,q,17);
  const auto cont=solve_optical_fdtd_cpml_3d(g,dt,pr,sub.state,26);
  if(r.state.field.electric!=cont.state.field.electric||r.state.field.scaled_magnetic_half!=cont.state.field.scaled_magnetic_half||r.state.electric_memory!=cont.state.electric_memory||r.state.magnetic_memory_half!=cont.state.magnetic_memory_half)throw std::runtime_error("CPML restart mismatch");
  for(std::size_t z=0;z<nz;++z)for(std::size_t y=0;y<ny;++y)for(std::size_t x=0;x<nx;++x){const auto j=x+nx*(y+ny*z);
   dense<<d<<','<<nx<<','<<ny<<','<<nz<<','<<dx[0]<<','<<dx[1]<<','<<dx[2]<<','<<dt<<','<<eps<<','<<C<<','<<rate<<",.06,"<<k<<",43,"<<x<<','<<y<<','<<z;
   for(auto f:{&q.field.electric,&q.field.scaled_magnetic_half,&r.state.field.electric,&r.state.field.scaled_magnetic_half})for(auto& a:*f)dense<<','<<a[j];
   for(auto f:{&q.electric_memory,&q.magnetic_memory_half,&r.state.electric_memory,&r.state.magnetic_memory_half})for(auto& a:*f)for(auto& b:a)dense<<','<<b[j];
   dense<<'\n';
  }
 }
 // Long all-axis arbitrary bounded-field check; no unconditional stability claim.
 for(unsigned cid=1;cid<=3;++cid) {
  constexpr std::size_t N=12;Vec dx{wave/10,wave/11,wave/12};double eps=cid==1?1.:2.25,C=cid==3?.95:.7;
  double dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
  OpticalFdtd3DGrid g{{N,N,N},dx,eps};
  OpticalCpml3DProfile pr{{3,3,3},{.65/dt,.65/dt,.65/dt},{.05/dt,.05/dt,.05/dt},{3,3,3},3};
  auto q=blank(N*N*N);
  // Localized smooth divergence-free magnetic curl of scalar A_z, and no
  // E. Non-propagating/divergence content is not described as absorption.
  auto A=[&](int x,int y,int z){
   double r=(x-6.)*(x-6.)+(y-6.)*(y-6.)+(z-6.)*(z-6.);return exp(-r/3.);
  };
  for(int z=0;z<static_cast<int>(N);++z)for(int y=0;y<static_cast<int>(N);++y)for(int x=0;x<static_cast<int>(N);++x){
   auto j=static_cast<std::size_t>(x+N*(y+N*z));q.scaled_magnetic_half[0][j]=A(x,y+1,z)-A(x,y,z);q.scaled_magnetic_half[1][j]=-(A(x+1,y,z)-A(x,y,z))*dx[1]/dx[0];
  }
  auto state=initialize_optical_cpml_3d(q);double e0=energy(g,q),pf=0,pm=0;unsigned prev=0;
  for(unsigned step:{100u,400u,1000u,3000u,6000u}){
   auto t=std::chrono::steady_clock::now();auto r=solve_optical_fdtd_cpml_3d(g,dt,pr,state,step-prev);
   timing<<cid<<",late,"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count()<<','<<N*N*N*(step-prev)<<'\n';
   state=std::move(r.state);prev=step;pf=std::max(pf,r.peak_field);pm=std::max(pm,r.peak_memory);
   late<<cid<<','<<N<<','<<C<<','<<eps<<','<<step<<','<<r.final_energy_proxy/e0<<','<<pf<<','<<pm<<'\n';
  }
 }
 std::cout<<id<<" pulse cases, "<<d<<" dense histories, 3 long-time all-axis cases\n";
}
