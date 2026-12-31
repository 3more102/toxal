#include "toxal/physics/optical_fdtd_pml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;using Vec=std::array<double,3>;namespace fs=std::filesystem;
constexpr double pi=std::numbers::pi_v<double>,lambda=600e-9;
Vec cross(Vec a,Vec b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double norm(Vec a){return std::hypot(a[0],a[1],a[2]);}
OpticalPml3DState blank(std::size_t n){
 OpticalPml3DState q;for(std::size_t a=0;a<3;++a)for(std::size_t b=0;b<2;++b){q.electric[a][b].resize(n);q.scaled_magnetic_half[a][b].resize(n);}return q;
}
struct Mode{Vec theta;double w,weight;std::array<std::array<double,2>,3> e,h;};
Mode make_mode(Vec theta,Vec s,double eps,Vec pol,double weight){
 Vec kap{};for(int a=0;a<3;++a)kap[a]=s[a]*sin(theta[a]/2);
 double q=norm(kap),sw=q/sqrt(eps),w=2*asin(sw);
 Vec direction=kap;for(auto& x:direction)x/=q;
 Vec ev=pol;double proj=0;for(int a=0;a<3;++a)proj+=ev[a]*direction[a];
 for(int a=0;a<3;++a)ev[a]-=proj*direction[a];double en=norm(ev);for(auto& x:ev)x/=en;
 Vec hv=cross(direction,ev);for(auto& x:hv)x*=sqrt(eps);
 Mode mode{theta,w,weight,{},{}};
 for(int a=0;a<3;++a){int b=(a+1)%3,c=(a+2)%3;
  mode.e[a]={-kap[b]*hv[c]/(eps*sw),kap[c]*hv[b]/(eps*sw)};
  mode.h[a]={kap[b]*ev[c]/sw,-kap[c]*ev[b]/sw};
 }
 return mode;
}
OpticalPml3DState field(const OpticalFdtd3DGrid& g,const std::vector<Mode>& modes,Vec center,double t){
 auto [nx,ny,nz]=g.shape;auto state=blank(nx*ny*nz);double W=0;for(auto m:modes)W+=m.weight;
 for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
  auto p=i+nx*(j+ny*k);
  for(const auto& m:modes){
   const double phase=m.theta[0]*(static_cast<double>(i)-center[0])+m.theta[1]*(static_cast<double>(j)-center[1])+m.theta[2]*(static_cast<double>(k)-center[2]);
   for(int a=0;a<3;++a){
    int b=(a+1)%3,c=(a+2)%3;
    double e=m.weight/W*cos(phase+m.theta[a]/2-m.w*t),h=m.weight/W*cos(phase+(m.theta[b]+m.theta[c])/2-m.w*(t-.5));
    for(int q=0;q<2;++q){state.electric[a][q][p]+=m.e[a][q]*e;state.scaled_magnetic_half[a][q][p]+=m.h[a][q]*h;}
   }
  }
 }
 return state;
}
double interior(const OpticalFdtd3DGrid& g,const OpticalFdtd3DState& q,const std::array<std::size_t,3>& p){
 const auto [nx,ny,nz]=g.shape;long double total=0;
 for(std::size_t k=p[2];k<nz-p[2];++k)for(std::size_t j=p[1];j<ny-p[1];++j)for(std::size_t i=p[0];i<nx-p[0];++i){
  auto id=i+nx*(j+ny*k);for(int a=0;a<3;++a)total+=g.relative_permittivity*q.electric[a][id]*q.electric[a][id]+q.scaled_magnetic_half[a][id]*q.scaled_magnetic_half[a][id];
 }
 return static_cast<double>(total);
}
int main(int argc,char**argv){
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),history(out/"history.csv"),samples(out/"samples.csv"),dense(out/"dense.csv"),corner(out/"corner.csv"),timing(out/"timing.csv");
 for(auto f:{&summary,&history,&samples,&dense,&corner,&timing})*f<<std::setprecision(17);
 summary<<"case,ppw,angle,C,thick,rate_dt,nx,ny,nz,dx,dy,dz,dt,eps,center,steps,early_step,initial_proxy,final_proxy,early_interior,early_expected,early_error_rms,final_interior,final_expected,final_difference_relative,peak_split,initial_peak\n";
 history<<"case,step,total_relative,interior_relative,peak_split\n";
 samples<<"case,stage,i,j,k,Ex,Ey,Ez,Gx,Gy,Gz\n";
 dense<<"case,nx,ny,nz,dx,dy,dz,dt,eps,tx,ty,tz,rx,ry,rz,steps,i,j,k,E00,E01,E10,E11,E20,E21,H00,H01,H10,H11,H20,H21,F00,F01,F10,F11,F20,F21,J00,J01,J10,J11,J20,J21,U0,U1,peak\n";
 corner<<"case,N,thickness,rate_dt,step,energy_relative,interior_relative,peak_split\n";
 timing<<"case,type,seconds,cell_steps\n";
 unsigned id=0;
 for(unsigned ppw:{8u,12u,16u})for(unsigned oblique:{0u,1u})for(double C:{.6,.85})for(unsigned width:{1u,2u}){
  ++id;const std::size_t thick=width*ppw,nx=12*ppw+2*thick,ny=oblique?8:2,nz=2;
  const double dx=lambda/ppw,dy=oblique?2*lambda/ny:dx,dz=dx,eps=2.25;
  const double dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx,1/dy,1/dz));
  const Vec s{optical_speed_of_light*dt/dx,optical_speed_of_light*dt/dy,optical_speed_of_light*dt/dz};
  const OpticalFdtd3DGrid g{{nx,ny,nz},{dx,dy,dz},eps};
  const OpticalPml3DProfile profile{{thick,0,0},{.8/dt,0,0},3};
  const double theta0=2*pi/ppw,ty=oblique?2*pi/ny:0,sigma=.65*ppw;
  const Vec center{static_cast<double>(thick+4*ppw),0,0};
  std::vector<Mode> modes;for(int m=-48;m<=48;++m){
   const double theta=theta0+(m/48.)*4/sigma;double weight=exp(-.5*pow(sigma*(theta-theta0),2));
   modes.push_back(make_mode({theta,ty,0},s,eps,{0,0,1},weight));
  }
  const double w0=2*asin(std::hypot(s[0]*sin(theta0/2),s[1]*sin(ty/2))/sqrt(eps));
  const double gv=s[0]*s[0]*sin(theta0)/(eps*sin(w0));
  const int steps=static_cast<int>(lround(12*ppw/gv)),early=static_cast<int>(lround(2*ppw/gv));
  auto state=field(g,modes,center,0);
  auto initial=combine_optical_pml_3d(state);double inner0=interior(g,initial,profile.thickness_cells);
  const auto pre=solve_optical_fdtd_pml_3d(g,dt,profile,state,0);
  history<<id<<",0,1,1,"<<pre.initial_max_split<<'\n';
  auto t=std::chrono::steady_clock::now();
  auto e=solve_optical_fdtd_pml_3d(g,dt,profile,state,static_cast<std::size_t>(early));
  double spent=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  auto early_state=combine_optical_pml_3d(e.state);auto early_ref=combine_optical_pml_3d(field(g,modes,center,early));
  double early_in=interior(g,early_state,profile.thickness_cells)/inner0,early_exp=interior(g,early_ref,profile.thickness_cells)/inner0;
  long double err=0,den=0;
  for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=thick;i<nx-thick;++i){
   auto p=i+nx*(j+ny*k);for(int a=0;a<3;++a){double de=early_state.electric[a][p]-early_ref.electric[a][p],dh=early_state.scaled_magnetic_half[a][p]-early_ref.scaled_magnetic_half[a][p];err+=eps*de*de+dh*dh;den+=eps*early_ref.electric[a][p]*early_ref.electric[a][p]+early_ref.scaled_magnetic_half[a][p]*early_ref.scaled_magnetic_half[a][p];}
  }
  history<<id<<','<<early<<','<<e.final_energy_proxy/pre.initial_energy_proxy<<','<<early_in<<','<<e.peak_max_split<<'\n';
  double peak=e.peak_max_split;int done=early;double prox=0;OpticalPml3DState cur=std::move(e.state);
  for(int k=1;k<=10;++k){
   int next=early+(steps-early)*k/10;t=std::chrono::steady_clock::now();
   auto r=solve_optical_fdtd_pml_3d(g,dt,profile,cur,static_cast<std::size_t>(next-done));
   spent+=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
   peak=std::max(peak,r.peak_max_split);prox=r.final_energy_proxy;cur=std::move(r.state);done=next;
   auto v=combine_optical_pml_3d(cur);
   history<<id<<','<<done<<','<<prox/pre.initial_energy_proxy<<','<<interior(g,v,profile.thickness_cells)/inner0<<','<<peak<<'\n';
  }
  auto final=combine_optical_pml_3d(cur);auto ref=combine_optical_pml_3d(field(g,modes,center,steps));
  double in_final=interior(g,final,profile.thickness_cells)/inner0,exp_final=interior(g,ref,profile.thickness_cells)/inner0;
  long double ferr=0;
  for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=thick;i<nx-thick;++i){
   auto p=i+nx*(j+ny*k);for(int a=0;a<3;++a){double de=final.electric[a][p]-ref.electric[a][p],dh=final.scaled_magnetic_half[a][p]-ref.scaled_magnetic_half[a][p];ferr+=eps*de*de+dh*dh;}
  }
  summary<<id<<','<<ppw<<','<<oblique<<','<<C<<','<<thick<<",0.8,"<<nx<<','<<ny<<','<<nz<<','<<dx<<','<<dy<<','<<dz<<','<<dt<<','<<eps<<','<<center[0]<<','<<steps<<','<<early<<','<<pre.initial_energy_proxy<<','<<prox<<','<<early_in<<','<<early_exp<<','<<sqrt(static_cast<double>(err/den))<<','<<in_final<<','<<exp_final<<','<<static_cast<double>(ferr/inner0)<<','<<peak<<','<<pre.initial_max_split<<'\n';
  timing<<id<<",pulse,"<<spent<<','<<nx*ny*nz*static_cast<std::size_t>(steps)<<'\n';
  for(unsigned stage=0;stage<3;++stage){const auto& v=stage==0?initial:stage==1?early_state:final;
   for(std::size_t i=0;i<nx;++i){auto p=i;samples<<id<<','<<stage<<','<<i<<",0,0";for(int a=0;a<3;++a)samples<<','<<v.electric[a][p];for(int a=0;a<3;++a)samples<<','<<v.scaled_magnetic_half[a][p];samples<<'\n';}
  }
 }
 // Genuine all-axis corner packet, three positive Fourier directions,
 // independent dense matrix audit below addresses the complete split update.
 unsigned cid=0;
 for(unsigned thick:{0u,4u,6u}){
  ++cid;constexpr std::size_t N=24;double dx=lambda/8,eps=2.25;
  const double dt=.7*sqrt(eps)*dx/(optical_speed_of_light*sqrt(3.));
  const Vec s{optical_speed_of_light*dt/dx,optical_speed_of_light*dt/dx,optical_speed_of_light*dt/dx};
  const OpticalFdtd3DGrid g{{N,N,N},{dx,dx,dx},eps};double rate=thick?.65/dt:0;
  const OpticalPml3DProfile pr{{thick,thick,thick},{rate,rate,rate},3};
  std::vector<Mode> modes;for(int a=1;a<=7;++a)for(int b=1;b<=7;++b)for(int c=1;c<=7;++c){
   double weight=exp(-.5*((a-4.)*(a-4.)+(b-4.)*(b-4.)+(c-4.)*(c-4.))/(1.45*1.45));
   modes.push_back(make_mode({2*pi*a/N,2*pi*b/N,2*pi*c/N},s,eps,{.2,.7,1.},weight));
  }
  auto state=field(g,modes,{12,12,12},0);
  auto pre=solve_optical_fdtd_pml_3d(g,dt,pr,state,0);double inner0=interior(g,combine_optical_pml_3d(state),{thick,thick,thick});double peak=pre.initial_max_split;
  double elapsed=0;unsigned done=0;
  corner<<cid<<','<<N<<','<<thick<<','<<(thick?.65:0)<<",0,1,1,"<<peak<<'\n';
  for(unsigned steps:{20u,40u,80u,120u,200u,600u}){
   if(steps==600&&thick!=6)break;
   auto t=std::chrono::steady_clock::now();auto r=solve_optical_fdtd_pml_3d(g,dt,pr,state,steps-done);
   elapsed+=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();done=steps;peak=std::max(peak,r.peak_max_split);state=std::move(r.state);
   corner<<cid<<','<<N<<','<<thick<<','<<(thick?.65:0)<<','<<steps<<','<<r.final_energy_proxy/pre.initial_energy_proxy<<','<<interior(g,combine_optical_pml_3d(state),{thick,thick,thick})/inner0<<','<<peak<<'\n';
  }
  timing<<cid<<",corner,"<<elapsed<<','<<N*N*N*done<<'\n';
  if(thick==6){
   const auto v=combine_optical_pml_3d(state);
   std::ofstream vtk(out/"corner_final.vtk");vtk<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nPML corner packet final staggered component samples\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS "<<N<<' '<<N<<' '<<N<<"\nORIGIN 0 0 0\nSPACING "<<dx<<' '<<dx<<' '<<dx<<"\nPOINT_DATA "<<N*N*N<<'\n';
   const char* tags[]={"Ex_edge","Ey_edge","Ez_edge","Gx_face","Gy_face","Gz_face"};
   for(int a=0;a<6;++a){vtk<<"SCALARS "<<tags[a]<<" double 1\nLOOKUP_TABLE default\n";for(double x:a<3?v.electric[a]:v.scaled_magnetic_half[a-3])vtk<<x<<'\n';}
  }
 }
 unsigned dc=0;
 for(auto shape:{std::array<std::size_t,3>{4,4,4},std::array<std::size_t,3>{5,4,3}})for(double C:{.3,.7,.95})for(double rate:{.1,.65}){
  ++dc;auto [nx,ny,nz]=shape;Vec dx{9e-9,14e-9,22e-9};double eps=1.8,dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
  OpticalFdtd3DGrid g{shape,dx,eps};OpticalPml3DProfile pr{{1,1,1},{rate/dt,.8*rate/dt,.5*rate/dt},3};auto q=blank(nx*ny*nz);
  for(int a=0;a<3;++a)for(int b=0;b<2;++b)for(std::size_t p=0;p<nx*ny*nz;++p){q.electric[a][b][p]=.5*sin(.23*p+.17*(a+1)+.4*b);q.scaled_magnetic_half[a][b][p]=.5*cos(.17*p+.24*(a+1)+.4*b);}
  auto r=solve_optical_fdtd_pml_3d(g,dt,pr,q,37);
  for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
   auto p=i+nx*(j+ny*k);
   dense<<dc<<','<<nx<<','<<ny<<','<<nz<<','<<dx[0]<<','<<dx[1]<<','<<dx[2]<<','<<dt<<','<<eps<<",1,1,1,"<<rate<<','<<.8*rate<<','<<.5*rate<<",37,"<<i<<','<<j<<','<<k;
   for(auto& a:q.electric)for(auto& b:a)dense<<','<<b[p];for(auto& a:q.scaled_magnetic_half)for(auto& b:a)dense<<','<<b[p];
   for(auto& a:r.state.electric)for(auto& b:a)dense<<','<<b[p];for(auto& a:r.state.scaled_magnetic_half)for(auto& b:a)dense<<','<<b[p];
   dense<<','<<r.initial_energy_proxy<<','<<r.final_energy_proxy<<','<<r.peak_max_split<<'\n';
  }
 }
 std::cout<<id<<" normal/oblique packets, "<<cid<<" corner, "<<dc<<" arbitrary split state cases\n";
}
