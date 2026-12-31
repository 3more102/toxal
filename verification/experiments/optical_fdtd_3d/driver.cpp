#include "toxal/physics/optical_fdtd_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace toxal::optics;namespace fs=std::filesystem;using Vec=std::array<double,3>;
constexpr double pi=std::numbers::pi_v<double>;
Vec cross(Vec a,Vec b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double norm(Vec a){return std::hypot(a[0],a[1],a[2]);}
int main(int argc,char**argv){
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream sum(out/"summary.csv"),samples(out/"samples.csv"),dense(out/"dense.csv"),timing(out/"timing.csv");
 for(auto* f:{&sum,&samples,&dense,&timing})*f<<std::setprecision(17);
 sum<<"case,N,geometry,epsilon,C,mx,my,mz,dx,dy,dz,dt,steps,omega_discrete,omega_continuum,E_rms_discrete,H_rms_discrete,E_rms_continuum,H_rms_continuum,E_max_discrete,H_max_discrete,initial_energy,final_energy,initial_divE,final_divE,initial_divH,final_divH\n";
 samples<<"case,i,j,k,Ex,Ey,Ez,Gx,Gy,Gz\n";
 dense<<"case,nx,ny,nz,dx,dy,dz,eps,dt,steps,i,j,k,Ex0,Ey0,Ez0,Gx0,Gy0,Gz0,Ex,Ey,Ez,Gx,Gy,Gz,U0,U1,divE0,divE1,divH0,divH1\n";
 timing<<"case,seconds,cell_steps\n";
 unsigned id=0;
 for(std::size_t N:{8u,16u,32u})for(int geom:{0,1})for(double eps:{1.,2.25})for(double C:{.45,.9})for(Vec m:{Vec{1,1,1},Vec{2,-1,1}}){
  ++id;Vec L=geom?Vec{600e-9,900e-9,1200e-9}:Vec{600e-9,600e-9,600e-9};Vec dx{},theta{},kap{},cont{};
  for(std::size_t a=0;a<3;++a){dx[a]=L[a]/static_cast<double>(N);theta[a]=2*pi*m[a]/static_cast<double>(N);}
  double dt=C*std::sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
  for(std::size_t a=0;a<3;++a){
   const double sa=optical_speed_of_light*dt/dx[a];kap[a]=sa*std::sin(theta[a]/2);cont[a]=sa*theta[a];
  }
  const double w=2*std::asin(norm(kap)/std::sqrt(eps)),wc=norm(cont)/std::sqrt(eps);
  const auto steps=static_cast<std::size_t>(std::lround(2*pi/wc));
  Vec direction=kap;for(auto& a:direction)a/=norm(kap);
  Vec ev=cross(direction,{.2,.7,1.});double en=norm(ev);for(auto& a:ev)a/=en;Vec hv=cross(direction,ev);for(auto& a:hv)a*=std::sqrt(eps);
  OpticalFdtd3DGrid grid{{N,N,N},dx,eps};
  OpticalFdtd3DState v;for(auto& x:v.electric)x.resize(N*N*N);for(auto& x:v.scaled_magnetic_half)x.resize(N*N*N);
  for(std::size_t k=0;k<N;++k)for(std::size_t j=0;j<N;++j)for(std::size_t i=0;i<N;++i){
   const auto p=i+N*(j+N*k);const double ph=theta[0]*static_cast<double>(i)+theta[1]*static_cast<double>(j)+theta[2]*static_cast<double>(k);
   for(std::size_t a=0;a<3;++a){
    const auto b=(a+1)%3,c=(a+2)%3;
    v.electric[a][p]=ev[a]*std::cos(ph+theta[a]/2);
    v.scaled_magnetic_half[a][p]=hv[a]*std::cos(ph+(theta[b]+theta[c])/2+w/2);
   }
  }
  auto t=std::chrono::steady_clock::now();
  const auto r=solve_optical_fdtd_3d_periodic(grid,dt,v,steps);
  double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  double ee=0,hh=0,ec=0,hc=0,em=0,hm=0;
  for(std::size_t k=0;k<N;++k)for(std::size_t j=0;j<N;++j)for(std::size_t i=0;i<N;++i){
   const auto p=i+N*(j+N*k);const double ph=theta[0]*static_cast<double>(i)+theta[1]*static_cast<double>(j)+theta[2]*static_cast<double>(k);
   for(std::size_t a=0;a<3;++a){
    const auto b=(a+1)%3,c=(a+2)%3;
    const double e=r.state.electric[a][p],h=r.state.scaled_magnetic_half[a][p];
    const double ed=e-ev[a]*std::cos(ph+theta[a]/2-w*static_cast<double>(steps));
    const double hd=h-hv[a]*std::cos(ph+(theta[b]+theta[c])/2-w*(static_cast<double>(steps)-.5));
    const double ecd=e-ev[a]*std::cos(ph+theta[a]/2-wc*static_cast<double>(steps));
    const double hcd=h-hv[a]*std::cos(ph+(theta[b]+theta[c])/2-wc*(static_cast<double>(steps)-.5));
    ee+=ed*ed;hh+=hd*hd;ec+=ecd*ecd;hc+=hcd*hcd;em=std::max(em,std::abs(ed));hm=std::max(hm,std::abs(hd));
   }
   // Deterministic 8x8x8 lattice from each actual native field; VTK below
   // also stores every fine-grid component for a representative case.
   if(i%(N/8)==0&&j%(N/8)==0&&k%(N/8)==0){
    samples<<id<<','<<i<<','<<j<<','<<k;
    for(auto& c:r.state.electric)samples<<','<<c[p];
    for(auto& c:r.state.scaled_magnetic_half)samples<<','<<c[p];
    samples<<'\n';
   }
  }
  const double count=static_cast<double>(3*N*N*N);
  sum<<id<<','<<N<<','<<geom<<','<<eps<<','<<C<<','<<m[0]<<','<<m[1]<<','<<m[2]<<','<<dx[0]<<','<<dx[1]<<','<<dx[2]<<','<<dt<<','<<steps<<','<<w<<','<<wc<<','<<std::sqrt(ee/count)<<','<<std::sqrt(hh/count)<<','<<std::sqrt(ec/count)<<','<<std::sqrt(hc/count)<<','<<em<<','<<hm<<','<<r.initial.modified_energy<<','<<r.final.modified_energy<<','<<r.initial.max_scaled_electric_flux_divergence<<','<<r.final.max_scaled_electric_flux_divergence<<','<<r.initial.max_scaled_magnetic_divergence<<','<<r.final.max_scaled_magnetic_divergence<<'\n';
  timing<<id<<','<<seconds<<','<<N*N*N*steps<<'\n';
  if(N==32&&geom==1&&eps==2.25&&C==.9&&m[0]==1){
   std::ofstream vtk(out/"vector_mode.vtk");vtk<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nNative 3D Yee component samples at staggered offsets, index anchor coordinates\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS "<<N<<' '<<N<<' '<<N<<"\nORIGIN 0 0 0\nSPACING "<<dx[0]<<' '<<dx[1]<<' '<<dx[2]<<"\nPOINT_DATA "<<N*N*N<<'\n';
   const char* tags[]={"Ex_edge","Ey_edge","Ez_edge","Gx_face","Gy_face","Gz_face"};
   for(std::size_t a=0;a<6;++a){vtk<<"SCALARS "<<tags[a]<<" double 1\nLOOKUP_TABLE default\n";for(auto q:a<3?r.state.electric[a]:r.state.scaled_magnetic_half[a-3])vtk<<q<<'\n';}
  }
 }
 unsigned dc=0;
 for(auto shape:{std::array<std::size_t,3>{2,2,2},std::array<std::size_t,3>{2,3,4},std::array<std::size_t,3>{3,3,2}})for(double eps:{1.,2.25})for(double C:{.2,.7,.97}){
  ++dc;Vec dx{9e-9,14e-9,22e-9};double dt=C*std::sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
  const auto [nx,ny,nz]=shape;std::size_t count=nx*ny*nz;OpticalFdtd3DGrid g{shape,dx,eps};OpticalFdtd3DState q;
  for(std::size_t a=0;a<3;++a){q.electric[a].resize(count);q.scaled_magnetic_half[a].resize(count);for(std::size_t p=0;p<count;++p){q.electric[a][p]=std::sin(.29*static_cast<double>(p)+.41*static_cast<double>(a+1));q.scaled_magnetic_half[a][p]=std::cos(.37*static_cast<double>(p)+.23*static_cast<double>(a+1));}}
  const auto r=solve_optical_fdtd_3d_periodic(g,dt,q,37);
  for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
   auto p=i+nx*(j+ny*k);dense<<dc<<','<<nx<<','<<ny<<','<<nz<<','<<dx[0]<<','<<dx[1]<<','<<dx[2]<<','<<eps<<','<<dt<<",37,"<<i<<','<<j<<','<<k;
   for(auto& a:q.electric)dense<<','<<a[p];for(auto& a:q.scaled_magnetic_half)dense<<','<<a[p];
   for(auto& a:r.state.electric)dense<<','<<a[p];for(auto& a:r.state.scaled_magnetic_half)dense<<','<<a[p];
   dense<<','<<r.initial.modified_energy<<','<<r.final.modified_energy<<','<<r.initial.max_scaled_electric_flux_divergence<<','<<r.final.max_scaled_electric_flux_divergence<<','<<r.initial.max_scaled_magnetic_divergence<<','<<r.final.max_scaled_magnetic_divergence<<'\n';
  }
 }
 std::cout<<id<<" native full-vector mode cases and "<<dc<<" arbitrary-state cases\n";
}
