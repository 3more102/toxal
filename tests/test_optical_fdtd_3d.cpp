#include "toxal/physics/optical_fdtd_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

using namespace toxal::optics;
using Vec=std::array<double,3>;
Vec cross(const Vec& a,const Vec& b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
double norm(const Vec& a){return std::hypot(a[0],a[1],a[2]);}
void require(bool a,const char* b){if(!a)throw std::runtime_error(b);}
OpticalFdtd3DState mode(const OpticalFdtd3DGrid& g,const Vec& theta,const Vec& ev,const Vec& hv,double w,double t) {
 const auto [nx,ny,nz]=g.shape;OpticalFdtd3DState v;
 for(auto& q:v.electric)q.resize(nx*ny*nz);
 for(auto& q:v.scaled_magnetic_half)q.resize(nx*ny*nz);
 for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
  const auto p=i+nx*(j+ny*k);
  const double phase=theta[0]*static_cast<double>(i)+theta[1]*static_cast<double>(j)+theta[2]*static_cast<double>(k);
  for(std::size_t a=0;a<3;++a){
   const auto b=(a+1)%3,c=(a+2)%3;
   v.electric[a][p]=ev[a]*std::cos(phase+theta[a]/2-w*t);
   v.scaled_magnetic_half[a][p]=hv[a]*std::cos(phase+(theta[b]+theta[c])/2-w*(t-.5));
  }
 }
 return v;
}
int main(){
 try{
  constexpr double pi=std::numbers::pi_v<double>;
  unsigned cases=0;
  for(auto shape:{std::array<std::size_t,3>{8,7,6},std::array<std::size_t,3>{5,8,9}})
  for(auto spacing:{Vec{12e-9,12e-9,12e-9},Vec{10e-9,19e-9,31e-9}})
  for(double eps:{1.,2.25,4.})for(double C:{.3,.7,.95})
  for(auto m:{Vec{1,0,0},Vec{0,-2,1},Vec{1,2,-1}}){
   OpticalFdtd3DGrid g{shape,spacing,eps};
   const double dt=C*std::sqrt(eps)/(optical_speed_of_light*std::hypot(1/spacing[0],1/spacing[1],1/spacing[2]));
   Vec theta{},kap{};
   for(std::size_t a=0;a<3;++a){theta[a]=2*pi*m[a]/static_cast<double>(shape[a]);kap[a]=optical_speed_of_light*dt/spacing[a]*std::sin(theta[a]/2);}
   const double u=norm(kap),w=2*std::asin(u/std::sqrt(eps));
   Vec direction=kap;for(auto& k:direction)k/=u;
   Vec ev=cross(direction,{.2,.7,1.});for(auto& e:ev)e/=norm(cross(direction,{.2,.7,1.}));
   Vec hv=cross(direction,ev);for(auto& h:hv)h*=std::sqrt(eps);
   const auto initial=mode(g,theta,ev,hv,w,0);
   const auto exact=mode(g,theta,ev,hv,w,47);
   const auto actual=solve_optical_fdtd_3d_periodic(g,dt,initial,47);
   for(std::size_t a=0;a<3;++a)for(std::size_t p=0;p<actual.state.electric[a].size();++p){
    require(std::abs(actual.state.electric[a][p]-exact.electric[a][p])<4e-12,"3D exact E mode");
    require(std::abs(actual.state.scaled_magnetic_half[a][p]-exact.scaled_magnetic_half[a][p])<7e-12,"3D exact H mode");
   }
   require(std::abs(actual.initial.modified_energy-actual.final.modified_energy)<2e-12*actual.initial.modified_energy,"3D energy conservation");
   require(actual.final.max_scaled_electric_flux_divergence<1e-12&&actual.final.max_scaled_magnetic_divergence<1e-12,"3D Gauss constraints");
   const auto a=solve_optical_fdtd_3d_periodic(g,dt,initial,19);
   const auto b=solve_optical_fdtd_3d_periodic(g,dt,a.state,28);
   require(b.state.electric==actual.state.electric&&b.state.scaled_magnetic_half==actual.state.scaled_magnetic_half,"3D restart exact");
   ++cases;
  }
  OpticalFdtd3DGrid g{{2,3,4},{1e-8,2e-8,3e-8},1.};
  const double dt=.6/(optical_speed_of_light*std::hypot(1e8,5e7,1e8/3));
  OpticalFdtd3DState state;
  for(std::size_t a=0;a<3;++a){
   state.electric[a].assign(24,static_cast<double>(1+a));
   state.scaled_magnetic_half[a].assign(24,-static_cast<double>(a+1));
  }
  const auto copy=solve_optical_fdtd_3d_periodic(g,dt,state,0);
  const auto same=solve_optical_fdtd_3d_periodic(g,dt,state,100);
  require(copy.state.electric==state.electric&&copy.state.scaled_magnetic_half==state.scaled_magnetic_half,"zero step state");
  require(same.state.electric==state.electric&&same.state.scaled_magnetic_half==state.scaled_magnetic_half,"constant field");
  const auto reject=[&](auto f){try{f();}catch(const std::invalid_argument&){return true;}return false;};
  require(reject([&]{(void)solve_optical_fdtd_3d_periodic(g,dt*2,state,1);}),"3D CFL must use all axes");
  require(reject([&]{(void)solve_optical_fdtd_3d_periodic(g,0,state,1);}),"zero dt");
  auto bad=g;bad.shape[1]=1;require(reject([&]{(void)solve_optical_fdtd_3d_periodic(bad,dt,state,1);}),"single axis not 3D");
  bad=g;bad.shape[0]=std::numeric_limits<std::size_t>::max();require(reject([&]{(void)solve_optical_fdtd_3d_periodic(bad,dt,state,1);}),"overflow shape");
  bad=g;bad.relative_permittivity=-1;require(reject([&]{(void)solve_optical_fdtd_3d_periodic(bad,dt,state,1);}),"active/invalid material");
  bad=g;bad.spacing_m[2]=std::numeric_limits<double>::quiet_NaN();require(reject([&]{(void)solve_optical_fdtd_3d_periodic(bad,dt,state,1);}),"invalid spacing");
  auto fields=state;fields.electric[1].pop_back();require(reject([&]{(void)solve_optical_fdtd_3d_periodic(g,dt,fields,1);}),"mismatched components");
  fields=state;fields.scaled_magnetic_half[0][0]=std::numeric_limits<double>::infinity();require(reject([&]{(void)solve_optical_fdtd_3d_periodic(g,dt,fields,1);}),"nonfinite H");
  // A zero-divergence Nyquist wave near 3D CFL exercises positive energy.
  OpticalFdtd3DGrid near{{4,4,4},{1e-8,1e-8,1e-8},1.};OpticalFdtd3DState edge;
  for(auto& x:edge.electric)x.resize(64);
  for(auto& x:edge.scaled_magnetic_half)x.resize(64);
  const double near_dt=.99999/(optical_speed_of_light*std::sqrt(3.)*1e8);
  const double sn=optical_speed_of_light*near_dt/1e-8;
  for(int k=0;k<4;++k)for(int j=0;j<4;++j)for(int i=0;i<4;++i){
   const auto p=static_cast<std::size_t>(i+4*(j+4*k));const double v=(i+j+k)%2?-1.:1.;
   edge.electric[0][p]=v;edge.electric[1][p]=-v;
   // H^- = s curl E /2 gives small but positive modified energy.
   edge.scaled_magnetic_half[0][p]=-sn*v;edge.scaled_magnetic_half[1][p]=-sn*v;
   edge.scaled_magnetic_half[2][p]=2*sn*v;
  }
  auto r=solve_optical_fdtd_3d_periodic(near,near_dt,edge,500);
  require(r.initial.modified_energy>0&&std::abs(r.initial.modified_energy-r.final.modified_energy)<1e-10*r.initial.modified_energy,"3D near-CFL energy");
  std::cout<<cases<<" 3D analytic staggered modes, restart, energy and Gauss controls; 11 edge checks passed\n";
  return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
