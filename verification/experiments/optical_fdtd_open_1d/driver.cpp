#include "toxal/physics/optical_fdtd_1d.hpp"
#include <cmath>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
using namespace toxal::optics;namespace fs=std::filesystem;
constexpr double pi=std::numbers::pi_v<double>,lambda=600e-9;
int main(int argc,char** argv){
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),fields(out/"fields.csv"),history(out/"history.csv"),timing(out/"timing.csv");
 for(auto f:{&summary,&fields,&history,&timing})*f<<std::setprecision(17);
 summary<<"case,ppw,C,index,admittance_ratio,N,steps,dx,dt,initial,final,left,right\n";
 fields<<"case,i,E0,H0,Efinal,Hfinal\n";
 history<<"case,step,energy,left,right\n";
 timing<<"case,seconds,node_steps\n";
 unsigned id=0;
 for(int ppw:{12,24,48})for(double C:{.35,.7,.95})for(double index:{1.,1.5})for(double yr:{0.,.5,1.,2.}){
  ++id;const int N=24*ppw+1;const double dx=lambda/ppw,dt=C*index*dx/optical_speed_of_light;
  const double theta0=2*pi/ppw,w0=2*asin(C*sin(theta0/2));
  const double vg=C*cos(theta0/2)/cos(w0/2);
  const int steps=std::lround(24*ppw/vg);
  std::vector<double> eps(N,index*index),e(N),h(N-1);
  // Real finite-band Gaussian packet, center 8 wavelengths, width 1.2
  // wavelengths, exact discrete staggered eigenmodes plus reflected image.
  const double center=8*ppw,sigma=1.2*ppw;
  struct Mode{double theta,w,a,r;};std::vector<Mode> modes;double norm=0;
  for(int m=-64;m<=64;++m){
   const double th=theta0+(m/64.)*5/sigma,w=2*asin(C*sin(th/2));
   const double a=exp(-.5*pow(sigma*(th-theta0),2));
   const double r=(cos(th/2)-yr*cos(w/2))/(cos(th/2)+yr*cos(w/2));
   modes.push_back({th,w,a,r});norm+=a;
  }
  for(int j=0;j<N;++j)for(const auto m:modes)e[j]+=m.a/norm*(cos(m.theta*(j-center))+m.r*cos(m.theta*(2*(N-1)-j-center)));
  for(int j=0;j<N-1;++j)for(const auto m:modes)h[j]+=index*m.a/norm*(cos(m.theta*(j+.5-center)+m.w/2)-m.r*cos(m.theta*(2*(N-1)-j-.5-center)+m.w/2));
  const auto ini=solve_optical_fdtd_1d_open(dx,dt,eps,e,h,index,yr*index,0);
  history<<id<<",0,"<<ini.initial_modified_energy<<",0,0\n";
  auto E=e,H=h;double dl=0,dr=0,final=0;int done=0;
  const auto t=std::chrono::steady_clock::now();
  for(int chunk=1;chunk<=12;++chunk){
   const int nstep=steps*chunk/12;
   const auto r=solve_optical_fdtd_1d_open(dx,dt,eps,E,H,index,yr*index,nstep-done);
   E=r.electric;H=r.scaled_magnetic_half;dl+=r.left_removed_energy;dr+=r.right_removed_energy;final=r.final_modified_energy;done=nstep;
   history<<id<<','<<done<<','<<final<<','<<dl<<','<<dr<<'\n';
  }
  const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  summary<<id<<','<<ppw<<','<<C<<','<<index<<','<<yr<<','<<N<<','<<steps<<','<<dx<<','<<dt<<','<<ini.initial_modified_energy<<','<<final<<','<<dl<<','<<dr<<'\n';
  timing<<id<<','<<elapsed<<','<<static_cast<unsigned long long>(N)*steps<<'\n';
  for(int j=0;j<N;++j)fields<<id<<','<<j<<','<<e[j]<<','<<(j<N-1?h[j]:0)<<','<<E[j]<<','<<(j<N-1?H[j]:0)<<'\n';
  if(ppw==24&&C==.7&&index==1.5&&yr==1.){
   std::ofstream vtk(out/"open_packet.vtk");vtk<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nNative passive terminated 1D Yee packet\nASCII\nDATASET POLYDATA\nPOINTS "<<N<<" double\n";for(int j=0;j<N;++j)vtk<<j*dx<<" 0 0\n";vtk<<"LINES 1 "<<N+1<<"\n"<<N;for(int j=0;j<N;++j)vtk<<" "<<j;vtk<<"\nPOINT_DATA "<<N<<"\nSCALARS E_initial double 1\nLOOKUP_TABLE default\n";for(double v:e)vtk<<v<<'\n';vtk<<"SCALARS E_final double 1\nLOOKUP_TABLE default\n";for(double v:E)vtk<<v<<'\n';vtk<<"SCALARS G_final_forward_half_edge double 1\nLOOKUP_TABLE default\n";for(double v:H)vtk<<v<<'\n';vtk<<"0\n";
  }
 }
 std::ofstream dense(out/"dense.csv");dense<<std::setprecision(17)<<"case,N,steps,dx,dt,Yl,Yr,i,eps,E0,H0,Efinal,Hfinal,initial,final,left,right\n";
 unsigned dc=0;
 for(int N:{2,3,5,9})for(double C:{.2,.6,.97})for(double Y:{0.,.2,1.,7.}){
  ++dc;std::vector<double> eps(N),E(N),H(N-1);for(int j=0;j<N;++j){eps[j]=1.+(j%3)*.75;E[j]=sin(j*.7+.2);if(j<N-1)H[j]=cos(j*.5+.3);}
  const double dx=10e-9,dt=C*dx/optical_speed_of_light;constexpr int steps=37;
  const auto r=solve_optical_fdtd_1d_open(dx,dt,eps,E,H,Y,Y*1.5,steps);
  for(int j=0;j<N;++j)dense<<dc<<','<<N<<','<<steps<<','<<dx<<','<<dt<<','<<Y<<','<<Y*1.5<<','<<j<<','<<eps[j]<<','<<E[j]<<','<<(j<N-1?H[j]:0)<<','<<r.electric[j]<<','<<(j<N-1?r.scaled_magnetic_half[j]:0)<<','<<r.initial_modified_energy<<','<<r.final_modified_energy<<','<<r.left_removed_energy<<','<<r.right_removed_energy<<'\n';
 }
 std::cout<<id<<" native pulse propagation cases, 12 restart chunks each\n";
}
