#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>
using namespace toxal::optics;
int main(int argc,char**argv) {
 if(argc!=2)return 2;
 constexpr std::size_t N=12;constexpr double wave=600e-9;const std::array<double,3> dx{wave/10,wave/11,wave/12};const double eps=2.25,C=.95;
 const double dt=C*sqrt(eps)/(optical_speed_of_light*std::hypot(1/dx[0],1/dx[1],1/dx[2]));
 OpticalFdtd3DGrid g{{N,N,N},dx,eps};
 OpticalCpml3DProfile pr{{3,3,3},{.65/dt,.65/dt,.65/dt},{.05/dt,.05/dt,.05/dt},{3,3,3},3};
 OpticalFdtd3DState q;for(auto& a:q.electric)a.assign(N*N*N,0.);for(auto& a:q.scaled_magnetic_half)a.assign(N*N*N,0.);
 auto A=[](int x,int y,int z){double r=(x-6.)*(x-6.)+(y-6.)*(y-6.)+(z-6.)*(z-6.);return exp(-r/3.);};
 for(int z=0;z<static_cast<int>(N);++z)for(int y=0;y<static_cast<int>(N);++y)for(int x=0;x<static_cast<int>(N);++x){
   auto j=static_cast<std::size_t>(x+N*(y+N*z));q.scaled_magnetic_half[0][j]=A(x,y+1,z)-A(x,y,z);q.scaled_magnetic_half[1][j]=-(A(x+1,y,z)-A(x,y,z))*dx[1]/dx[0];
 }
 const auto r=solve_optical_fdtd_cpml_3d(g,dt,pr,initialize_optical_cpml_3d(q),6000);
 std::ofstream f(argv[1]);if(!f)throw std::runtime_error("cannot write VTK");
 f<<std::setprecision(17)<<"# vtk DataFile Version 3.0\nCPML all-axis synthetic Yee staggered samples, 6000-step state\nASCII\nDATASET STRUCTURED_POINTS\nDIMENSIONS "<<N<<' '<<N<<' '<<N<<"\nORIGIN 0 0 0\nSPACING "<<dx[0]<<' '<<dx[1]<<' '<<dx[2]<<"\nPOINT_DATA "<<N*N*N<<"\n";
 // Components remain at their own staggered locations; the common VTK
 // lattice is an index visualization, not a collocated vector field.
 const char* label[]{"Ex_edge","Ey_edge","Ez_edge","Gx_face","Gy_face","Gz_face"};
 for(unsigned a=0;a<6;++a){f<<"SCALARS "<<label[a]<<" double 1\nLOOKUP_TABLE default\n";
   const auto& v=a<3?r.state.field.electric[a]:r.state.field.scaled_magnetic_half[a-3];for(double x:v)f<<x<<'\n';}
 for(unsigned group=0;group<2;++group)for(unsigned a=0;a<3;++a)for(unsigned b=0;b<2;++b){
  f<<"SCALARS "<<(group?"G":"E")<<"_memory_"<<a<<b<<" double 1\nLOOKUP_TABLE default\n";
  const auto& v=group?r.state.magnetic_memory_half[a][b]:r.state.electric_memory[a][b];for(double x:v)f<<x<<'\n';
 }
 if(!f)throw std::runtime_error("VTK output failed");
}
