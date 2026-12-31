#include "toxal/physics/optical_radial_helmholtz.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
using namespace toxal::optics;using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 std::ofstream s(dir+"/summary.csv"),f(dir+"/fields.csv"),t(dir+"/timing.csv");
 for(auto* d:{&s,&f,&t})*d<<std::setprecision(17);
 s<<"case,mode,inner,outer,N,stretch,boundary,gamma_re,gamma_im,rho_re,rho_im,input_flux,output_flux,flux_balance,residual,pivot_row_swaps\n";
 f<<"case,i,x,re,im\n";t<<"case,seconds\n";unsigned id=0;
 auto run=[&](unsigned m,double a,double b,unsigned n,unsigned stretch,unsigned bc){
  ++id;std::vector<double>x(n+1);for(unsigned i=0;i<=n;++i){double u=static_cast<double>(i)/n;x[i]=a+(b-a)*(stretch==1?std::pow(u,1.5):u);}
  auto start=Clock::now();auto r=solve_radial_helmholtz(x,m,static_cast<RadialRadiationBoundary>(bc));double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
  s<<id<<','<<m<<','<<a<<','<<b<<','<<n<<','<<stretch<<','<<bc<<','<<r.outer_log_derivative.real()<<','<<r.outer_log_derivative.imag()<<','<<r.analytic_boundary_reflection.real()<<','<<r.analytic_boundary_reflection.imag()<<','<<r.inner_flux<<','<<r.outer_flux<<','<<r.relative_flux_balance<<','<<r.relative_free_residual<<','<<r.pivot_row_swaps<<'\n';
  for(unsigned i=0;i<=n;++i)f<<id<<','<<i<<','<<x[i]<<','<<r.scalar_field[i].real()<<','<<r.scalar_field[i].imag()<<'\n';
  t<<id<<','<<elapsed<<'\n';
 };
 for(unsigned m:{0,2,5,8})for(double b:{18.,36.,72.})for(double h:{.2,.1,.05})for(unsigned bc=0;bc<4;++bc)run(m,2,b,static_cast<unsigned>(std::round((b-2)/h)),0,bc);
 for(unsigned m:{0,5,8})for(unsigned bc=0;bc<4;++bc)run(m,2,36,512,1,bc);
 // Strongly near-evanescent high angular modes. No relative flux guarantee.
 for(unsigned m:{12,16,24,32})run(m,.5,2,512,1,0);
 // Deliberately coarse algebra/pivot controls, not accuracy-qualified.
 for(unsigned n:{1,2,3,4,5,6})run(0,2,8,n,2,0);
 std::cout<<id<<" native radial scalar boundary cases\n";
}
