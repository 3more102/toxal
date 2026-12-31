#include "toxal/physics/optical_radial_helmholtz.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>
int main(int argc,char**argv){
 if(argc!=2)return 2;unsigned n=static_cast<unsigned>(std::stoul(argv[1]));std::vector<double>x(n+1);
 for(unsigned i=0;i<=n;++i)x[i]=2+16.*i/n;
 auto t=std::chrono::steady_clock::now();
 auto r=toxal::optics::solve_radial_helmholtz(x,2);
 double time=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
 std::cout<<std::setprecision(17)<<"N,i,x,re,im,residual,flux_balance,seconds\n";
 for(unsigned j=0;j<=10;++j){auto i=n*j/10;std::cout<<n<<','<<i<<','<<x[i]<<','<<r.scalar_field[i].real()<<','<<r.scalar_field[i].imag()<<','<<r.relative_free_residual<<','<<r.relative_flux_balance<<','<<time<<'\n';}
}
