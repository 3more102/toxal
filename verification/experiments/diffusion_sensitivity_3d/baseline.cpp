#include "suite.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
int main(int argc,char**argv){
 if(argc<2)return 2;std::filesystem::create_directories(argv[1]);std::ofstream f(std::filesystem::path(argv[1])/"forward.csv");
 f<<"id,node,u\n"<<std::setprecision(17);
 for(unsigned n:{2,4,6})for(unsigned mode:{0,1,2}){auto s=make_scenario(n,mode);auto r=solve_scalar_diffusion_3d(s.p,opts());if(!r.linear_solver.converged)return 1;for(std::size_t i=0;i<r.values.size();++i)f<<n<<"_"<<mode<<","<<i<<","<<r.values[i]<<"\n";}
 std::cout<<"9 original forward solves passed\n";
}
