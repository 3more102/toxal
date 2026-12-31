#include "suite.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <string>
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,mode,nodes,cells,J,forward_iterations,adjoint_iterations,factor_builds,forward_residual,adjoint_residual");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,z,w,u,lambda");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,k,q,dk,dq");
 auto fd=stream(dir/"fd.csv","id,parameter,cell,step,adjoint,central");
 auto cost=stream(dir/"cost.csv","id,adjoint_us,adjoint_peak,forward_us,forward_peak,fd_us,fd_solves");
 unsigned solves=0,adjoints=0;
 for(unsigned n:{2,4,6})for(unsigned mode:{0,1,2}){
   auto s=make_scenario(n,mode);const auto id=std::to_string(n)+"_"+std::to_string(mode);
   std::vector<double> dk,dq,direct;
   double adjus=0,forwardus=0;alloc::Stats adjstats{},fstats{};
   auto start=Clock::now();
   {
   alloc::start();start=Clock::now();
   auto r=solve_scalar_diffusion_sensitivity_3d(s.p,s.w,opts());
   adjus=std::chrono::duration<double,std::micro>(Clock::now()-start).count();adjstats=alloc::stop();
   ++adjoints;solves+=2;
   // Free all measured result storage after serializing, then start next
   // instrumented operation with zero tracked live allocations.
   summary<<id<<","<<n<<","<<mode<<","<<s.p.mesh.nodes.size()<<","<<s.p.mesh.elements.size()<<","<<r.objective<<","<<r.forward.linear_solver.iterations<<","<<r.adjoint.iterations<<","<<r.ic0_factor_builds<<","<<r.forward.linear_solver.residual_norm<<","<<r.adjoint.residual_norm<<"\n";
   for(std::size_t i=0;i<s.p.mesh.nodes.size();++i){auto x=s.p.mesh.nodes[i];nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<s.w[i]<<","<<r.forward.values[i]<<","<<r.adjoint.solution[i]<<"\n";}
   dk=r.d_objective_d_cell_diffusivity;dq=r.d_objective_d_cell_source;
   for(std::size_t e=0;e<s.p.mesh.elements.size();++e){cells<<id<<","<<e;for(auto i:s.p.mesh.elements[e])cells<<","<<i;cells<<","<<s.p.cell_diffusivity[e]<<","<<s.p.cell_source[e]<<","<<dk[e]<<","<<dq[e]<<"\n";}
   direct=r.forward.values;
   }
   {
   alloc::start();start=Clock::now();auto f=solve_scalar_diffusion_3d(s.p,opts());forwardus=std::chrono::duration<double,std::micro>(Clock::now()-start).count();fstats=alloc::stop();
   ++solves;if(!f.linear_solver.converged||f.values!=direct)return 3;
   }
   const auto begin=Clock::now();unsigned fdsolves=0;
   for(unsigned param:{0,1}){
     std::vector<int> selected{-1,0,static_cast<int>(dk.size()/2),static_cast<int>(dk.size()-1)};
     if(n==2&&mode==0){selected.clear();selected.push_back(-1);for(unsigned i=0;i<dk.size();++i)selected.push_back(i);}
     for(int cell:selected){
       for(double step:(n==2&&mode==0&&cell>=0?std::vector<double>{param==0?1e-4:1e-2}:std::vector<double>{param==0?1e-3:1e-1,param==0?1e-4:1e-2})){
         auto a=s.p,b=s.p;auto&va=param?a.cell_source:a.cell_diffusivity;auto&vb=param?b.cell_source:b.cell_diffusivity;
         const auto& grad=param?dq:dk;double g=0;
         for(std::size_t i=0;i<grad.size();++i)if(cell<0||size_t(cell)==i){va[i]+=step;vb[i]-=step;g+=grad[i];}
         auto aa=solve_scalar_diffusion_3d(a,opts()),bb=solve_scalar_diffusion_3d(b,opts());fdsolves+=2;solves+=2;
         if(!aa.linear_solver.converged||!bb.linear_solver.converged)return 4;
         const double value=(objective(s.w,aa.values)-objective(s.w,bb.values))/(2*step);
         fd<<id<<","<<(param?"q":"k")<<","<<cell<<","<<step<<","<<g<<","<<value<<"\n";
       }
     }
   }
   auto fdus=std::chrono::duration<double,std::micro>(Clock::now()-begin).count();
   cost<<id<<","<<adjus<<","<<adjstats.peak<<","<<forwardus<<","<<fstats.peak<<","<<fdus<<","<<fdsolves<<"\n";
 }
 std::cout<<adjoints<<" adjoint calls, "<<solves<<" native linear solves including finite differences\n";
}
