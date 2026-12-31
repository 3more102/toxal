#include "suite.hpp"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <filesystem>
#include <chrono>
using namespace case119;
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,n,exponent,nu,mode,reverse,converged,iterations,residual_scaled,energy_scaled,reason");
 auto costs=stream(dir/"runtime.csv","id,us");
 auto points=stream(dir/"nodes.csv","id,node,x,y,z,fx,fy,fz,ux,uy,uz,rx,ry,rz");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,d,exx,eyy,ezz,exy,eyz,exz,sxx,syy,szz,sxy,syz,sxz");
 auto faces=stream(dir/"traction.csv","id,a,b,c,tx,ty,tz");
 bool pass=true;unsigned count=0,attempts=0;
 for(unsigned n:{2,3,4})for(int exp:{-280,-260,0,260,280})for(unsigned mode:{0,1,2}){
   const double nu=mode==0?.27:mode==1?.45:0;
   const bool reverse=n==3;
   auto c=make(n,exp,nu,mode==1,reverse,mode!=2);
   const auto s=c.scale;
   if(mode==2)c.p.cell_body_force_density.assign(c.p.mesh.elements.size(),{20/s/s,0,0});
   const std::string id=std::to_string(n)+"_"+std::to_string(exp)+"_"+std::to_string(mode);
   ++attempts;
   const auto st=Clock::now();
   try{
     auto r=solve_linear_elasticity_3d(c.p,options());
     costs<<id<<","<<std::chrono::duration<double,std::micro>(Clock::now()-st).count()<<"\n";
     summary<<id<<","<<n<<","<<exp<<","<<nu<<","<<mode<<","<<reverse<<","<<r.linear_solver.converged<<","<<r.linear_solver.iterations<<","<<r.linear_solver.residual_norm/s<<","<<r.strain_energy_joules/s/s<<",ok\n";
     if(!r.linear_solver.converged){pass=false;continue;}
     ++count;
     for(std::size_t i=0;i<c.p.mesh.nodes.size();++i){
       auto x=c.p.mesh.nodes[i];auto f=c.fixed[i];auto u=r.displacement[i];auto rx=r.nodal_force_residual_N[i];
       points<<id<<","<<i<<","<<x.x/s<<","<<x.y/s<<","<<x.z/s;
       for(bool z:f)points<<","<<z;
       for(double z:u)points<<","<<z/s;
       for(double z:rx)points<<","<<z/s;
       points<<"\n";
     }
     for(std::size_t i=0;i<c.p.mesh.elements.size();++i){
       cells<<id<<","<<i;for(auto z:c.p.mesh.elements[i])cells<<","<<z;
       for(double z:r.cell_strain[i])cells<<","<<z;
       for(double z:r.cell_stress[i])cells<<","<<z*s;
       cells<<"\n";
     }
     for(const auto&f:c.p.face_tractions){faces<<id;for(auto z:f.face)faces<<","<<z;for(auto z:f.traction)faces<<","<<z*s;faces<<"\n";}
   }catch(const std::exception&e){
     costs<<id<<","<<std::chrono::duration<double,std::micro>(Clock::now()-st).count()<<"\n";
     summary<<id<<","<<n<<","<<exp<<","<<nu<<","<<mode<<","<<reverse<<",0,0,0,0,"<<e.what()<<"\n";pass=false;
   }
 }
 std::cout<<count<<"/"<<attempts<<" native elasticity solves passed\n";
 return argc>2&&!pass?1:0;
}
