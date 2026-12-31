#include "fixture.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <array>
using namespace toxal;using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto nd=csv("nodes.csv","n,node,x,y");
 auto ce=csv("cells.csv","n,case,cell,a,b,c,eps");
 auto sh=csv("shifts.csv","n,case,shift,negative,positive,unresolved,pivot1,pivot2,minpivot,growth,resolved");
 auto ev=csv("eigen.csv","n,case,mode,lambda,residual,converged");
 auto fi=csv("fields.csv","n,case,mode,node,u");
 auto au=csv("audit.csv","n,case,variant,prefix,residuals,orthogonality,boundary,maxorth,groups");
 auto gr=csv("groups.csv","n,case,variant,first,count,lower,upper,low_neg,high_neg,low_resolved,high_resolved,complete");
 auto ac=csv("actions.csv","n,case,variant,mode,residual");
 auto co=csv("cost.csv","n,case,stage,us,peak");
 for(unsigned n:{3u,4u,6u,8u}){
  for(unsigned c=0;c<3;++c){
   auto p=fixtures::square(n,c==0?0.:c==1?1e-6:1.);
   auto r=fixtures::solve(p,6);
   for(std::size_t i=0;i<p.mesh.nodes.size();++i)if(c==0){auto x=p.mesh.nodes[i];nd<<n<<','<<i<<','<<x.x<<','<<x.y<<"\n";}
   for(std::size_t i=0;i<p.mesh.elements.size();++i){auto e=p.mesh.elements[i];ce<<n<<','<<c<<','<<i<<','<<e[0]<<','<<e[1]<<','<<e[2]<<','<<p.cell_relative_permittivity[i]<<"\n";}
   for(std::size_t j=0;j<r.modes.size();++j){const auto&m=r.modes[j];ev<<n<<','<<c<<','<<j<<','<<m.scaled_eigenvalue<<','<<m.relative_original_residual<<','<<r.converged<<"\n";
    for(std::size_t i=0;i<m.nodal_field.size();++i)fi<<n<<','<<c<<','<<j<<','<<i<<','<<m.nodal_field[i]<<"\n";}
   std::vector<double> shifts{0,5,20,50,100,1000};
   for(const auto&m:r.modes){shifts.push_back(m.scaled_eigenvalue);shifts.push_back(m.scaled_eigenvalue*(1-1e-5));shifts.push_back(m.scaled_eigenvalue*(1+1e-5));}
   alloc::start();auto t=std::chrono::steady_clock::now();
   auto counts=count_scalar_cavity_modes_below_2d(p,shifts);
   auto duration=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count();auto mem=alloc::stop();
   co<<n<<','<<c<<",count,"<<duration<<','<<mem.peak<<"\n";
   for(auto x:counts)sh<<n<<','<<c<<','<<x.shift<<','<<x.negative<<','<<x.positive<<','<<x.unresolved<<','<<x.one_by_one_pivots<<','<<x.two_by_two_pivots<<','<<x.minimum_accepted_scaled_pivot<<','<<x.maximum_schur_growth<<','<<x.resolved<<"\n";
   std::vector<ScalarCavityInertia2D>().swap(counts);
   for(unsigned v=0;v<6;++v){
    auto rr=r;
    if(v==1)rr.modes.erase(rr.modes.begin());
    if(v==2)rr.modes[2]=rr.modes[1];
    if(v==3)rr.modes.resize(2);
    if(v==4)rr.modes[0].scaled_eigenvalue*=1.02;
    if(v==5)rr.modes[0].nodal_field[0]=1e-8;
    alloc::start();t=std::chrono::steady_clock::now();
    auto a=audit_scalar_cavity_spectral_order_2d(p,rr);
    duration=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t).count();mem=alloc::stop();
    if(v==0)co<<n<<','<<c<<",audit,"<<duration<<','<<mem.peak<<"\n";
    au<<n<<','<<c<<','<<v<<','<<a.ordered_prefix<<','<<a.residuals_pass<<','<<a.orthogonality_pass<<','<<a.boundary_pass<<','<<a.maximum_mass_orthogonality_error<<','<<a.groups.size()<<"\n";
    for(auto g:a.groups)gr<<n<<','<<c<<','<<v<<','<<g.first_mode<<','<<g.mode_count<<','<<g.lower<<','<<g.upper<<','<<g.lower_count.negative<<','<<g.upper_count.negative<<','<<g.lower_count.resolved<<','<<g.upper_count.resolved<<','<<g.ordered_complete<<"\n";
    for(std::size_t j=0;j<a.action_residuals.size();++j)ac<<n<<','<<c<<','<<v<<','<<j<<','<<a.action_residuals[j]<<"\n";
   }
  }
 }
 std::cout<<"12 actual native eigensolves; 288 shifts, 72 prefix audits\n";
}
