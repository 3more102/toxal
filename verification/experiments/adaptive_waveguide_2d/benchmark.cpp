#include "toxal/physics/adaptive_waveguide_2d.hpp"
#include "alloc_tracker.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace toxal;using namespace toxal::physics;
WaveguideModeProblem2D slab(WaveguidePolarization2D pol){
 WaveguideModeProblem2D p;p.mesh=fem::make_rectangle_mesh_2d(-.5e-6,.5e-6,-3e-6,3e-6,2,12).mesh;
 p.polarization=pol;p.vacuum_wavelength_m=1.55e-6;p.cladding_index=1.45;
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)if(std::abs(std::abs(p.mesh.nodes[i].y)-3e-6)<1e-18)p.dirichlet_boundary_nodes.push_back(i);
 for(auto e:p.mesh.elements){double y=0.;for(auto i:e)y+=p.mesh.nodes[i].y/3.;double n=std::abs(y)<.5e-6?1.72:1.45;p.materials.push_back({n*n,1.});}
 return p;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto su=csv("summary.csv","id,pol,method,level,status,solves,nodes,cells,free,neff,gap,eigen_residual,bound,indicator,volume,interior,natural,mass,overlap,subspace,mass_iterations");
 auto nd=csv("nodes.csv","id,node,x,y,fixed,u");auto ce=csv("cells.csv","id,cell,a,b,c,eps,mu,indicator_squared");
 auto hi=csv("history.csv","id,step,nodes,cells,marked,subspace,mass_iterations,neff,indicator,eigen_residual,overlap");
 auto co=csv("cost.csv","id,us,peak,requests");
 unsigned id=0;
 for(auto pol:{WaveguidePolarization2D::TE_Ez,WaveguidePolarization2D::TM_Hz}){
  for(unsigned method=0;method<2;++method){
   auto initial=slab(pol);
   for(unsigned level=0;level<=(method==0?3:2);++level){
    AdaptiveWaveguideOptions2D o;o.maximum_refinements=method==0?level:0;o.maximum_cells=100000;o.target_relative_indicator=1e-12;o.eigen.max_subspace=512;
    alloc::start();auto start=std::chrono::steady_clock::now();auto result=solve_adaptive_waveguide_2d(initial,o);
    auto t=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
    if(result.history.empty()){std::cerr<<"unresolved "<<id<<"\n";return 3;}
    auto& p=result.problem;auto& m=result.fundamental;auto e=estimate_waveguide_residual_2d(p,m);auto& h=result.history.back();
    co<<id<<','<<t<<','<<mem.peak<<','<<mem.requests<<"\n";
    su<<id<<','<<int(pol)<<','<<method<<','<<level<<','<<int(result.status)<<','<<result.eigensolves<<','<<p.mesh.nodes.size()<<','<<p.mesh.elements.size()<<','<<p.mesh.nodes.size()-p.dirichlet_boundary_nodes.size()<<','<<m.effective_index<<','<<m.light_line_index_squared_gap<<','<<m.relative_residual<<','<<m.light_line_gap_residual_bound<<','<<e.relative_indicator<<','<<e.volume_squared<<','<<e.interior_jump_squared<<','<<e.natural_boundary_squared<<','<<e.weighted_field_squared<<','<<h.squared_overlap_from_previous<<','<<h.subspace<<','<<h.mass_iterations<<"\n";
    for(unsigned i=0;i<result.history.size();++i){auto v=result.history[i];hi<<id<<','<<i<<','<<v.nodes<<','<<v.cells<<','<<v.marked_cells<<','<<v.subspace<<','<<v.mass_iterations<<','<<v.effective_index<<','<<v.relative_indicator<<','<<v.relative_eigen_residual<<','<<v.squared_overlap_from_previous<<"\n";}
    std::vector<bool> fixed(p.mesh.nodes.size());for(auto i:p.dirichlet_boundary_nodes)fixed[i]=true;
    for(std::size_t i=0;i<p.mesh.nodes.size();++i){auto x=p.mesh.nodes[i];nd<<id<<','<<i<<','<<x.x<<','<<x.y<<','<<fixed[i]<<','<<m.scalar_field[i]<<"\n";}
    for(std::size_t i=0;i<p.mesh.elements.size();++i){auto c=p.mesh.elements[i];auto mat=p.materials[i];ce<<id<<','<<i<<','<<c[0]<<','<<c[1]<<','<<c[2]<<','<<mat.relative_permittivity<<','<<mat.relative_permeability<<','<<e.element_squared[i]<<"\n";}
    if(method==1&&level<2){std::vector<std::size_t> all(initial.mesh.elements.size());std::iota(all.begin(),all.end(),0);initial=refine_waveguide_cells_2d(initial,all).problem;}
    ++id;
   }
  }
 }
 std::cout<<id<<" adaptive/uniform scalar waveguide snapshots\n";
}
