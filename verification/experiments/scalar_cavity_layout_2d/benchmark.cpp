#include "toxal/physics/scalar_cavity_layout_2d.hpp"
#include "alloc_tracker.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <array>
using namespace toxal;
using namespace toxal::optics;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
std::vector<std::size_t> groups(const fem::TriangleMesh2D& m,bool cell){
 std::vector<std::size_t> v;
 for(std::size_t i=0;i<m.elements.size();++i){double x=0;for(auto j:m.elements[i])x+=m.nodes[j].x/3;v.push_back(cell?i:(x<.4e-6?0:x<.8e-6?1:2));}
 return v;
}
std::size_t transfer_group(const fem::TriangleMesh2D& coarse,std::span<const std::size_t> g,fem::Point2D z){
 for(std::size_t e=0;e<coarse.elements.size();++e){
  auto t=coarse.elements[e];auto a=coarse.nodes[t[0]],b=coarse.nodes[t[1]],c=coarse.nodes[t[2]];
  long double xx=(long double)b.x-a.x,xy=(long double)b.y-a.y,yx=(long double)c.x-a.x,yy=(long double)c.y-a.y;
  long double zx=(long double)z.x-a.x,zy=(long double)z.y-a.y;
  auto det=xx*yy-xy*yx;auto u=(zx*yy-zy*yx)/det,v=(xx*zy-xy*zx)/det;
  if(u>=-1e-10&&v>=-1e-10&&u+v<=1+1e-10)return g[e];
 }
 throw std::runtime_error("holdout transfer failed");
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,nx,ny,mode,groups,cells,nodes,fill,target,initial_lambda,final_lambda,J,gap,residual,accepted,evaluations,stop,projected,operator_apps,linear_iters");
 auto nodes=stream(dir/"nodes.csv","id,node,x,y,field");
 auto cells=stream(dir/"cells.csv","id,cell,a,b,c,group,density");
 auto tr=stream(dir/"trials.csv","id,trial,iteration,back,step,lambda,J,gap,area,accepted,gap_rejected");
 auto designs=stream(dir/"designs.csv","id,trial,group,density");
 auto grads=stream(dir/"gradient.csv","id,group,weight,density,gradient");
 auto fd=stream(dir/"fd.csv","id,group0,group1,h,d0,d1,adjoint,central");
 auto holdout=stream(dir/"holdout.csv","id,nx,ny,nodes,cells,lambda_uniform,lambda_layout,residual,gap");
 auto costs=stream(dir/"cost.csv","id,us,peak,requests");
 linalg::SparseSymmetricEigenOptions eo;eo.max_modes=3;eo.max_subspace=96;eo.relative_tolerance=1e-9;
 for(auto cfg:{std::pair{6U,0U},std::pair{9U,0U},std::pair{9U,1U},std::pair{6U,2U},std::pair{6U,3U}}){
  auto nx=cfg.first,ny=nx*2/3,mode=cfg.second;
  auto id=std::to_string(nx)+"_"+std::to_string(mode);
  auto m=fem::make_rectangle_mesh_2d(0,1.2e-6,0,.8e-6,nx,ny).mesh;
  ScalarCavityLayoutOptions2D o;o.high_material_area_fraction=.4;o.cell_groups=groups(m,mode==2);
  o.max_iterations=60;o.projected_tolerance=1e-5;
  auto count=*std::max_element(o.cell_groups.begin(),o.cell_groups.end())+1;
  std::vector<double>x(count,.4);
  if(mode==3){x={.5,.4,.3};o.initial_group_densities=x;}
  auto initial=evaluate_scalar_cavity_layout_2d(m,x,o,eo);
  if(mode==1){o.objective=ScalarCavityLayoutObjective::MatchEigenvalue;o.target_scaled_eigenvalue=initial.scaled_eigenvalue*.95;initial=evaluate_scalar_cavity_layout_2d(m,x,o,eo);}
  alloc::start();auto begin=std::chrono::steady_clock::now();
  auto r=optimize_scalar_cavity_layout_2d(m,o,eo);
  auto us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-begin).count();auto a=alloc::stop();
  summary<<id<<","<<nx<<","<<ny<<","<<mode<<","<<count<<","<<m.elements.size()<<","<<m.nodes.size()<<","<<o.high_material_area_fraction<<","<<o.target_scaled_eigenvalue<<","<<initial.scaled_eigenvalue<<","<<r.evaluation.scaled_eigenvalue<<","<<r.evaluation.objective<<","<<r.evaluation.relative_gap<<","<<r.evaluation.relative_original_residual<<","<<r.accepted_steps<<","<<r.evaluations<<","<<int(r.stop_reason)<<","<<r.projected_residual<<","<<r.operator_applications<<","<<r.linear_iterations<<"\n";
  costs<<id<<","<<us<<","<<a.peak<<","<<a.requests<<"\n";
  for(std::size_t i=0;i<m.nodes.size();++i){auto z=m.nodes[i];nodes<<id<<","<<i<<","<<z.x<<","<<z.y<<","<<r.evaluation.nodal_field[i]<<"\n";}
  for(std::size_t e=0;e<m.elements.size();++e){cells<<id<<","<<e;for(auto j:m.elements[e])cells<<","<<j;cells<<","<<o.cell_groups[e]<<","<<r.cell_densities[e]<<"\n";}
  for(std::size_t t=0;t<r.trials.size();++t){auto& z=r.trials[t];tr<<id<<","<<t<<","<<z.iteration<<","<<z.backtrack<<","<<z.step<<","<<z.scaled_eigenvalue<<","<<z.objective<<","<<z.relative_gap<<","<<z.area_fraction<<","<<z.accepted<<","<<z.gap_rejected<<"\n";for(std::size_t g=0;g<z.densities.size();++g)designs<<id<<","<<t<<","<<g<<","<<z.densities[g]<<"\n";}
  for(std::size_t g=0;g<count;++g)grads<<id<<","<<g<<","<<r.group_area_weights[g]<<","<<r.group_densities[g]<<","<<r.evaluation.gradient[g]<<"\n";
  // Feasible tangent directional differences at uniform initial design.
  for(std::size_t g=1;g<count;g+=std::max(std::size_t(1),count/6)){
    const double d0=1.,d1=-r.group_area_weights[0]/r.group_area_weights[g],h=1e-4;auto p=x,q=x;p[0]+=h*d0;p[g]+=h*d1;q[0]-=h*d0;q[g]-=h*d1;
    auto a=evaluate_scalar_cavity_layout_2d(m,p,o,eo),b=evaluate_scalar_cavity_layout_2d(m,q,o,eo);
    fd<<id<<",0,"<<g<<","<<h<<","<<d0<<","<<d1<<","<<initial.gradient[0]*d0+initial.gradient[g]*d1<<","<<(a.objective-b.objective)/(2*h)<<"\n";
  }
  auto fine=fem::make_rectangle_mesh_2d(0,1.2e-6,0,.8e-6,2*nx,2*ny).mesh;
  ScalarCavityProblem2D uniform{fine,std::vector<double>(fine.elements.size(),std::lerp(o.low_permittivity,o.high_permittivity,.4))};
  auto layout=uniform;
  for(std::size_t e=0;e<fine.elements.size();++e){fem::Point2D z{};for(auto j:fine.elements[e]){z.x+=fine.nodes[j].x/3;z.y+=fine.nodes[j].y/3;}
   layout.cell_relative_permittivity[e]=std::lerp(o.low_permittivity,o.high_permittivity,r.group_densities[transfer_group(m,o.cell_groups,z)]);
  }
  auto fine_opts=eo;fine_opts.max_modes=2;fine_opts.max_subspace=160;fine_opts.relative_tolerance=1e-8;
  auto u=solve_scalar_optical_cavity_2d(uniform,fine_opts),v=solve_scalar_optical_cavity_2d(layout,fine_opts);
  if(!u.converged||!v.converged)throw std::runtime_error("holdout eigensolve failed");
  holdout<<id<<","<<2*nx<<","<<2*ny<<","<<fine.nodes.size()<<","<<fine.elements.size()<<","<<u.modes[0].scaled_eigenvalue<<","<<v.modes[0].scaled_eigenvalue<<","<<v.modes[0].relative_original_residual<<","<<*v.modes[0].relative_gap_to_next<<"\n";
 }
 std::cout<<"5 continuous cavity layout cases with native eigensolve, finite differences and independent finer mesh evaluation\n";
}
