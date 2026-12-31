#include "toxal/fem/adaptive_diffusion_3d.hpp"
#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
using namespace toxal::fem;
int main(int argc,char**argv) {
 if(argc!=2)return 2;
 const std::string path=argv[1];
 std::ofstream cases(path+"/cases.csv"), nodes(path+"/nodes.csv"), cells(path+"/cells.csv"), hist(path+"/history.csv");
 if(!cases||!nodes||!cells||!hist)return 3;
 cases<<std::setprecision(17);nodes<<std::setprecision(17);cells<<std::setprecision(17);hist<<std::setprecision(17);
 cases<<"id,adaptive,n,graded,scale,contrast,weighted,nodes,cells,initial,final,target,marked,cycles,converged\n";
 nodes<<"id,index,x,y,z,u\n";
 cells<<"id,index,n0,n1,n2,n3,k,f,eta_cell,eta_face,eta_boundary,eta_total\n";
 hist<<"id,cycle,coarse_nodes,coarse_elements,marked,refined_nodes,refined_elements,coarse_eta,refined_eta\n";
 toxal::linalg::SolverOptions so;so.max_iterations=20000;so.preconditioner=toxal::linalg::PreconditionerType::Jacobi;so.relative_tolerance=1e-12;so.absolute_tolerance=0;
 size_t id=0;
 auto run=[&](int adaptive,int n,int grade,double scale,double contrast,int weighted) {
    auto box=make_box_mesh_3d(0,1,0,.5,0,.5,n,n/2,n/2);
    if(grade) for(auto& v:box.mesh.nodes) {
      // Monotonically grade toward the center material interface, preserving x=.5.
      if(v.x<=.5) {double t=1-2*v.x;v.x=.5*(1-t*t);}
      else {double t=2*v.x-1;v.x=.5+.5*t*t;}
    }
    ScalarDiffusion3DProblem p;p.mesh=box.mesh;
    for(auto e:p.mesh.elements) {
      double x=0;for(auto v:e)x+=p.mesh.nodes[v].x/4;
      double k=scale*(x<.5?1:contrast);
      p.cell_diffusivity.push_back(k);p.cell_source.push_back(2*k);
    }
    for(auto face:box.boundary_faces) {
     const auto x=p.mesh.nodes[face[0]].x;
     if ((x==0||x==1)&&std::all_of(face.begin(),face.end(),[&](auto v){return p.mesh.nodes[v].x==x;}))
      p.dirichlet_faces.push_back({face,[](double,double,double){return 0.;}});
    }
    AdaptiveDiffusionOptions3D ao;ao.max_cycles=adaptive?2:1;ao.relative_tolerance=adaptive?.5:0;
    ao.absolute_tolerance=adaptive?0:1e100;ao.dorfler_theta=.5;
    ao.residual_scaling=weighted?DiffusionResidualScaling3D::CellwiseScalarEnergy:DiffusionResidualScaling3D::Unweighted;
    const auto r=solve_adaptive_diffusion_3d(p,ao,so);
    const auto& m=r.final_problem.mesh;const auto& e=r.final_indicators;
    size_t marked=0;for(const auto& h:r.cycles) {
      marked+=h.marked_elements;
      hist<<id<<','<<h.cycle<<','<<h.coarse_nodes<<','<<h.coarse_elements<<','<<h.marked_elements<<','<<h.refined_nodes<<','<<h.refined_elements<<','<<h.coarse_indicator<<','<<h.refined_indicator<<'\n';
    }
    cases<<id<<','<<adaptive<<','<<n<<','<<grade<<','<<scale<<','<<contrast<<','<<weighted<<','<<m.nodes.size()<<','<<m.elements.size()<<','<<r.initial_indicator<<','<<e.total_error<<','<<r.target_indicator<<','<<marked<<','<<r.cycles.size()<<','<<r.tolerance_satisfied<<'\n';
    for(size_t i=0;i<m.nodes.size();++i) {
     auto v=m.nodes[i];nodes<<id<<','<<i<<','<<v.x<<','<<v.y<<','<<v.z<<','<<r.final_solution.values[i]<<'\n';
    }
    for(size_t i=0;i<m.elements.size();++i) {
     cells<<id<<','<<i;for(auto v:m.elements[i]) cells<<','<<v;
     const auto face=weighted?e.energy_weighted_interior_errors[i]:e.flux_jumps.cell_indicators[i];
     cells<<','<<r.final_problem.cell_diffusivity[i]<<','<<r.final_problem.cell_source[i]<<','<<e.cell_residual_errors[i]<<','<<face<<','<<e.boundary_residual_errors[i]<<','<<e.element_errors[i]<<'\n';
    }
    ++id;
 };
 for(int n:{2,4,8}) for(int grade:{0,1}) for(double scale:{.01,1.,100.}) for(double contrast:{1.,16.,256.}) for(int w:{0,1}) run(0,n,grade,scale,contrast,w);
 for(int grade:{0,1}) for(int n:{2,4}) for(double contrast:{1.,16.,256.}) for(int w:{0,1})run(1,n,grade,1.,contrast,w);
 std::cout<<"native adaptive/fixed studies "<<id<<'\n';
}
