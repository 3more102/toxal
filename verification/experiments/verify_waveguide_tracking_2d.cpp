#include "toxal/physics/waveguide_mode_tracking_2d.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <vector>
#include <string>
using namespace toxal;
using namespace toxal::physics;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::string path=argv[1];std::ofstream snaps(path+"/snapshots.csv"),nodes(path+"/nodes.csv"),cells(path+"/cells.csv"),fields(path+"/fields.csv"),pairs(path+"/pairs.csv"),groups(path+"/groups.csv"),matches(path+"/matches.csv");
 if(!snaps||!nodes||!cells||!fields||!pairs||!groups||!matches)return 3;
 for(auto* s:{&snaps,&nodes,&cells,&fields,&pairs,&groups,&matches})*s<<std::setprecision(17);
 snaps<<"id,kind,n,pol,param,lambda,clad,a,H,modes,converged,unresolved\n";
 nodes<<"id,index,x,y,dirichlet\n";
 cells<<"id,index,n0,n1,n2,eps,mu\n";
 fields<<"id,mode,node,field,gap,bound\n";
 pairs<<"pair,previous,current,min_overlap,margin,gap_tol,resolved,prev_groups,current_groups,matches,unmatched_prev,unmatched_current\n";
 groups<<"pair,side,group,mode\n";
 matches<<"pair,previous_group,current_group,score\n";
 struct Snapshot{WaveguideModeProblem2D p;WaveguideModesResult2D r;};
 std::vector<Snapshot> s;
 const double lambda=1.55e-6,clad=1.45,delta=.15,k0=2*std::numbers::pi/lambda,a=1.2/(k0*std::sqrt(delta)),H=6*a;
 auto make=[&](int kind,int n,int pol,double param){
  WaveguideModeProblem2D p;p.vacuum_wavelength_m=lambda;p.cladding_index=clad;p.polarization=pol?WaveguidePolarization2D::TM_Hz:WaveguidePolarization2D::TE_Ez;
  const double w=2*H/n;
  for(int guide=0;guide<(kind?2:1);++guide){
   auto box=fem::make_rectangle_mesh_2d(guide*3*w,(guide*3+1)*w,-H,H,1,n);
   size_t offset=p.mesh.nodes.size();
   for(size_t j=0;j<box.mesh.nodes.size();++j){auto v=box.mesh.nodes[j];p.mesh.nodes.push_back(v);if(std::abs(std::abs(v.y)-H)<1e-12*H)p.dirichlet_boundary_nodes.push_back(offset+j);}
   for(auto t:box.mesh.elements){
      double y=0;for(auto j:t)y+=box.mesh.nodes[j].y/3;
      double ep=clad*clad;
      if(std::abs(y)<a*(kind?1.:param))ep+=delta+(kind?(guide?-param:param):0.);
      for(auto& j:t)j+=offset;
      p.mesh.elements.push_back(t);p.materials.push_back({ep,1.});
   }
  }
  linalg::SparseSymmetricEigenOptions opt;opt.max_subspace=256;opt.relative_tolerance=1e-8;
  auto r=solve_waveguide_modes_2d(p,2,opt);
  size_t id=s.size();
  snaps<<id<<','<<kind<<','<<n<<','<<pol<<','<<param<<','<<lambda<<','<<clad<<','<<a<<','<<H<<','<<r.modes.size()<<','<<r.converged<<','<<r.unresolved_light_line_candidates<<'\n';
  for(size_t j=0;j<p.mesh.nodes.size();++j){auto v=p.mesh.nodes[j];bool d=std::abs(std::abs(v.y)-H)<1e-12*H;nodes<<id<<','<<j<<','<<v.x<<','<<v.y<<','<<d<<'\n';}
  for(size_t j=0;j<p.mesh.elements.size();++j){cells<<id<<','<<j;for(auto i:p.mesh.elements[j])cells<<','<<i;cells<<','<<p.materials[j].relative_permittivity<<','<<p.materials[j].relative_permeability<<'\n';}
  for(size_t j=0;j<r.modes.size();++j)for(size_t i=0;i<p.mesh.nodes.size();++i){const auto& m=r.modes[j];fields<<id<<','<<j<<','<<i<<','<<m.scalar_field[i]<<','<<m.light_line_index_squared_gap<<','<<m.light_line_gap_residual_bound<<'\n';}
  s.push_back({std::move(p),std::move(r)});return id;
 };
 size_t pid=0;
 auto compare=[&](size_t i,size_t j){
  WaveguideTrackingOptions2D opt;opt.minimum_squared_overlap=.75;opt.ambiguity_margin=.05;opt.degeneracy_gap_tolerance=1e-8;
  auto r=track_waveguide_modes_2d(s[i].p,s[i].r,s[j].p,s[j].r,opt);
  pairs<<pid<<','<<i<<','<<j<<','<<opt.minimum_squared_overlap<<','<<opt.ambiguity_margin<<','<<opt.degeneracy_gap_tolerance<<','<<r.inputs_resolved<<','<<r.previous_groups.size()<<','<<r.current_groups.size()<<','<<r.matches.size()<<','<<r.unmatched_previous.size()<<','<<r.unmatched_current.size()<<'\n';
  for(size_t g=0;g<r.previous_groups.size();++g)for(auto m:r.previous_groups[g].modes)groups<<pid<<",0,"<<g<<','<<m<<'\n';
  for(size_t g=0;g<r.current_groups.size();++g)for(auto m:r.current_groups[g].modes)groups<<pid<<",1,"<<g<<','<<m<<'\n';
  for(auto m:r.matches)matches<<pid<<','<<m.previous_group<<','<<m.current_group<<','<<m.squared_overlap_lower_estimate<<'\n';
  ++pid;
 };
 for(int n:{12,24,48})for(int pol:{0,1}){
  std::vector<size_t> ids;
  for(double d:{-.03,-.015,-.005,0.,.005,.015,.03})ids.push_back(make(1,n,pol,d));
  for(size_t j=1;j<ids.size();++j)compare(ids[j-1],ids[j]);
  compare(ids.front(),ids.back());compare(ids[3],ids[3]);
  ids.clear();
  for(double width:{.5,1.,1.5})ids.push_back(make(0,n,pol,width));
  compare(ids[0],ids[1]);compare(ids[1],ids[2]);compare(ids[0],ids[2]);
 }
 std::cout<<"native snapshots "<<s.size()<<"; mode comparisons "<<pid<<'\n';
}
