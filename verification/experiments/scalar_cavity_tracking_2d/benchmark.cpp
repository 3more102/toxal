#include "fixture.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace toxal;using namespace toxal::optics;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto nd=csv("nodes.csv","n,node,x,y");auto ce=csv("cells.csv","n,snapshot,cell,a,b,c,eps");
 auto fi=csv("fields.csv","n,snapshot,mode,node,u");auto ev=csv("eigen.csv","n,snapshot,mode,lambda,frequency,reported_residual,converged,native");
 auto su=csv("summary.csv","n,pair,previous,current,min_overlap,min_margin,resolved,score,prev_groups,curr_groups,matches");
 auto gr=csv("groups.csv","n,pair,side,group,mode,status");auto au=csv("audits.csv","n,pair,side,mode,action,dist");
 auto ca=csv("candidates.csv","n,pair,previous,current,score,eligible");auto ma=csv("matches.csv","n,pair,previous,current,score,margin");
 auto pr=csv("provisional.csv","n,pair,previous,current,score,margin");
 auto co=csv("cost.csv","n,pair,us,peak,requests");
 for(unsigned n:{4u,6u,8u}){
  std::vector<ScalarCavityProblem2D> ps;std::vector<ScalarCavityResult2D> rs;
  for(double t:{-1.,-.3,0.,.3,1.}){ps.push_back(fixtures::square(n,t));rs.push_back(fixtures::solve(ps.back()));}
  ps.push_back(fixtures::square(n,1.,1e-6,std::numbers::pi/4));rs.push_back(fixtures::solve(ps.back()));
  ps.push_back(ps[2]);rs.push_back(fixtures::solve(ps.back(),3));
  ps.push_back(ps[2]);rs.push_back(rs[2]);fixtures::rotate(rs.back(),1,.83);
  ps.push_back(ps[0]);rs.push_back(rs[0]);rs.back().modes[0].scaled_eigenvalue*=1.2;rs.back().modes[0].relative_original_residual=0.;
  for(std::size_t i=0;i<ps[0].mesh.nodes.size();++i){auto p=ps[0].mesh.nodes[i];nd<<n<<','<<i<<','<<p.x<<','<<p.y<<"\n";}
  for(unsigned j=0;j<ps.size();++j){auto&p=ps[j];auto&r=rs[j];
   for(std::size_t i=0;i<p.mesh.elements.size();++i){auto e=p.mesh.elements[i];ce<<n<<','<<j<<','<<i<<','<<e[0]<<','<<e[1]<<','<<e[2]<<','<<p.cell_relative_permittivity[i]<<"\n";}
   for(std::size_t k=0;k<r.modes.size();++k){auto&m=r.modes[k];ev<<n<<','<<j<<','<<k<<','<<m.scaled_eigenvalue<<','<<m.frequency_hz<<','<<m.relative_original_residual<<','<<r.converged<<','<<(j<7)<<"\n";
    for(std::size_t i=0;i<m.nodal_field.size();++i)fi<<n<<','<<j<<','<<k<<','<<i<<','<<m.nodal_field[i]<<"\n";}
  }
  std::array<std::pair<unsigned,unsigned>,9> pairs{{{0,4},{0,1},{1,2},{2,3},{2,7},{4,5},{6,2},{8,0},{3,4}}};
  for(unsigned k=0;k<pairs.size();++k){
   auto [i,j]=pairs[k];ScalarCavityTrackingOptions2D o;if(k==5){o.minimum_squared_principal_overlap=.4;o.minimum_assignment_margin=.1;}
   alloc::start();auto start=std::chrono::steady_clock::now();auto r=track_scalar_cavity_modes_2d(ps[i],rs[i],ps[j],rs[j],o);
   auto t=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();auto mem=alloc::stop();
   co<<n<<','<<k<<','<<t<<','<<mem.peak<<','<<mem.requests<<"\n";
   su<<n<<','<<k<<','<<i<<','<<j<<','<<o.minimum_squared_principal_overlap<<','<<o.minimum_assignment_margin<<','<<r.inputs_resolved<<','<<r.optimal_assignment_score<<','<<r.previous_groups.size()<<','<<r.current_groups.size()<<','<<r.matches.size()<<"\n";
   for(unsigned side=0;side<2;++side){const auto& gs=side?r.current_groups:r.previous_groups;const auto& as=side?r.current_audits:r.previous_audits;
    for(std::size_t z=0;z<gs.size();++z)for(auto mode:gs[z].modes)gr<<n<<','<<k<<','<<side<<','<<z<<','<<mode<<','<<int(gs[z].status)<<"\n";
    for(std::size_t z=0;z<as.size();++z)au<<n<<','<<k<<','<<side<<','<<z<<','<<as[z].action_relative_residual<<','<<as[z].eigenvalue_distance_estimate<<"\n";
   }
   for(auto c:r.candidates)ca<<n<<','<<k<<','<<c.previous_group<<','<<c.current_group<<','<<c.minimum_squared_principal_overlap<<','<<c.eligible<<"\n";
   for(auto c:r.provisional_assignments)pr<<n<<','<<k<<','<<c.previous_group<<','<<c.current_group<<','<<c.minimum_squared_principal_overlap<<','<<c.alternative_assignment_margin<<"\n";
   for(auto c:r.matches)ma<<n<<','<<k<<','<<c.previous_group<<','<<c.current_group<<','<<c.minimum_squared_principal_overlap<<','<<c.alternative_assignment_margin<<"\n";
  }
 }
 std::cout<<"21 native eigen solves, 6 synthetic transformed snapshots, 27 cavity branch tracking calls\n";
}
