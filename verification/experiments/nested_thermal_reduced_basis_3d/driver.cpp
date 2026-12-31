#include "../../../tests/nested_thermal_reduced_fixture.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
using namespace nested_thermal_fixture;
using Clock=std::chrono::steady_clock;
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream s(out/"summary.csv"),ns(out/"nodes.csv"),cs(out/"cells.csv"),mp(out/"midpoints.csv"),pp(out/"parameters.csv"),rr(out/"rounds.csv"),vf(out/"fields.csv"),tim(out/"timing.csv");
 for(auto*a:{&s,&ns,&cs,&mp,&pp,&rr,&vf,&tim})*a<<std::setprecision(17);
 s<<"case,n,kind,coarse_nodes,coarse_cells,fine_nodes,fine_cells,seed_rank,fine_solves,rank,direct_rank,stop,volume_defect\n";
 ns<<"case,level,node,x,y,z,fixed\n";cs<<"case,level,cell,a,b,c,d,parent,k0,k1,f0,f1\n";
 mp<<"case,node,left,right\n";pp<<"case,type,index,k0,k1,f0,f1\n";
 rr<<"case,round,rank_before,rank_after,selected,appended,iterations,candidate,residual,limit\n";
 vf<<"case,heldout,route,node,predicted,full,residual,limit,status\n";tim<<"case,transfer_seconds,enriched_seconds,direct_seconds\n";
 int id=0;
 for(unsigned n:{2,3,4}){
   const int kind=n>2;auto f=fixture(n,kind);auto o=options(),transfer=o;transfer.maximum_fine_solves=0;
   auto start=Clock::now();auto a=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),transfer);
   auto t1=Clock::now();auto b=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),o);auto t2=Clock::now();
   auto d=train_thermal_reduced_basis_3d(b.fine_coupon,candidates(),o.fine_training);auto t3=Clock::now();
   tim<<id<<','<<std::chrono::duration<double>(t1-start).count()<<','<<std::chrono::duration<double>(t2-t1).count()<<','<<std::chrono::duration<double>(t3-t2).count()<<'\n';
   s<<id<<','<<n<<','<<kind<<','<<f.coupon.mesh.nodes.size()<<','<<f.coupon.mesh.elements.size()<<','<<b.fine_coupon.mesh.nodes.size()<<','<<b.fine_coupon.mesh.elements.size()<<','<<b.transferred_rank<<','<<b.fine_full_solves<<','<<b.fine_basis.rank()<<','<<d.rank()<<','<<int(b.stop)<<','<<b.maximum_parent_volume_relative_defect<<'\n';
   for(int level:{0,1}){
    const auto&p=level?b.fine_coupon:f.coupon;std::vector<bool>fixed(p.mesh.nodes.size());for(auto i:p.fixed_nodes)fixed[i]=true;
    for(size_t i=0;i<fixed.size();++i){auto q=p.mesh.nodes[i];ns<<id<<','<<level<<','<<i<<','<<q.x<<','<<q.y<<','<<q.z<<','<<fixed[i]<<'\n';}
    for(size_t i=0;i<p.mesh.elements.size();++i){auto v=p.mesh.elements[i];cs<<id<<','<<level<<','<<i<<','<<v[0]<<','<<v[1]<<','<<v[2]<<','<<v[3]<<','<<(level?b.refinement.parent_elements[i]:i)<<','<<p.conductivity_modes_W_m_K[0][i]<<','<<p.conductivity_modes_W_m_K[1][i]<<','<<p.source_modes_W_m3[0][i]<<','<<p.source_modes_W_m3[1][i]<<'\n';}
   }
   for(size_t j=0;j<b.refinement.midpoint_parent_edges.size();++j){auto e=b.refinement.midpoint_parent_edges[j];mp<<id<<','<<b.refinement.coarse_node_count+j<<','<<e[0]<<','<<e[1]<<'\n';}
   for(int kindp:{0,1,2}){auto pars=kindp==0?seeds():kindp==1?candidates():heldout();
    for(size_t i=0;i<pars.size();++i){auto p=pars[i];pp<<id<<','<<kindp<<','<<i<<','<<p.conductivity_weights[0]<<','<<p.conductivity_weights[1]<<','<<p.source_weights[0]<<','<<p.source_weights[1]<<'\n';}}
   for(size_t i=0;i<b.rounds.size();++i){auto&r=b.rounds[i];
    for(size_t j=0;j<r.candidate_residuals_W.size();++j)rr<<id<<','<<i<<','<<r.rank_before<<','<<r.rank_after<<','<<(r.selected_candidate?long(*r.selected_candidate):-1)<<','<<r.appended<<','<<r.fine_linear_iterations<<','<<j<<','<<r.candidate_residuals_W[j]<<','<<r.candidate_limits_W[j]<<'\n';}
   auto held=heldout();for(size_t i=0;i<held.size();++i){
    auto full=fem::solve_scalar_diffusion_3d(make_affine_thermal_rise_problem_3d(b.fine_coupon,held[i]),o.fine_training.full_solver);
    if(!full.linear_solver.converged)throw std::runtime_error("heldout full solve failed");
    for(int route=0;route<3;++route){
     auto r=(route==0?a.fine_basis:route==1?b.fine_basis:d).predict(held[i],o.training_residual);
     for(size_t j=0;j<full.values.size();++j)vf<<id<<','<<i<<','<<route<<','<<j<<','<<r.trial_temperature_rise_K[j]<<','<<full.values[j]<<','<<r.residual_norm_W<<','<<r.residual_limit_W<<','<<int(r.status)<<'\n';
    }
   }++id;
 }
 std::cout<<id<<" nested thermal fixtures\n";
}
