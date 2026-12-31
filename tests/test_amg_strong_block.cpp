#include "amg_strong_block_fixture.hpp"
#include <iostream>
#include <stdexcept>
using namespace fixture;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){try{
 auto f=make(32,16,false,true,false,true);
 SolverOptions o{50,1e-9,1e-13,PreconditionerType::None};
 AlgebraicMultigridOptions p,b;b.smoother_block_size=32;
 auto r=solve_algebraic_multigrid_cg(f.A,f.b,o,p),s=solve_algebraic_multigrid_cg(f.A,f.b,o,b);
 req(!r.solver.converged&&s.solver.converged,"fixed-budget anisotropic distinction");
 req(r.level_sizes==s.level_sizes&&r.level_nonzeros==s.level_nonzeros,"identical coarse graphs");
 req(s.level_max_smoother_block.front()==32,"strong bounded block");
 for(size_t i=0;i<s.level_sizes.size();i++)req(s.level_smoother_factor_entries[i]<=32*s.level_sizes[i],"bounded factor storage");
 auto again=solve_algebraic_multigrid_cg(f.A,f.b,o,b);req(again.solver.solution==s.solver.solution,"deterministic repeat");
 auto q=make(5,12,true,true,false);
 std::vector<double> u(q.A.rows()),v(q.A.rows());
 for(size_t i=0;i<u.size();i++){u[i]=std::sin(.7*i);v[i]=std::cos(.3*i);}
 auto dot=[](auto& a,auto& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.);};
 for(size_t levels:{1u,32u}){
  b.max_levels=levels;b.smoother_block_size=5;b.coarse_size=2;
  auto bu=apply_algebraic_multigrid(q.A,u,b),bv=apply_algebraic_multigrid(q.A,v,b);
  req(std::abs(dot(u,bv)-dot(v,bu))<1e-9*std::max({1.,std::abs(dot(u,bv)),std::abs(dot(v,bu))}),"symmetric block V-cycle");
  req(dot(u,bu)>0&&dot(v,bv)>0,"positive inverse action");
 }
 auto rejects=[&](auto z){try{(void)apply_algebraic_multigrid(q.A,u,z);return false;}catch(const std::invalid_argument&){return true;}};
 b.smoother_block_size=65;req(rejects(b),"size cap");b.smoother_block_size=5;b.strong_connection_ratio=0;req(rejects(b),"strength cap");
 std::cout<<"Native strong-block AMG fixed-budget, unchanged hierarchy, symmetry/positive inverse and guards passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
