#include "toxal/physics/maxwell_order2_shifted_solver_3d.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal;using namespace physics;
void check(bool b,const char* m){if(!b)throw std::runtime_error(m);}
int main(){try{
 auto mesh=fem::make_box_mesh_3d(0,1,0,1,0,1,2,2,2).mesh;
 std::vector<MaxwellCellMaterial3D> materials(mesh.elements.size(),{{1,0},1});
 auto a=assemble_maxwell_cavity_order2_3d(mesh,materials);
 auto op=prepare_maxwell_order2_shifted_3d(a,10.);
 for(size_t i=0;i<op.original.rows();i++){
  check(std::abs(op.scaled.at(i,i)-1)<1e-12,"unit block diagonal");
  check(std::abs(op.scaled.at(i,i^1))<1e-12,"off-diagonal entity decorrelation");
 }
 std::vector<double> x(op.original.rows());
 for(size_t i=0;i<x.size();i++)x[i]=std::sin(.1*(i+1));
 auto b=op.original.multiply(x);
 auto r=solve_maxwell_order2_shifted_3d(op,b,3000,1e-10,1e-14);
 check(r.converged&&r.original_residual_norm<=r.original_target,"native original residual certification");
 for(size_t i=0;i<x.size();i++)check(std::abs(r.field[i]-x[i])<1e-7,"manufactured field");
 auto stop=solve_maxwell_order2_shifted_3d(op,b,1,1e-14,1e-20);check(!stop.converged,"iteration limit");
 std::fill(b.begin(),b.end(),0);auto zero=solve_maxwell_order2_shifted_3d(op,b);
 check(zero.converged&&zero.original_residual_norm==0,"zero rhs");
 auto rejects=[&](auto f){try{f();return false;}catch(const std::invalid_argument&){return true;}};
 check(rejects([&]{(void)prepare_maxwell_order2_shifted_3d(a,0);}),"positive shift");
 check(rejects([&]{auto q=a;q.free_dofs[1]=q.free_dofs[0];(void)prepare_maxwell_order2_shifted_3d(q,1);}),"duplicate pair");
 check(rejects([&]{auto q=a;q.free_dofs.pop_back();(void)prepare_maxwell_order2_shifted_3d(q,1);}),"missing pair");
 check(rejects([&]{auto q=a;q.stiffness=linalg::CsrMatrix::from_triplets(a.stiffness.rows(),a.stiffness.columns(),{{0,1,123.}});(void)prepare_maxwell_order2_shifted_3d(q,1);}),"asymmetric input");
 check(rejects([&]{auto q=a;q.stiffness=linalg::CsrMatrix::from_triplets(a.stiffness.rows(),a.stiffness.columns(),{{0,1,123.},{1,0,123.}});(void)prepare_maxwell_order2_shifted_3d(q,1);}),"indefinite pair");
 // H(curl) geometric scale: K~L^-1, M~L, alpha~L^-2.
 for(double scale:{1e-4,1e4}){
  auto scaled_mesh=mesh;
  for(auto& node:scaled_mesh.nodes){node.x*=scale;node.y*=scale;node.z*=scale;}
  auto scaled_a=assemble_maxwell_cavity_order2_3d(scaled_mesh,materials);
  auto scaled_op=prepare_maxwell_order2_shifted_3d(scaled_a,10./(scale*scale));
  for(size_t i=0;i<op.original.rows();i++)for(size_t j=0;j<op.original.rows();j++)
    check(std::abs(op.scaled.at(i,j)-scaled_op.scaled.at(i,j))<2e-12,"geometric covariance");
  auto bb=scaled_op.original.multiply(x);
  auto rr=solve_maxwell_order2_shifted_3d(scaled_op,bb,3000,1e-10,1e-30);
  check(rr.converged,"scaled original residual");
  for(size_t i=0;i<x.size();i++)check(std::abs(rr.field[i]-x[i])<1e-7,"scaled exact field");
 }
 std::cout<<"native block transform, residual, invalid pairs, indefinite/asymmetric and budget controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
