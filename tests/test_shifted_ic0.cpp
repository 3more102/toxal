#include "test_framework.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include "toxal/linalg/incomplete_cholesky.hpp"
#include "toxal/io/thermal_project.hpp"
#include <array>
#include <sstream>
using namespace toxal::linalg;
namespace {
CsrMatrix failing_spd(){
 return CsrMatrix::from_triplets(4,4,{{0,0,4},{1,1,9},{2,2,9},{3,3,9},
 {0,1,3},{1,0,3},{1,2,-6},{2,1,-6},{2,3,-4},{3,2,-4},{0,3,-5},{3,0,-5}});
}
SolverOptions shifted_options(){return {10000,1e-12,1e-13,PreconditionerType::ShiftedIncompleteCholesky0};}
}
TOXAL_TEST(shifted_ic0_recovers_spd_zero_fill_pivot_without_modifying_the_system){
 const auto A=failing_spd();const std::array exact{1.,-2.,3.,.25};const auto b=A.multiply(exact);
 const auto r=solve_conjugate_gradient(A,b,shifted_options());
 TOXAL_REQUIRE(r.converged&&r.ic0_relative_shift>0&&r.ic0_factor_attempts>1);
 for(std::size_t i=0;i<exact.size();++i)TOXAL_REQUIRE_NEAR(r.solution[i],exact[i],2e-10);
 auto product=A.multiply(r.solution);double norm=0;for(std::size_t i=0;i<b.size();++i)norm=std::hypot(norm,b[i]-product[i]);
 TOXAL_REQUIRE_NEAR(r.residual_norm,norm,1e-24);
 const auto F=IncompleteCholesky0(A,r.ic0_relative_shift);
 const auto x=F.apply(b);double energy=0;for(std::size_t i=0;i<b.size();++i)energy+=b[i]*x[i];
 TOXAL_REQUIRE(energy>0);
 bool strict=false;try{(void)solve_conjugate_gradient(A,b,{100,1e-12,1e-13,PreconditionerType::IncompleteCholesky0});}catch(const std::invalid_argument&){strict=true;}TOXAL_REQUIRE(strict);
}
TOXAL_TEST(shifted_ic0_keeps_valid_unshifted_route_and_rejects_invalid_symmetry){
 const auto A=CsrMatrix::from_triplets(2,2,{{0,0,4},{1,1,3},{0,1,1},{1,0,1}});
 const std::array b{3.,-2.};
 const auto shifted=solve_conjugate_gradient(A,b,shifted_options());
 auto o=shifted_options();o.preconditioner=PreconditionerType::IncompleteCholesky0;
 const auto strict=solve_conjugate_gradient(A,b,o);
 TOXAL_REQUIRE(shifted.converged&&shifted.ic0_relative_shift==0&&shifted.ic0_factor_attempts==1);
 TOXAL_REQUIRE(shifted.solution==strict.solution&&shifted.iterations==strict.iterations);
 const auto invalid=CsrMatrix::from_triplets(2,2,{{0,0,2},{1,1,2},{0,1,1}});
 bool rejected=false;try{(void)solve_conjugate_gradient(invalid,b,shifted_options());}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
 // Positive diagonal and a shifted factor do not certify original SPD.
 const auto indefinite=CsrMatrix::from_triplets(2,2,{{0,0,1},{1,1,1},{0,1,2},{1,0,2}});
 const auto bad=solve_conjugate_gradient(indefinite,std::array{1.,-1.},shifted_options());
 TOXAL_REQUIRE(!bad.converged);
}
TOXAL_TEST(shifted_ic0_thermal_project_configuration_roundtrips_and_solves){
 using namespace toxal::model;
 ThermalProject p;p.geometry.lengths_m={.5,.25,.125};p.mesh.divisions={4,2,1};
 p.material.conductivity_w_m_k=2;p.boundaries[BoxSide::XMin]=FixedTemperature{300};p.boundaries[BoxSide::XMax]=FixedTemperature{310};
 p.solver=shifted_options();
 std::ostringstream out;toxal::io::write_thermal_project(out,p);TOXAL_REQUIRE(out.str().find("shifted_ic0")!=std::string::npos);
 std::istringstream in(out.str());const auto restored=toxal::io::read_thermal_project(in);
 TOXAL_REQUIRE(restored.solver.preconditioner==PreconditionerType::ShiftedIncompleteCholesky0);
 const auto r=solve_thermal_project(restored);TOXAL_REQUIRE(r.temperature.linear_solver.converged);
 for(std::size_t i=0;i<r.mesh.nodes.size();++i)TOXAL_REQUIRE_NEAR(r.temperature.values[i],300+20*r.mesh.nodes[i].x,1e-8);
}
