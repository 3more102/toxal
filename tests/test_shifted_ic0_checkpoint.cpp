#include "test_framework.hpp"
#include "toxal/io/adaptive_electrothermal_checkpoint_3d.hpp"
#include <sstream>
TOXAL_TEST(shifted_ic0_checkpoint_preserves_nested_solver_modes){
 using namespace toxal;
 fem::TetrahedralMesh3D mesh{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
 physics::AdaptiveTransientElectrothermal3DOptions options;
 options.end_time=1.;
 options.coupling.thermal_time.solver_options.preconditioner=linalg::PreconditionerType::ShiftedIncompleteCholesky0;
 options.coupling.electrical_solver_options.preconditioner=linalg::PreconditionerType::ShiftedIncompleteCholesky0;
 io::AdaptiveElectrothermalCheckpoint3D state{.125,{300,301,302,303},.1};
 std::ostringstream out;io::write_adaptive_electrothermal_checkpoint_3d(out,mesh,"shifted_ic0",options,state);
 std::istringstream in(out.str());auto r=io::read_adaptive_electrothermal_checkpoint_3d(in,mesh,"shifted_ic0",options);
 TOXAL_REQUIRE(r.time==state.time&&r.temperature==state.temperature&&r.next_time_step==state.next_time_step);
 auto strict=options;strict.coupling.electrical_solver_options.preconditioner=linalg::PreconditionerType::IncompleteCholesky0;
 bool rejected=false;try{std::istringstream wrong(out.str());(void)io::read_adaptive_electrothermal_checkpoint_3d(wrong,mesh,"shifted_ic0",strict);}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);
}
