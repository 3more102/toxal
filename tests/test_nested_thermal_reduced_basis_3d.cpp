#include "test_framework.hpp"
#include "nested_thermal_reduced_fixture.hpp"
#include <limits>
using namespace nested_thermal_fixture;
namespace {template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}}
TOXAL_TEST(nested_thermal_transfer_and_bounded_greedy){
 auto f=fixture(2,0);auto o=options();o.maximum_fine_solves=0;
 auto a=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),o);
 TOXAL_REQUIRE(a.transferred_rank==2&&a.fine_full_solves==0&&a.stop==NestedThermalReducedStop3D::FineSolveBudget);
 TOXAL_REQUIRE(a.rounds.size()==1&&!a.rounds[0].selected_candidate);
 TOXAL_REQUIRE(a.maximum_parent_volume_relative_defect<1e-12);
 o.maximum_fine_solves=8;
 auto b=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),o);
 TOXAL_REQUIRE(b.fine_full_solves>0&&b.fine_full_solves<=8&&b.rounds.size()==b.fine_full_solves+1);
 for(auto& r:b.rounds)if(r.selected_candidate){
   auto j=*r.selected_candidate;
   TOXAL_REQUIRE(r.candidate_residuals_W[j]>r.candidate_limits_W[j]);
   TOXAL_REQUIRE(r.rank_after==r.rank_before+size_t(r.appended));
 }
 auto p=candidates()[0];auto full=fem::solve_scalar_diffusion_3d(make_affine_thermal_rise_problem_3d(b.fine_coupon,p),o.fine_training.full_solver);
 auto r=b.fine_basis.predict(p,o.training_residual);auto t=a.fine_basis.predict(p,o.training_residual);
 TOXAL_REQUIRE(full.linear_solver.converged&&r.residual_norm_W<t.residual_norm_W);
 for(auto n:b.fine_coupon.fixed_nodes)TOXAL_REQUIRE(r.trial_temperature_rise_K[n]==0);
 auto rank=o;rank.fine_training.maximum_rank=2;
 auto c=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),rank);
 TOXAL_REQUIRE(c.stop==NestedThermalReducedStop3D::RankBudget&&c.fine_full_solves==0);
 auto stalled=o;stalled.fine_training.snapshot_relative_drop=.98;stalled.maximum_fine_solves=128;
 auto un=train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),stalled);
 TOXAL_REQUIRE(un.stop==NestedThermalReducedStop3D::UnresolvedTrainingSet&&un.fine_full_solves==9&&un.fine_basis.rank()==2);
 auto wrong_faces=f.faces;wrong_faces.push_back(wrong_faces.front());
 TOXAL_REQUIRE(rejects([&]{(void)train_nested_thermal_reduced_basis_3d(f.coupon,wrong_faces,seeds(),candidates(),o);}));
 auto invalid_tolerance=o;invalid_tolerance.training_residual.relative_residual_tolerance=-1;
 TOXAL_REQUIRE(rejects([&]{(void)train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),invalid_tolerance);}));
 auto invalid=o;invalid.maximum_fine_nodes=3;
 TOXAL_REQUIRE(rejects([&]{(void)train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),candidates(),invalid);}));
 auto ff=f.faces;ff.erase(ff.begin(),ff.begin()+ff.size()/2);
 TOXAL_REQUIRE(rejects([&]{(void)train_nested_thermal_reduced_basis_3d(f.coupon,ff,seeds(),candidates(),o);}));
 auto bad=candidates();bad[0].conductivity_weights[0]=std::numeric_limits<double>::quiet_NaN();
 TOXAL_REQUIRE(rejects([&]{(void)train_nested_thermal_reduced_basis_3d(f.coupon,f.faces,seeds(),bad,o);}));
}
