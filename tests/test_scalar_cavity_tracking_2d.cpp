#include "test_framework.hpp"
#include "scalar_cavity_tracking_fixture.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
using namespace toxal::optics;
using namespace scalar_tracking_fixture;
TOXAL_TEST(scalar_cavity_tracking_native_crossing_preserves_branch_not_index){
 auto p=square(4,-1.),q=square(4,1.);auto a=solve(p),b=solve(q);
 TOXAL_REQUIRE(a.converged&&b.converged);
 auto r=track_scalar_cavity_modes_2d(p,a,q,b);
 TOXAL_REQUIRE(r.inputs_resolved);
 bool cross=false;for(auto m:r.matches){auto x=r.previous_groups[m.previous_group].modes,y=r.current_groups[m.current_group].modes;if(x==std::vector<std::size_t>{1}&&y==std::vector<std::size_t>{2})cross=true;}
 TOXAL_REQUIRE(cross);
}
TOXAL_TEST(scalar_cavity_tracking_degenerate_rotations_match_subspace_only){
 auto p=square(4,0.);auto a=solve(p),b=a;rotate(b,1,.83);
 auto r=track_scalar_cavity_modes_2d(p,a,p,b);
 TOXAL_REQUIRE(r.inputs_resolved);
 bool matched=false;for(auto m:r.matches){auto x=r.previous_groups[m.previous_group].modes;if(x.size()==2&&x.front()==1){TOXAL_REQUIRE_NEAR(m.minimum_squared_principal_overlap,1.,1e-10);matched=true;}}
 TOXAL_REQUIRE(matched);
 TOXAL_REQUIRE(r.previous_groups.back().status==ScalarCavityBranchStatus2D::TerminalGuardGroup);
}
TOXAL_TEST(scalar_cavity_tracking_split_merge_abstains_and_mutant_fails){
 auto p=square(4,-1.),q=square(4,0.);auto a=solve(p),b=solve(q);
 auto r=track_scalar_cavity_modes_2d(p,a,q,b);
 TOXAL_REQUIRE(r.inputs_resolved);
 for(auto m:r.matches){auto x=r.previous_groups[m.previous_group].modes;TOXAL_REQUIRE(x!=std::vector<std::size_t>{1}&&x!=std::vector<std::size_t>{2});}
 a.modes[0].scaled_eigenvalue*=1.2;a.modes[0].relative_original_residual=0.;
 r=track_scalar_cavity_modes_2d(p,a,q,b);TOXAL_REQUIRE(!r.inputs_resolved&&r.matches.empty());
}
TOXAL_TEST(scalar_cavity_tracking_ambiguity_margin_and_guard){
 auto p=square(4,-1.);auto a=solve(p);ScalarCavityTrackingOptions2D o;o.minimum_assignment_margin=1.;
 auto r=track_scalar_cavity_modes_2d(p,a,p,a,o);TOXAL_REQUIRE(r.inputs_resolved&&r.matches.empty());
 TOXAL_REQUIRE(r.previous_groups.front().status==ScalarCavityBranchStatus2D::AmbiguousAssignment);
 TOXAL_REQUIRE(!r.provisional_assignments.empty());
 for(auto m:r.provisional_assignments)TOXAL_REQUIRE(m.alternative_assignment_margin<=o.minimum_assignment_margin);
 TOXAL_REQUIRE(r.previous_groups.back().status==ScalarCavityBranchStatus2D::TerminalGuardGroup);
}
TOXAL_TEST(scalar_cavity_tracking_native_rotated_splitting_withholds_ambiguous_assignment){
 auto p=square(4,1.),q=square(4,1.,1e-6,std::numbers::pi/4.);
 auto a=solve(p),b=solve(q);TOXAL_REQUIRE(a.converged&&b.converged);
 ScalarCavityTrackingOptions2D o;o.minimum_squared_principal_overlap=.4;o.minimum_assignment_margin=.1;
 auto r=track_scalar_cavity_modes_2d(p,a,q,b,o);
 TOXAL_REQUIRE(r.inputs_resolved);
 for(auto&g:r.previous_groups)if(g.modes==std::vector<std::size_t>{1}||g.modes==std::vector<std::size_t>{2})TOXAL_REQUIRE(g.status==ScalarCavityBranchStatus2D::AmbiguousAssignment);
}
