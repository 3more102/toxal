#include "test_framework.hpp"
#include "toxal/linalg/csr_goal_certificate.hpp"
#include "toxal/linalg/csr_goal_adaptive.hpp"
#include "toxal/linalg/csr_block_response.hpp"
#include "toxal/linalg/passive_graph_kron.hpp"
#include "toxal/linalg/passive_graph_sensitivity.hpp"
#include "toxal/linalg/passive_graph_box.hpp"
#include "toxal/linalg/passive_graph_box_partition.hpp"
#include "toxal/linalg/scheduled_driven_graph.hpp"
#include <cmath>
using namespace toxal::linalg;
TOXAL_TEST(g6_wave1_common_steady_graph_csr_goal_and_block){
 // L=[3,-1;-1,2], q=[3,4], x=[2,3], c=[1,-1], y=[1/5,-2/5].
 auto A=CsrMatrix::from_triplets(2,2,{{0,0,3},{0,1,-1},{1,0,-1},{1,1,2}});
 std::vector<double>s{2,1},q{3,4},c{1,-1};std::vector<PassiveGraphLink>e{{0,1,1}};
 auto r=passive_graph_sensitivity(s,e,q,c);
 TOXAL_REQUIRE(r.status==GraphSensitivityStatus::Available&&r.primal==std::vector<double>({2,3}));
 auto cert=certify_csr_goal(A,q,c,r.primal,r.adjoint);
 TOXAL_REQUIRE(cert.status==GoalCertificateStatus::Certified&&cert.lower<=-1&&cert.upper>=-1);
 auto opt=solve_adaptive_csr_goal(A,q,c);
 TOXAL_REQUIRE(opt.enclosure_available&&opt.lower<=-1&&opt.upper>=-1);
 std::vector<double>b{q[0],q[1],c[0],c[1]},x{r.primal[0],r.primal[1],r.adjoint[0],r.adjoint[1]};
 auto block=certify_csr_block_response(A,2,b,x);
 TOXAL_REQUIRE(block.status==BlockResponseStatus::Certified);
 for(double d:{-1.,1.}){
  auto direction=[&](const std::vector<double>&m){return m[0]+d*(m[1]+m[2])+m[3];};
  double exact=18-2*d+.6;
  TOXAL_REQUIRE(direction(block.lower)<=exact+1e-13&&direction(block.upper)>=exact-1e-13);
 }
}
TOXAL_TEST(g6_wave1_steady_reduction_transient_equilibrium_box){
 std::vector<double>s{2,1},q{3,4};std::vector<PassiveGraphLink>e{{0,1,1}};
 auto reduced=reduce_passive_graph(s,e,q,{});
 TOXAL_REQUIRE(reduced.status==KronStatus::Reduced);
 auto x=reconstruct_passive_graph(reduced,{});
 TOXAL_REQUIRE(x==std::vector<double>({2,3}));
 DrivenGraphSegment a{{1,3},s,q,e,2},b{{1,3},s,q,e,3};
 auto r=propagate_driven_graph_schedule(std::vector<DrivenGraphSegment>{a,b},x);
 TOXAL_REQUIRE(r.status==DrivenGraphScheduleStatus::Converged);
 for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE(std::abs(r.field[i]-x[i])<=r.temperature_truncation_estimate+1e-12);
 TOXAL_REQUIRE(std::abs(r.sink_energy-35)<=r.sink_energy_truncation_estimate+1e-11);
 std::vector<GraphBoxInterval>sb{{2,2},{1,1}},qb{{3,3},{4,4}};
 std::vector<GraphBoxLink>eb{{0,1,{1,1}}};
 auto direct=enclose_passive_graph_box(sb,eb,qb);auto part=partition_passive_graph_box(sb,eb,qb);
 TOXAL_REQUIRE(direct.status==GraphBoxStatus::Certified&&part.status==GraphBoxCoverStatus::Certified);
 for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE(direct.lower[i]<=x[i]&&x[i]<=direct.upper[i]&&part.lower[i]<=x[i]&&x[i]<=part.upper[i]);
}
