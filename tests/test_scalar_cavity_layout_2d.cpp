#include "test_framework.hpp"
#include "toxal/physics/scalar_cavity_layout_2d.hpp"
#include <cmath>
using namespace toxal;
using namespace toxal::optics;
namespace {
fem::TriangleMesh2D mesh(unsigned nx=6,unsigned ny=4){
 return fem::make_rectangle_mesh_2d(0,1.2e-6,0,.8e-6,nx,ny).mesh;
}
ScalarCavityLayoutOptions2D options(const fem::TriangleMesh2D& m){
 ScalarCavityLayoutOptions2D o;o.high_material_area_fraction=.4;
 for(auto t:m.elements){double x=0;for(auto i:t)x+=m.nodes[i].x/3;o.cell_groups.push_back(x<.4e-6?0:x<.8e-6?1:2);}
 o.max_iterations=50;o.projected_tolerance=1e-5;return o;
}
linalg::SparseSymmetricEigenOptions eigen(){linalg::SparseSymmetricEigenOptions e;e.max_modes=3;e.max_subspace=96;e.relative_tolerance=1e-9;return e;}
template<class F>void rejects(F f){bool b=false;try{f();}catch(const std::invalid_argument&){b=true;}TOXAL_REQUIRE(b);}
}
TOXAL_TEST(scalar_cavity_layout_eigen_derivative_feasible_direction){
 auto m=mesh();auto o=options(m);std::vector<double>x{.3,.6,.3};
 auto r=evaluate_scalar_cavity_layout_2d(m,x,o,eigen());
 auto p=x,q=x;p[0]+=.0001;p[1]-=.0001;q[0]-=.0001;q[1]+=.0001;
 auto a=evaluate_scalar_cavity_layout_2d(m,p,o,eigen()),b=evaluate_scalar_cavity_layout_2d(m,q,o,eigen());
 TOXAL_REQUIRE_NEAR(r.gradient[0]-r.gradient[1],(a.objective-b.objective)/.0002,1e-6);
 o.objective=ScalarCavityLayoutObjective::MatchEigenvalue;o.target_scaled_eigenvalue=r.scaled_eigenvalue*.9;
 r=evaluate_scalar_cavity_layout_2d(m,x,o,eigen());a=evaluate_scalar_cavity_layout_2d(m,p,o,eigen());b=evaluate_scalar_cavity_layout_2d(m,q,o,eigen());
 TOXAL_REQUIRE_NEAR(r.gradient[0]-r.gradient[1],(a.objective-b.objective)/.0002,1e-7);
}
TOXAL_TEST(scalar_cavity_layout_area_and_monotone_local_search){
 auto m=mesh();auto o=options(m);auto r=optimize_scalar_cavity_layout_2d(m,o,eigen());
 TOXAL_REQUIRE(r.accepted_steps>0&&r.evaluation.objective<r.trials.front().objective);
 double last=r.trials.front().objective;
 for(std::size_t i=1;i<r.trials.size();++i){const auto& t=r.trials[i];
  TOXAL_REQUIRE_NEAR(t.area_fraction,.4,1e-12);for(auto x:t.densities)TOXAL_REQUIRE(x>=0&&x<=1);
  if(t.accepted){TOXAL_REQUIRE(t.objective<last&&!t.gap_rejected);last=t.objective;}}
 auto a=o;a.high_material_area_fraction=0;
 auto z=optimize_scalar_cavity_layout_2d(m,a,eigen());
 TOXAL_REQUIRE(z.stop_reason==ScalarCavityLayoutStop2D::ProjectedStationary&&z.accepted_steps==0);
}
TOXAL_TEST(scalar_cavity_layout_target_and_unequal_areas){
 auto m=mesh();auto o=options(m);for(auto& g:o.cell_groups)if(g==2)g=1;
 std::vector<double>x{.4,.4};auto u=evaluate_scalar_cavity_layout_2d(m,x,o,eigen());
 o.objective=ScalarCavityLayoutObjective::MatchEigenvalue;o.target_scaled_eigenvalue=u.scaled_eigenvalue*.96;
 auto r=optimize_scalar_cavity_layout_2d(m,o,eigen());
 TOXAL_REQUIRE(r.evaluation.objective<r.trials.front().objective);
 TOXAL_REQUIRE_NEAR(r.group_area_weights[0],1./3,1e-12);
 TOXAL_REQUIRE_NEAR(r.group_area_weights[1],2./3,1e-12);
 for(auto& t:r.trials)TOXAL_REQUIRE_NEAR(t.area_fraction,.4,1e-12);
}
TOXAL_TEST(scalar_cavity_layout_rejects_degenerate_gap_and_bad_density){
 auto m=mesh();auto o=options(m);
 rejects([&]{(void)evaluate_scalar_cavity_layout_2d(m,std::vector<double>{.1,.1,.1},o,eigen());});
 auto bad=o;bad.cell_groups[0]=m.elements.size();
 rejects([&]{(void)optimize_scalar_cavity_layout_2d(m,bad,eigen());});
 bad=o;bad.min_relative_gap=10;
 rejects([&]{(void)optimize_scalar_cavity_layout_2d(m,bad,eigen());});
 auto sq=fem::make_rectangle_mesh_2d(0,1e-6,0,1e-6,8,8).mesh;
 ScalarCavityLayoutOptions2D square;square.mode_index=1;square.min_relative_gap=.05;square.cell_groups.assign(sq.elements.size(),0);
 rejects([&]{(void)evaluate_scalar_cavity_layout_2d(sq,std::vector<double>{.5},square,eigen());});
}
