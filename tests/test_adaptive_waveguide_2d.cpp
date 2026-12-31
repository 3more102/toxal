#include "test_framework.hpp"
#include "toxal/physics/adaptive_waveguide_2d.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
using namespace toxal;
using namespace toxal::physics;
namespace {
WaveguideModeProblem2D slab(WaveguidePolarization2D pol=WaveguidePolarization2D::TE_Ez){
 WaveguideModeProblem2D p;p.mesh=fem::make_rectangle_mesh_2d(-.5e-6,.5e-6,-3e-6,3e-6,2,12).mesh;
 p.polarization=pol;p.vacuum_wavelength_m=1.55e-6;p.cladding_index=1.45;
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)if(std::abs(std::abs(p.mesh.nodes[i].y)-3e-6)<1e-18)p.dirichlet_boundary_nodes.push_back(i);
 for(auto e:p.mesh.elements){double y=0.;for(auto i:e)y+=p.mesh.nodes[i].y/3.;double n=std::abs(y)<.5e-6?1.72:1.45;p.materials.push_back({n*n,1.});}
 return p;
}
double area(const fem::TriangleMesh2D&m){double sum=0.;for(auto e:m.elements){auto a=m.nodes[e[0]],b=m.nodes[e[1]],c=m.nodes[e[2]];sum+=std::abs((b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x))/2;}return sum;}
}
TOXAL_TEST(adaptive_waveguide_local_conforming_refinement_and_affine_prolongation){
 auto p=slab();
 std::vector<std::size_t> marked{0,2,3,12,13,18};auto r=refine_waveguide_cells_2d(p,marked);
 TOXAL_REQUIRE(r.problem.mesh.elements.size()>p.mesh.elements.size()&&r.problem.mesh.elements.size()<4*p.mesh.elements.size());
 TOXAL_REQUIRE_NEAR(area(p.mesh),area(r.problem.mesh),1e-24);
 std::vector<double> u;for(auto x:p.mesh.nodes)u.push_back(1+1e6*x.x-2e6*x.y);auto v=prolong_waveguide_field_2d(r,u);
 for(std::size_t i=0;i<v.size();++i){auto x=r.problem.mesh.nodes[i];TOXAL_REQUIRE_NEAR(v[i],1+1e6*x.x-2e6*x.y,1e-12);}
 for(std::size_t i=0;i<r.parent_elements.size();++i)TOXAL_REQUIRE(r.problem.materials[i].relative_permittivity==p.materials[r.parent_elements[i]].relative_permittivity);
 TOXAL_REQUIRE_NEAR(waveguide_field_squared_overlap_2d(r.problem.mesh,v,v),1.,1e-14);
}
TOXAL_TEST(adaptive_waveguide_estimator_amplitude_invariant_and_overlap_scale){
 auto p=slab();auto r=solve_waveguide_modes_2d(p,2);TOXAL_REQUIRE(r.converged&&!r.modes.empty());auto m=r.modes[0];
 auto a=estimate_waveguide_residual_2d(p,m);for(auto&x:m.scalar_field)x*=-1e-60;
 auto b=estimate_waveguide_residual_2d(p,m);
 TOXAL_REQUIRE(a.relative_indicator>0.&&a.interior_jump_squared>0.);
 TOXAL_REQUIRE_NEAR(a.relative_indicator,b.relative_indicator,1e-12);
 TOXAL_REQUIRE_NEAR(waveguide_field_squared_overlap_2d(p.mesh,r.modes[0].scalar_field,m.scalar_field),1.,1e-13);
}
TOXAL_TEST(adaptive_waveguide_refines_and_propagates_limit){
 auto p=slab();AdaptiveWaveguideOptions2D o;o.maximum_refinements=2;o.target_relative_indicator=1e-12;o.eigen.max_subspace=256;
 auto r=solve_adaptive_waveguide_2d(p,o);
 TOXAL_REQUIRE(r.status==AdaptiveWaveguideStatus2D::RefinementLimit&&r.history.size()==3);
 TOXAL_REQUIRE(r.history.back().relative_indicator<r.history.front().relative_indicator);
 TOXAL_REQUIRE(r.history.back().squared_overlap_from_previous>.8);
 o.maximum_cells=p.mesh.elements.size();auto q=solve_adaptive_waveguide_2d(p,o);
 TOXAL_REQUIRE(q.status==AdaptiveWaveguideStatus2D::CellLimit&&q.history.size()==1);
}
TOXAL_TEST(adaptive_waveguide_unresolved_and_rejected_overlap){
 auto p=slab();for(auto&m:p.materials)m.relative_permittivity=p.cladding_index*p.cladding_index;
 auto r=solve_adaptive_waveguide_2d(p);TOXAL_REQUIRE(r.status==AdaptiveWaveguideStatus2D::UnresolvedMode&&r.history.empty());
 p=slab();AdaptiveWaveguideOptions2D o;o.maximum_refinements=1;o.minimum_squared_overlap=1.;o.target_relative_indicator=1e-12;o.eigen.max_subspace=256;
 r=solve_adaptive_waveguide_2d(p,o);TOXAL_REQUIRE(r.status==AdaptiveWaveguideStatus2D::OverlapRejected&&r.history.size()==1);
}

TOXAL_TEST(adaptive_waveguide_all_small_mesh_mark_patterns_are_conforming){
 auto p=slab();p.mesh=fem::make_rectangle_mesh_2d(0,1,0,1,2,2).mesh;p.dirichlet_boundary_nodes.clear();p.materials.assign(p.mesh.elements.size(),{2.,1.});
 for(unsigned mask=1;mask<256;++mask){
  std::vector<std::size_t> marks;for(unsigned i=0;i<8;++i)if(mask&(1u<<i))marks.push_back(i);
  auto r=refine_waveguide_cells_2d(p,marks);
  TOXAL_REQUIRE_NEAR(area(r.problem.mesh),1.,1e-14);
  std::map<fem::BoundaryEdge2D,unsigned> ed;
  for(auto e:r.problem.mesh.elements)for(unsigned i=0;i<3;++i){auto a=e[i],b=e[(i+1)%3];++ed[{std::min(a,b),std::max(a,b)}];}
  double perimeter=0.;for(auto[e,c]:ed){TOXAL_REQUIRE(c==1||c==2);if(c==1){
   auto a=r.problem.mesh.nodes[e[0]],b=r.problem.mesh.nodes[e[1]];
   TOXAL_REQUIRE((a.x==b.x&&(a.x==0||a.x==1))||(a.y==b.y&&(a.y==0||a.y==1)));
   perimeter+=std::hypot(a.x-b.x,a.y-b.y);
  }}
  TOXAL_REQUIRE_NEAR(perimeter,4.,1e-14);
 }
}
TOXAL_TEST(adaptive_waveguide_indicator_reached_is_explicit){
 auto p=slab(WaveguidePolarization2D::TM_Hz);AdaptiveWaveguideOptions2D o;
 o.maximum_refinements=3;o.target_relative_indicator=.5;o.eigen.max_subspace=256;
 auto r=solve_adaptive_waveguide_2d(p,o);
 TOXAL_REQUIRE(r.status==AdaptiveWaveguideStatus2D::IndicatorReached&&r.history.size()==2);
 TOXAL_REQUIRE(r.history.back().relative_indicator<=.5);
}
