#include "test_framework.hpp"
#include <algorithm>
#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <vector>
#include <limits>
using namespace toxal::physics;
namespace {
ThermalAffineCoupon3D box_tet(){ThermalAffineCoupon3D c;c.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};c.fixed_nodes={0,1,2};c.conductivity_modes_W_m_K={{1.}};c.source_modes_W_m3={{4.}};c.min_parameters={{1.},{0.}};c.max_parameters={{2.},{1.}};return c;}
}
TOXAL_TEST(thermal_box_exact_scalar_positive_and_negative_response){
 auto c=box_tet();std::vector<double> s{1},lo{1},hi{2};
 for(double sign:{1.,-1.}){std::vector<double> w{0,0,0,sign};auto r=enclose_thermal_conductivity_box_3d(c,s,w,lo,hi);
 TOXAL_REQUIRE(r.functional_K.has_value()&&r.compliance_W_K.has_value());
 for(const auto& l:r.leaves){const double a=sign/l.lower_parameters[0],b=sign/l.upper_parameters[0];TOXAL_REQUIRE(l.functional_K.lower<=std::min(a,b)&&l.functional_K.upper>=std::max(a,b));}
 TOXAL_REQUIRE(r.compliance_W_K->lower<=1./12&&r.compliance_W_K->upper>=1./6);}
}
TOXAL_TEST(thermal_box_budget_preserves_root_cover){
 auto c=box_tet();std::vector<double> s{1},w{0,0,0,1},lo{1},hi{2};ThermalConductivityBoxOptions3D o;o.maximum_native_solves=4;o.maximum_leaf_width_K=.00001;
 auto r=enclose_thermal_conductivity_box_3d(c,s,w,lo,hi,o);TOXAL_REQUIRE(r.status==ThermalConductivityBoxStatus3D::SolveBudget&&r.leaves.size()==1&&r.native_solve_attempts==4);
 TOXAL_REQUIRE(r.leaves[0].lower_parameters==lo&&r.leaves[0].upper_parameters==hi);
}
TOXAL_TEST(thermal_box_invalid_reversed_and_unanchored){
 auto c=box_tet();std::vector<double> s{1},w{0,0,0,1},lo{1},hi{2};bool bad=false;
 try{(void)enclose_thermal_conductivity_box_3d(c,s,w,hi,lo);}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
 c.mesh.nodes.insert(c.mesh.nodes.end(),{{3,0,0},{4,0,0},{3,1,0},{3,0,1}});c.mesh.elements.push_back({4,5,6,7});c.conductivity_modes_W_m_K[0].push_back(1);c.source_modes_W_m3[0].push_back(4);w.resize(8);
 bool refused=false;try{auto r=enclose_thermal_conductivity_box_3d(c,s,w,lo,hi);refused=!r.functional_K.has_value();}catch(const std::invalid_argument&){refused=true;}TOXAL_REQUIRE(refused);
}
