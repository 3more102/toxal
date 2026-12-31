#include "test_framework.hpp"
#include "toxal/physics/maxwell_3d.hpp"
#include <cmath>
using namespace toxal::fem;
TOXAL_TEST(nedelec_dilation_covariance_across_numeric_range) {
 for(double L:{1e-100,1e-90,1e-80,1e-70,1e-9,1.,1e3,1e70,1e80,1e90,1e100}) {
  TetrahedralMesh3D mesh{{{0,0,0},{L,0,0},{0,L,0},{0,0,L}},{{0,1,2,3}}};
  mesh.validate();
  auto m=nedelec_element_matrices_3d(make_nedelec_tetrahedron_3d(mesh,0));
  TOXAL_REQUIRE_NEAR(m.mass[0][0]/L,1./12,1e-14);
  TOXAL_REQUIRE_NEAR(m.curl_curl[0][0]*L,4./3,1e-14);
 }
}
TOXAL_TEST(nedelec_invalid_volume_rejects_direct_element_input) {
 auto c=make_nedelec_tetrahedron_3d({{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}},0);
 for(double bad:{0.,-1.}){c.volume=bad;bool rejected=false;try{(void)nedelec_element_matrices_3d(c);}catch(const std::invalid_argument&){rejected=true;}TOXAL_REQUIRE(rejected);}
}
