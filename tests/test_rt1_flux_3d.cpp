#include "test_framework.hpp"
#include "toxal/fem/rt1_flux_3d.hpp"
#include <cmath>
#include <algorithm>
#include <stdexcept>
using namespace toxal::fem;
namespace {
Point3D exact(Point3D x){double b=.2*x.x-.3*x.y+.7*x.z;return {1.+x.y+x.x*b,-2.+2*x.z+x.y*b,.3-x.x+x.z*b};}
double src(Point3D x){return 4*(.2*x.x-.3*x.y+.7*x.z);}
double dot3(Point3D a,Point3D b){return a.x*b.x+a.y*b.y+a.z*b.z;}
struct Fixture{
 TetrahedralMesh3D mesh;std::vector<std::array<double,3>> trace;std::vector<std::array<double,4>> source;
 Fixture(TetrahedralMesh3D m):mesh(std::move(m)){
  auto fs=enumerate_rt1_flux_faces_3d(mesh);for(auto f:fs){std::array<double,3>a{};for(unsigned j=0;j<3;++j)a[j]=dot3(exact(mesh.nodes[f.nodes[j]]),f.first_outward_unit_normal);trace.push_back(a);}
  for(auto c:mesh.elements){std::array<double,4>a{};for(unsigned j=0;j<4;++j)a[j]=src(mesh.nodes[c[j]]);source.push_back(a);}
 }
};
template<class F>bool rejects(F f){try{f();}catch(const std::invalid_argument&){return true;}return false;}
}
TOXAL_TEST(rt1_flux_exact_quadratic_and_orientation){
 auto m=make_box_mesh_3d(-.5,1.,.13,1.4,-.2,.9,2,2,2).mesh;
 for(unsigned i=0;i<m.elements.size();i+=2)std::swap(m.elements[i][1],m.elements[i][2]);
 // Skew the entire mesh by a nonsingular affine map.
 for(auto&x:m.nodes){x={x.x+.23*x.y,x.y-.17*x.z,x.z+.08*x.x};}
 Fixture f(m);auto r=reconstruct_rt1_flux_3d(m,f.trace,f.source);TOXAL_REQUIRE(r.audit_pass);
 for(const auto&c:r.cells)for(auto b:std::vector<std::array<double,4>>{{.25,.25,.25,.25},{.1,.2,.3,.4},{.2,.3,.5,0}}){Point3D p{};for(unsigned i=0;i<4;++i){p.x+=b[i]*c.vertices[i].x;p.y+=b[i]*c.vertices[i].y;p.z+=b[i]*c.vertices[i].z;}auto a=evaluate_rt1_flux_3d(c,b),e=exact(p);TOXAL_REQUIRE_NEAR(a.x,e.x,1e-12);TOXAL_REQUIRE_NEAR(a.y,e.y,1e-12);TOXAL_REQUIRE_NEAR(a.z,e.z,1e-12);TOXAL_REQUIRE_NEAR(evaluate_rt1_divergence_3d(c,b),src(p),1e-11);}
}
TOXAL_TEST(rt1_flux_rejects_incompatible_and_nonfinite_data){
 Fixture f(make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh);
 auto s=f.source;s[0][0]+=1.;
 TOXAL_REQUIRE(rejects([&]{(void)reconstruct_rt1_flux_3d(f.mesh,f.trace,s);}));
 auto t=f.trace;t[0][0]=INFINITY;TOXAL_REQUIRE(rejects([&]{(void)reconstruct_rt1_flux_3d(f.mesh,t,f.source);}));
 auto r=reconstruct_rt1_flux_3d(f.mesh,f.trace,f.source);
 TOXAL_REQUIRE(rejects([&]{(void)evaluate_rt1_flux_3d(r.cells[0],{.4,.4,.4,0});}));
 TOXAL_REQUIRE(rejects([&]{(void)evaluate_rt1_divergence_3d(r.cells[0],{-.1,.3,.4,.4});}));
}
TOXAL_TEST(rt1_flux_zero_and_mean_compatible_nonconstant_source){
 auto m=make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;auto fs=enumerate_rt1_flux_faces_3d(m);
 std::vector<std::array<double,3>> t(fs.size());std::vector<std::array<double,4>> s(m.elements.size(),{1.,-1.,2.,-2.});
 auto r=reconstruct_rt1_flux_3d(m,t,s);TOXAL_REQUIRE(r.audit_pass);
 for(const auto&c:r.cells){for(unsigned j=0;j<4;++j){std::array<double,4>b{};b[j]=1.;TOXAL_REQUIRE_NEAR(evaluate_rt1_divergence_3d(c,b),s[0][j],1e-12);}auto q=evaluate_rt1_flux_3d(c,{.25,.25,.25,.25});TOXAL_REQUIRE(std::isfinite(q.x));}
}
