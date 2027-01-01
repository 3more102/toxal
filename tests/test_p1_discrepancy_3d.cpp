#include "test_framework.hpp"
#include "toxal/fem/p1_discrepancy_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace toxal::fem;
TetrahedralMesh3D tet() { return {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}}; }
void near_relative(double actual,double expected,double rel=2e-13) {
    TOXAL_REQUIRE(std::isfinite(actual));
    if (expected==0) TOXAL_REQUIRE(actual==0);
    else TOXAL_REQUIRE(std::abs(actual/expected-1.0)<=rel);
}
template<class Action> void rejects(Action action) {
    bool rejected=false;
    try { action(); } catch(const std::invalid_argument&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}
}

TOXAL_TEST(p1_discrepancy_exact_mass_gradient_and_spd_energy) {
    const std::array<double,4> u{1,2,-3,4}, z{};
    const std::array<double,1> rho{4};
    const std::array<SymmetricTensor3D,1> k{{{3,4,5,.5,-.25,1}}};
    const auto r=compute_p1_discrepancy_3d(tet(),u,z,rho,k);
    TOXAL_REQUIRE(r.elements.size()==1);
    near_relative(r.total.l2,std::sqrt(46./120));
    near_relative(r.total.weighted_l2,2*std::sqrt(46./120));
    near_relative(r.total.gradient_l2,std::sqrt(26./6));
    // g=(1,-4,3): 3+64+45-4-1.5-24=82.5.
    near_relative(r.total.conductivity_energy,std::sqrt(82.5/6));
    near_relative(r.elements[0].conductivity_energy,r.total.conductivity_energy);
}

TOXAL_TEST(p1_discrepancy_all_vertex_orders_and_field_swap) {
    auto mesh=tet();
    const std::array<double,4> u{17,-5,3,1}, v{2,1,-4,7};
    const std::array<SymmetricTensor3D,1> k{{{2,3,4,.25,-.5,.75}}};
    const auto reference=compute_p1_discrepancy_3d(mesh,u,v,{},k).total;
    do {
        for (int swap=0;swap<2;++swap) {
            const auto r=swap?compute_p1_discrepancy_3d(mesh,v,u,{},k).total:
                              compute_p1_discrepancy_3d(mesh,u,v,{},k).total;
            near_relative(r.l2,reference.l2);
            near_relative(r.gradient_l2,reference.gradient_l2);
            near_relative(r.conductivity_energy,reference.conductivity_energy);
        }
    } while(std::next_permutation(mesh.elements[0].begin(),mesh.elements[0].end()));
}

TOXAL_TEST(p1_discrepancy_large_offsets_preserve_small_gradient) {
    const std::array<double,4> huge{1e300,1e300,1e300,1e300}, v{0,1,-2,3};
    const auto r=compute_p1_discrepancy_3d(tet(),huge,v).total;
    near_relative(r.l2,1e300/std::sqrt(6.));
    near_relative(r.gradient_l2,std::sqrt(14./6));
    near_relative(r.conductivity_energy,r.gradient_l2);
    const auto equal=compute_p1_discrepancy_3d(tet(),huge,huge).total;
    TOXAL_REQUIRE(equal.l2==0 && equal.weighted_l2==0 &&
        equal.gradient_l2==0 && equal.conductivity_energy==0);
}

TOXAL_TEST(p1_discrepancy_opposite_extreme_constant_fields_and_tiny_norms) {
    const std::array<double,4> positive{1e308,1e308,1e308,1e308};
    const std::array<double,4> negative{-1e308,-1e308,-1e308,-1e308};
    if (std::numeric_limits<long double>::max_exponent>
        std::numeric_limits<double>::max_exponent) {
        const auto r=compute_p1_discrepancy_3d(tet(),positive,negative).total;
        near_relative(r.l2,(2/std::sqrt(6.))*1e308);
        TOXAL_REQUIRE(r.gradient_l2==0 && r.conductivity_energy==0);
    }
    const std::array<double,4> u{0,1e-300,0,0}, z{};
    const auto r=compute_p1_discrepancy_3d(tet(),u,z).total;
    near_relative(r.l2,1e-300/std::sqrt(60.));
    near_relative(r.gradient_l2,1e-300/std::sqrt(6.));
}

TOXAL_TEST(p1_discrepancy_extreme_tensor_diagonal_contrast) {
    const std::array<double,4> u{0,1e-150,1e150,1}, z{};
    const std::array<SymmetricTensor3D,1> k{{{1e300,1e-300,1,0,0,0}}};
    const auto r=compute_p1_discrepancy_3d(tet(),u,z,{},k).total;
    near_relative(r.conductivity_energy,std::sqrt(.5));
    near_relative(r.gradient_l2,1e150/std::sqrt(6.));
}

TOXAL_TEST(p1_discrepancy_global_affine_box_and_cell_weighting) {
    for(std::size_t n:{1,2,4}) {
        const auto mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        std::vector<double> u,z(mesh.nodes.size(),0.);
        for(const auto& p:mesh.nodes) u.push_back(2+p.x-2*p.y+p.z);
        const std::vector<double> rho(mesh.elements.size(),3);
        const std::vector<SymmetricTensor3D> k(mesh.elements.size(),{2,3,4,.25,0,.5});
        const auto r=compute_p1_discrepancy_3d(mesh,u,z,rho,k);
        // Integral mean^2 + variance = 4 + (1+4+1)/12.
        near_relative(r.total.l2,std::sqrt(4.5));
        near_relative(r.total.weighted_l2,std::sqrt(13.5));
        near_relative(r.total.gradient_l2,std::sqrt(6.));
        // g=(1,-2,1): 2+12+4-1-2=15.
        near_relative(r.total.conductivity_energy,std::sqrt(15.));
        double local=0;
        for(const auto& e:r.elements) local=std::hypot(local,e.conductivity_energy);
        near_relative(local,r.total.conductivity_energy);
    }
}

TOXAL_TEST(p1_discrepancy_geometric_scaling_l2_and_gradient) {
    const std::array<double,4> u{1,-2,3,-4}, z{};
    const auto base=compute_p1_discrepancy_3d(tet(),u,z).total;
    for(double scale:{.125,8.,1024.}) {
        auto mesh=tet();
        for(auto& p:mesh.nodes) {p.x*=scale;p.y*=scale;p.z*=scale;}
        const auto r=compute_p1_discrepancy_3d(mesh,u,z).total;
        near_relative(r.l2,base.l2*std::pow(scale,1.5));
        near_relative(r.gradient_l2,base.gradient_l2*std::sqrt(scale));
    }
}

TOXAL_TEST(p1_discrepancy_rejects_wrong_shapes_nonfinite_and_nonspd) {
    auto mesh=tet(); const std::array<double,4> z{};
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,std::span(z).first(3),z); });
    const std::array<double,2> wrong{1,2};
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,z,wrong); });
    const std::array<SymmetricTensor3D,2> wrongk{{{1,1,1,0,0,0},{1,1,1,0,0,0}}};
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,z,{},wrongk); });
    for(double bad:{0.,-1.,std::numeric_limits<double>::infinity(),
        std::numeric_limits<double>::quiet_NaN()}) {
        const std::array<double,1> rho{bad};
        rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,z,rho); });
    }
    auto bad=z;bad[2]=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,bad); });
    const std::array<SymmetricTensor3D,1> k{{{1,1,1,1.1,0,0}}};
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,z,{},k); });
    mesh.elements[0][3]=0;
    rejects([&]{ (void)compute_p1_discrepancy_3d(mesh,z,z); });
}

TOXAL_TEST(p1_discrepancy_rejects_unrepresentable_output) {
    const std::array<double,4> u{1e308,1e308,1e308,1e308}, z{};
    const std::array<double,1> rho{1e308};
    bool rejected=false;
    try { (void)compute_p1_discrepancy_3d(tet(),u,z,rho); }
    catch(const std::overflow_error&) { rejected=true; }
    TOXAL_REQUIRE(rejected);
}
