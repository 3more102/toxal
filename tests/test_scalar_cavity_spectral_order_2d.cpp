#include "test_framework.hpp"
#include "toxal/physics/scalar_cavity_spectral_order_2d.hpp"
#include "toxal/linalg/symmetric_eigen.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
using namespace toxal::optics;
namespace {
ScalarCavityProblem2D square(unsigned n=3){
    ScalarCavityProblem2D p;
    for(unsigned j=0;j<=n;++j)for(unsigned i=0;i<=n;++i)p.mesh.nodes.push_back({double(i)/n,double(j)/n});
    for(unsigned j=0;j<n;++j)for(unsigned i=0;i<n;++i){
        std::size_t a=j*(n+1)+i,b=a+1,c=b+n+1,d=c-1,v=p.mesh.nodes.size();
        p.mesh.nodes.push_back({(i+.5)/n,(j+.5)/n});
        for(auto e:{toxal::fem::Triangle2D{a,b,v},toxal::fem::Triangle2D{b,c,v},toxal::fem::Triangle2D{c,d,v},toxal::fem::Triangle2D{d,a,v}}){
            p.mesh.elements.push_back(e);p.cell_relative_permittivity.push_back(2);
        }
    }
    return p;
}
ScalarCavityResult2D modes(const ScalarCavityProblem2D&p,std::size_t n){
    toxal::linalg::SparseSymmetricEigenOptions o;o.max_modes=n;o.max_subspace=64;o.relative_tolerance=1e-9;
    auto r=solve_scalar_optical_cavity_2d(p,o);TOXAL_REQUIRE(r.converged);return r;
}
}
TOXAL_TEST(cavity_inertia_counts_and_near_eigenvalue_abstains){
    auto p=square();auto a=assemble_scalar_optical_cavity_2d(p);
    auto e=toxal::linalg::solve_symmetric_generalized_eigen(a.stiffness,a.mass);TOXAL_REQUIRE(e.converged);
    std::array<double,5> shifts{0,e.eigenpairs[0].eigenvalue*.999,e.eigenpairs[0].eigenvalue,e.eigenpairs[0].eigenvalue*1.001,e.eigenpairs.back().eigenvalue*2};
    auto r=count_scalar_cavity_modes_below_2d(p,shifts);
    TOXAL_REQUIRE(r[0].resolved&&r[0].negative==0);
    TOXAL_REQUIRE(r[1].resolved&&r[1].negative==0);
    TOXAL_REQUIRE(!r[2].resolved&&r[2].unresolved>0);
    TOXAL_REQUIRE(r[3].resolved&&r[3].negative==1);
    TOXAL_REQUIRE(r[4].resolved&&r[4].negative==a.free_nodes.size());
}
TOXAL_TEST(cavity_order_prefix_and_missing_low_mode){
    auto p=square();auto r=modes(p,3);
    auto ok=audit_scalar_cavity_spectral_order_2d(p,r);TOXAL_REQUIRE(ok.ordered_prefix);
    r.modes.erase(r.modes.begin());
    auto bad=audit_scalar_cavity_spectral_order_2d(p,r);
    TOXAL_REQUIRE(bad.residuals_pass&&bad.orthogonality_pass&&!bad.ordered_prefix);
    TOXAL_REQUIRE(bad.groups[0].lower_count.negative==1);
}
TOXAL_TEST(cavity_order_duplicate_and_truncated_cluster_rejected){
    auto p=square();auto r=modes(p,3);
    r.modes[2]=r.modes[1];
    auto duplicate=audit_scalar_cavity_spectral_order_2d(p,r);
    TOXAL_REQUIRE(!duplicate.orthogonality_pass&&!duplicate.ordered_prefix);
    r=modes(p,3);r.modes.pop_back();
    auto truncated=audit_scalar_cavity_spectral_order_2d(p,r);
    TOXAL_REQUIRE(truncated.residuals_pass&&!truncated.ordered_prefix);
}
TOXAL_TEST(cavity_order_mutation_and_dimension_gate){
    auto p=square();auto r=modes(p,3);r.modes[0].scaled_eigenvalue*=1.01;
    auto bad=audit_scalar_cavity_spectral_order_2d(p,r);TOXAL_REQUIRE(!bad.residuals_pass&&!bad.ordered_prefix);
    ScalarCavityOrderOptions2D o;o.inertia.maximum_dimension=2;bool threw=false;
    try{(void)audit_scalar_cavity_spectral_order_2d(p,r,o);}catch(const std::length_error&){threw=true;}
    TOXAL_REQUIRE(threw);
}
TOXAL_TEST(cavity_inertia_single_dof_exact_cancellation_abstains){
    auto p=square(1);auto a=assemble_scalar_optical_cavity_2d(p);
    const double lambda=a.stiffness.at(0,0)/a.mass.at(0,0);
    std::array<double,1> shifts{lambda};
    auto r=count_scalar_cavity_modes_below_2d(p,shifts);
    TOXAL_REQUIRE(!r[0].resolved&&r[0].unresolved==1);
}
