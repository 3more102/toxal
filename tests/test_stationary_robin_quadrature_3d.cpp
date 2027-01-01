#include "test_framework.hpp"
#include "toxal/fem/affine_robin_operator_3d.hpp"
#include "toxal/fem/conservative_face_heat_3d.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace toxal::fem;
using toxal::linalg::SolverOptions;
using toxal::linalg::PreconditionerType;
const SolverOptions options{4000,1e-13,1e-15,PreconditionerType::Jacobi};

void near(double a,double b,double tol=1e-12){TOXAL_REQUIRE(std::isfinite(a));TOXAL_REQUIRE_NEAR(a,b,tol*std::max(1.,std::abs(b)));}
double max_error(std::span<const double> a,std::span<const double> b){
    TOXAL_REQUIRE(a.size()==b.size());double r=0;for(std::size_t i=0;i<a.size();++i)r=std::max(r,std::abs(a[i]-b[i]));return r;
}
ScalarDiffusion3DProblem unit_problem(){
    ScalarDiffusion3DProblem p;
    p.mesh={{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    p.cell_diffusivity={1.};
    p.robin_faces.push_back({{0,1,2},[](double x,double y,double){return 1+x+3*y;},
        [](double x,double y,double){return 2-3*x+y;}});
    return p;
}
std::vector<double> unit_load(){
    const std::array<Point3D,3> f{{{0,0,0},{1,0,0},{0,1,0}}};
    const auto r=integrate_affine_robin_face_3d(f,{1,2,4},{2,-1,3},{1,2,3});
    // Exact conductivity volume action for nodal affine field (1,2,3,4).
    const std::array<double,4> ku{-1,1./6,1./3,.5};
    std::vector<double> load(ku.begin(),ku.end());
    for(unsigned i=0;i<3;++i)load[i]+=r.outward_nodal_heat[i];
    return load;
}
template<class F>void rejects(F f){bool yes=false;try{f();}catch(const std::invalid_argument&){yes=true;}TOXAL_REQUIRE(yes);}
unsigned factorial(unsigned n){unsigned r=1;for(unsigned i=2;i<=n;++i)r*=i;return r;}
}
TOXAL_TEST(stationary_robin_degree_four_positive_moments){
    for(auto q:triangle_face_degree_four_quadrature){TOXAL_REQUIRE(q.weight>0);near(q.shape[0]+q.shape[1]+q.shape[2],1);for(auto x:q.shape)TOXAL_REQUIRE(x>0);}
    for(unsigned i=0;i<=4;++i)for(unsigned j=0;j+i<=4;++j)for(unsigned k=0;k+i+j<=4;++k){
        double value=0;
        for(auto q:triangle_face_degree_four_quadrature)value+=q.weight*std::pow(q.shape[0],i)*std::pow(q.shape[1],j)*std::pow(q.shape[2],k);
        const double exact=static_cast<double>(factorial(i)*factorial(j)*factorial(k))/factorial(i+j+k+2);
        TOXAL_REQUIRE_NEAR(value,exact,4e-15);
    }
}
TOXAL_TEST(stationary_robin_actual_assembled_solver_opt_in_recovers_affine_field){
    auto p=unit_problem();const auto load=unit_load();const std::array<double,4> exact{1,2,3,4};
    auto low=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(low.linear_solver.converged);
    TOXAL_REQUIRE(max_error(low.values,exact)>1e-4);
    p.robin_quadrature=RobinFaceQuadrature3D::DegreeFourPositive;
    auto high=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(high.linear_solver.converged);
    TOXAL_REQUIRE(max_error(high.values,exact)<1e-12);
    const auto audit=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,exact,load);
    TOXAL_REQUIRE(audit.max_free_equation_residual<1e-13);
    p.robin_quadrature=RobinFaceQuadrature3D::DegreeTwo;
    const auto wrong=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,exact,load);
    TOXAL_REQUIRE(wrong.max_free_equation_residual>1e-4);
    const auto explicit_low=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(explicit_low.values==low.values);
}
TOXAL_TEST(stationary_robin_matrix_free_high_rule_matches_assembled_and_factor_count){
    auto p=unit_problem();const auto load=unit_load();const std::array<double,4> exact{1,2,3,4};
    auto low=solve_scalar_diffusion_matrix_free_3d(p,options,load);
    TOXAL_REQUIRE(low.forward.linear_solver.converged);TOXAL_REQUIRE(low.stored_robin_factors==3);
    p.robin_quadrature=RobinFaceQuadrature3D::DegreeFourPositive;
    auto high=solve_scalar_diffusion_matrix_free_3d(p,options,load);
    auto csr=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(high.forward.linear_solver.converged&&csr.linear_solver.converged);
    TOXAL_REQUIRE(high.stored_robin_factors==6);
    TOXAL_REQUIRE(max_error(high.forward.values,exact)<1e-12);
    TOXAL_REQUIRE(max_error(high.forward.values,csr.values)<1e-12);
}
TOXAL_TEST(stationary_robin_default_callback_sampling_and_invalid_rule){
    auto p=unit_problem();const auto load=unit_load();unsigned h=0,a=0,neumann=0;
    p.neumann_faces.push_back({{0,1,3},[&](double,double,double){++neumann;return 0.;}});
    p.robin_faces[0].transfer_coefficient=[&](double x,double y,double){++h;return 1+x+3*y;};
    p.robin_faces[0].ambient_value=[&](double x,double y,double){++a;return 2-3*x+y;};
    auto lo=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(lo.linear_solver.converged&&h==3&&a==3&&neumann==3);
    p.robin_quadrature=RobinFaceQuadrature3D::DegreeFourPositive;h=a=neumann=0;
    auto hi=solve_scalar_diffusion_3d_with_assembled_load(p,load,options);
    TOXAL_REQUIRE(hi.linear_solver.converged&&h==6&&a==6&&neumann==3);
    h=a=neumann=0;(void)evaluate_diffusion_energy_balance_3d_with_assembled_load(p,hi.values,load);
    TOXAL_REQUIRE(h==6&&a==6&&neumann==3);
    p.robin_quadrature=static_cast<RobinFaceQuadrature3D>(99);
    rejects([&]{(void)solve_scalar_diffusion_3d_with_assembled_load(p,load,options);});
    rejects([&]{(void)evaluate_diffusion_energy_balance_3d_with_assembled_load(p,hi.values,load);});
}
TOXAL_TEST(stationary_robin_conservative_face_rate_uses_same_selected_rule){
    auto p=unit_problem();p.robin_faces.clear();
    p.robin_faces.push_back({{0,1,2},[](double x,double,double){return 1+x;},
        [](double x,double,double){return -x*x;}});
    p.dirichlet_faces.push_back({{0,1,3},[](double,double,double){return 0.;}});
    const std::array<double,4> u{};
    for(auto rule:{RobinFaceQuadrature3D::DegreeTwo,RobinFaceQuadrature3D::DegreeFourPositive}){
        p.robin_quadrature=rule;
        const auto audit=evaluate_diffusion_energy_balance_3d(p,u);
        const auto reconciled=reconcile_p1_face_heat_rates_3d(p,u,options);
        double face_rate=0;unsigned count=0;
        for(const auto& f:reconciled.faces)if(f.condition==FaceHeatCondition3D::Robin){face_rate=f.outward_heat;++count;}
        TOXAL_REQUIRE(count==1);near(face_rate,audit.robin_outward_heat);
        if(rule==RobinFaceQuadrature3D::DegreeFourPositive)near(face_rate,2./15);
        else TOXAL_REQUIRE(std::abs(face_rate-2./15)>9e-4);
    }
}
