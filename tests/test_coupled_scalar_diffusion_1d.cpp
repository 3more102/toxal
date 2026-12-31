#include "test_framework.hpp"
#include "toxal/fem/coupled_scalar_diffusion_1d.hpp"
#include <cmath>
#include <stdexcept>
#include <limits>
using namespace toxal::fem;
namespace {
CoupledScalarDiffusion1D problem(std::size_t n,double g){
    return {std::vector<double>(n+1,2),std::vector<double>(n+1,2),std::vector<double>(n,g)};
}
}
TOXAL_TEST(coupled_scalar_diffusion_rotated_exact_equal_fields){
    auto p=problem(32,1000);auto a=assemble_coupled_scalar_diffusion_1d(p);
    std::vector<double>x(64);for(std::size_t i=0;i<x.size();++i)x[i]=1+std::sin(double(i));
    auto b=a.multiply(x);auto r=solve_coupled_scalar_block_cg_1d(p,b,CoupledScalarBlockBasis::SumDifference);
    TOXAL_REQUIRE(r.solver.converged&&r.solver.iterations==1);
    TOXAL_REQUIRE(r.original_residual_norm<1e-8);
    for(std::size_t i=0;i<x.size();++i)TOXAL_REQUIRE_NEAR(r.solver.solution[i],x[i],1e-9);
    TOXAL_REQUIRE(r.factor_coefficients==4*32-2);
}
TOXAL_TEST(coupled_scalar_diffusion_fields_exact_no_exchange){
    auto p=problem(16,0);for(std::size_t i=0;i<p.v_edge.size();++i)p.v_edge[i]=1+i;
    std::vector<double>x(32,2);auto a=assemble_coupled_scalar_diffusion_1d(p);auto b=a.multiply(x);
    auto r=solve_coupled_scalar_block_cg_1d(p,b,CoupledScalarBlockBasis::Fields);
    TOXAL_REQUIRE(r.solver.converged&&r.solver.iterations==1);
}
TOXAL_TEST(coupled_scalar_diffusion_inverse_symmetric_positive_and_nonconvergence){
    auto p=problem(8,2);for(auto& e:p.v_edge)e=50;
    std::vector<double>b(16),c(16);
    for(std::size_t i=0;i<b.size();++i){b[i]=std::sin(double(i));c[i]=std::cos(double(i));}
    for(auto basis:{CoupledScalarBlockBasis::Fields,CoupledScalarBlockBasis::SumDifference}){
        auto x=apply_coupled_scalar_block_inverse_1d(p,b,basis);
        auto y=apply_coupled_scalar_block_inverse_1d(p,c,basis);
        double bty=0,ctx=0,btx=0;for(std::size_t i=0;i<b.size();++i){bty+=b[i]*y[i];ctx+=c[i]*x[i];btx+=b[i]*x[i];}
        TOXAL_REQUIRE_NEAR(bty,ctx,1e-12);TOXAL_REQUIRE(btx>0);
        toxal::linalg::SolverOptions o;o.max_iterations=1;
        auto r=solve_coupled_scalar_block_cg_1d(p,b,basis,o);
        TOXAL_REQUIRE(!r.solver.converged);
    }
}
TOXAL_TEST(coupled_scalar_diffusion_validation_and_large_ratio){
    auto p=problem(2,0);p.u_edge={1e-20,1e20,1e-20};p.v_edge=p.u_edge;
    std::vector<double>b{1,1,1,1};
    auto r=apply_coupled_scalar_block_inverse_1d(p,b,CoupledScalarBlockBasis::SumDifference);
    for(double x:r)TOXAL_REQUIRE(std::isfinite(x)&&x>0);
    bool threw=false;p.exchange[0]=-1;
    try{(void)assemble_coupled_scalar_diffusion_1d(p);}catch(const std::invalid_argument&){threw=true;}
    TOXAL_REQUIRE(threw);
    threw=false;p=problem(2,std::numeric_limits<double>::max());
    try{(void)assemble_coupled_scalar_diffusion_1d(p);}catch(const std::overflow_error&){threw=true;}
    TOXAL_REQUIRE(threw);
}
