#include "toxal/physics/semiconductor_terminal_response_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::physics {
namespace {
constexpr long double q=1.602176634e-19L,kb=1.380649e-23L,eps0=8.8541878128e-12L;
double checked(long double x){
    const double y=static_cast<double>(x);
    if(!std::isfinite(y))throw std::overflow_error("Non-finite semiconductor terminal response.");
    return y;
}
} // namespace
SemiconductorTerminalResponse1DResult solve_semiconductor_terminal_response_1d(
    const SemiconductorPoisson1DProblem& p,const SemiconductorPoisson1DOptions& options){
    if(!p.left_potential_V||!p.right_potential_V)
        throw std::invalid_argument("Terminal response requires two explicit electrostatic Dirichlet potentials.");
    SemiconductorTerminalResponse1DResult r;
    r.equilibrium=solve_semiconductor_poisson_1d(p,options);
    if(!r.equilibrium.converged)
        throw std::runtime_error("Terminal response requires a converged equilibrium.");

    const auto n=r.equilibrium.potential_V.size(),m=n-2;
    const long double vt=kb*p.temperature_K/q,eps=eps0*p.relative_permittivity,ni=p.intrinsic_density_per_m3;
    const double dx=p.length_m/static_cast<double>(n-1);
    const long double ld=std::sqrt(eps*vt/(2.L*q*ni));
    const double gamma=checked((ld/dx)*(ld/dx));
    if(!(gamma>0))throw std::overflow_error("Invalid semiconductor terminal Jacobian scale.");
    std::vector<long double> ch(n),a(m),w(m),c(m);
    std::vector<std::array<long double,2>> tangent(n);
    for(std::size_t i=0;i<n;++i){
        ch[i]=std::cosh(static_cast<long double>(r.equilibrium.potential_V[i])/vt);
        if(!std::isfinite(ch[i])||!(ch[i]>0))throw std::overflow_error("Invalid semiconductor tangent coefficient.");
    }
    tangent.front()={1.L,0.L};tangent.back()={0.L,1.L};
    // Row equilibrate and factor once for two independent right hand sides.
    // Long-double intermediates limit cancellation in very fine-mesh charge
    // derivatives proportional to (1-t_1) and (1-t_{N-2}).
    for(std::size_t j=0;j<m;++j){
        const long double scale=std::max(static_cast<long double>(gamma),ch[j+1]);
        a[j]=gamma/scale;w[j]=ch[j+1]/scale;
        const long double pivot=2*a[j]+w[j]+(j?a[j]*c[j-1]:0.L);
        if(!std::isfinite(pivot)||!(pivot>0))
            throw std::runtime_error("Semiconductor terminal tridiagonal factorization failed.");
        c[j]=j+1<m?-a[j]/pivot:0.L;
        for(std::size_t k=0;k<2;++k){
            const long double rhs=(j==0&&k==0?a[j]:0.L)+(j+1==m&&k==1?a[j]:0.L);
            tangent[j+1][k]=(rhs+(j?a[j]*tangent[j][k]:0.L))/pivot;
        }
    }
    for(std::size_t j=m-1;j>0;--j)
        for(std::size_t k=0;k<2;++k)tangent[j][k]-=c[j-1]*tangent[j+1][k];

    r.potential_sensitivity.resize(n);r.charge_density_sensitivity_F_m3.resize(n);
    std::array<long double,2> integrated_derivative{};
    long double integrated_charge=0;
    for(std::size_t i=0;i<n;++i){
        const long double measure=(i==0||i+1==n)?.5L*dx:dx;
        integrated_charge+=measure*r.equilibrium.charge_C_per_m3[i];
        for(std::size_t k=0;k<2;++k){
            const long double t=tangent[i][k];
            if(!std::isfinite(t)||t < -1e-12L||t>1.L+1e-12L)
                throw std::runtime_error("Semiconductor tangent violates the discrete maximum principle.");
            r.potential_sensitivity[i][k]=checked(t);
            const long double rho_derivative=-2.L*q*ni/vt*ch[i]*t;
            r.charge_density_sensitivity_F_m3[i][k]=checked(rho_derivative);
            integrated_derivative[k]+=measure*r.charge_density_sensitivity_F_m3[i][k];
        }
    }
    for(std::size_t j=0;j<m;++j)for(std::size_t k=0;k<2;++k){
        const auto i=j+1;
        const long double t=r.potential_sensitivity[i][k];
        const long double residual=a[j]*((t-r.potential_sensitivity[i-1][k])+
                                       (t-r.potential_sensitivity[i+1][k]))+w[j]*t;
        r.normalized_tangent_residual[k]=std::max(r.normalized_tangent_residual[k],checked(std::abs(residual)));
    }
    for(double norm:r.normalized_tangent_residual)
        if(norm>2e-12)throw std::runtime_error("Semiconductor terminal tangent residual exceeds reliability threshold.");

    const long double edge_left=eps*r.equilibrium.face_electric_field_V_per_m.front();
    const long double edge_right=-eps*r.equilibrium.face_electric_field_V_per_m.back();
    r.edge_terminal_charge_C_m2={checked(edge_left),checked(edge_right)};
    r.terminal_charge_C_m2={
        checked(edge_left-.5L*dx*r.equilibrium.charge_C_per_m3.front()),
        checked(edge_right-.5L*dx*r.equilibrium.charge_C_per_m3.back())
    };
    r.charge_balance_defect_C_m2=checked(
        static_cast<long double>(r.terminal_charge_C_m2[0])+r.terminal_charge_C_m2[1]+integrated_charge);
    for(std::size_t k=0;k<2;++k){
        const long double edge_c_left=eps/dx*(tangent.front()[k]-tangent[1][k]);
        const long double edge_c_right=eps/dx*(tangent.back()[k]-tangent[n-2][k]);
        r.edge_capacitance_F_m2[0][k]=checked(edge_c_left);
        r.edge_capacitance_F_m2[1][k]=checked(edge_c_right);
        r.capacitance_F_m2[0][k]=checked(edge_c_left-.5L*dx*r.charge_density_sensitivity_F_m3.front()[k]);
        r.capacitance_F_m2[1][k]=checked(edge_c_right-.5L*dx*r.charge_density_sensitivity_F_m3.back()[k]);
        r.derivative_balance_defect_F_m2[k]=checked(
            static_cast<long double>(r.capacitance_F_m2[0][k])+r.capacitance_F_m2[1][k]+integrated_derivative[k]);
    }
    if(!(r.capacitance_F_m2[0][0]>0)||!(r.capacitance_F_m2[1][1]>0))
        throw std::runtime_error("Semiconductor terminal capacitance diagonal is not positive.");
    return r;
}
} // namespace toxal::physics
