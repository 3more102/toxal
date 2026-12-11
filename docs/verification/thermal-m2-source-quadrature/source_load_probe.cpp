#include "toxal/fem/transient_heat_3d.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace toxal::fem;
int main() {
    TransientHeat3DProblem p;
    p.diffusion.mesh = {{{0,0,0},{1,0,0},{0,1,0},{0,0,1}},{{0,1,2,3}}};
    p.diffusion.dirichlet_constraints={{0,0},{2,0},{3,0}};
    p.cell_volumetric_capacity={1.};
    p.initial_temperature={0.,0.,0.,0.};
    p.diffusion.cell_source={2.};
    p.diffusion.source=[](double x,double,double) {return x*x;};
    p.time_dependent_source=[](double x,double y,double,double t){return t*x*y;};
    TransientHeat3DOptions opts;
    opts.start_time=1.; opts.time_step=.25;
    opts.solver_options.relative_tolerance=1e-14;
    std::cout<<std::scientific<<std::setprecision(16)
             <<"case,K,scheme,rule,T_K,T_error_K,source_J,source_error_J,balance_J\n";
    for (bool dyn:{false,true}) {
        p.diffusion.cell_diffusivity = dyn ? std::vector<double>{} : std::vector<double>{1.};
        p.time_dependent_diffusivity = dyn ?
            ScalarField3DTime{[](double,double,double,double t){return t;}} : ScalarField3DTime{};
        for(bool cn:{false,true}) {
            opts.scheme=cn?TransientHeat3DScheme::CrankNicolson:TransientHeat3DScheme::BackwardEuler;
            const double theta=cn?.5:1., t_bar=1.+theta*.25;
            const double expected=.25*(1./120.+t_bar/360.+2./24.)/
                                  (1./60.+theta*.25*(dyn?1.25:1.)/6.);
            const double energy=.25*(1./60.+t_bar/120.+2./6.);
            for (auto rule:{TransientHeatSourceQuadrature3D::DegreeTwo,
                            TransientHeatSourceQuadrature3D::DegreeThree}) {
                p.source_quadrature=rule;
                const auto r=solve_transient_heat_3d(p,opts);
                const auto& d=r.diagnostics.at(0);
                std::cout<<"quadratic,"<<(dyn?"dynamic":"static")<<','<<(cn?"CN":"BE")<<','
                         <<(rule==TransientHeatSourceQuadrature3D::DegreeTwo?2:3)<<','
                         <<r.temperature.at(1)<<','<<std::abs(r.temperature.at(1)-expected)<<','
                         <<d.source_energy<<','<<std::abs(d.source_energy-energy)<<','
                         <<d.balance_residual<<'\n';
            }
        }
    }
    opts.scheme=TransientHeat3DScheme::BackwardEuler;
    p.time_dependent_diffusivity={};p.diffusion.cell_diffusivity={1.};
    p.time_dependent_source={};p.diffusion.cell_source.clear();
    p.diffusion.source=[](double x,double,double){return std::max(x-.75,0.);};
    constexpr double exact_energy=1./24576.;
    for (auto rule:{TransientHeatSourceQuadrature3D::DegreeTwo,
                    TransientHeatSourceQuadrature3D::DegreeThree}) {
        p.source_quadrature=rule;
        const auto r=solve_transient_heat_3d(p,opts);
        const auto& d=r.diagnostics.at(0);
        // int(x*(x-3/4)_+)=3/4*h^4/24+h^5/60 for h=1/4.
        constexpr double expected=.25*(.75/6144.+1./61440.)/(1./60.+.25/6.);
        std::cout<<"unresolved_kink,static,BE,"
                 <<(rule==TransientHeatSourceQuadrature3D::DegreeTwo?2:3)<<','
                 <<r.temperature.at(1)<<','<<std::abs(r.temperature.at(1)-expected)<<','
                 <<d.source_energy<<','<<std::abs(d.source_energy-exact_energy)<<','
                 <<d.balance_residual<<'\n';
    }
}
