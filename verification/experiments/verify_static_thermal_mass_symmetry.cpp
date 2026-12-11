#include "toxal/fem/adaptive_heat_3d.hpp"
#include "../../src/fem/transient_heat_3d_internal.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace toxal::fem;
constexpr double t0 = 0.25;
void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

TransientHeat3DProblem scene() {
    constexpr unsigned n = 32;
    auto box=make_box_mesh_3d(0,1,0,.5,0,.25,n,n/2,n/4);
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(box.mesh);
    p.diffusion.diffusivity=[](double x,double,double) { return 1+x; };
    p.volumetric_capacity=[](double x,double,double) { return 4+x; };
    p.diffusion.source=[](double x,double y,double) { return 7+2*x+y; };
    p.time_dependent_source=[](double x,double,double,double t) { return 3*t*t+std::sin(x+t); };
    for (const auto& v:p.diffusion.mesh.nodes) p.initial_temperature.push_back(310+2*v.x-v.x*v.y);
    for (const auto& face:box.boundary_faces) {
        const auto on=[&](auto pred) {
            return std::ranges::all_of(face,[&](std::size_t id) { return pred(p.diffusion.mesh.nodes[id]); });
        };
        double y=0;
        for (auto node:face) y+=p.diffusion.mesh.nodes[node].y/3;
        if (on([](const auto& v) { return v.x==0; })) {
            if (y<.25)
                p.diffusion.dirichlet_faces.push_back({face,[](double,double,double){return 310.;}});
            else
                p.time_dependent_dirichlet_faces.push_back({face,[](double,double,double,double){return 310.;}});
        } else if (on([](const auto& v) { return v.x==1; })) {
            if (y<.25)
                p.diffusion.robin_faces.push_back({face,[](double,double,double){return 2.;},
                    [](double,double,double){return 301.;}});
            else
                p.time_dependent_robin_faces.push_back({face,[](double,double,double,double t){return 2+t;},
                    [](double,double,double,double t){return 301+.2*t*t;}});
        } else if (on([](const auto& v) { return v.z==.25; })) {
            p.time_dependent_neumann_faces.push_back({face,[](double,double,double,double t){return 2-t;}});
        }
    }
    require(!p.diffusion.dirichlet_faces.empty() && !p.diffusion.robin_faces.empty() &&
            !p.time_dependent_dirichlet_faces.empty() && !p.time_dependent_robin_faces.empty(),
            "Mixed physical boundary fixture missing a boundary");
    return p;
}

void verify_cancellation_step(const TransientHeat3DProblem& problem,
                              const toxal::fem::detail::PreparedTransientHeat3D& prepared) {
    constexpr std::size_t i=21,j=22;
    TransientHeat3DOptions opt;
    opt.start_time=t0;
    opt.time_step=0.00027163046648683183;
    opt.steps=1;
    opt.scheme=TransientHeat3DScheme::CrankNicolson;
    opt.solver_options={4000,1e-12,1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto& mass=prepared.mass;
    const auto& stiffness=prepared.stiffness;
    const double lhs_i=mass.at(i,j)+0.5*opt.time_step*stiffness.at(i,j);
    const double lhs_j=mass.at(j,i)+0.5*opt.time_step*stiffness.at(j,i);
    std::cout<<std::setprecision(17)
             <<"first,second,Mij,Mji,Kij,Kji,near_cancelled_Aij,near_cancelled_Aji\n"
             <<i<<','<<j<<','<<mass.at(i,j)<<','<<mass.at(j,i)<<','
             <<stiffness.at(i,j)<<','<<stiffness.at(j,i)<<','<<lhs_i<<','<<lhs_j<<std::endl;
    require(!prepared.constrained[i] && !prepared.constrained[j] &&
            prepared.robin.at(i,j)==0 && prepared.robin.at(j,i)==0,
            "Target pair has constrained nodes or a nonzero static Robin term.");
    toxal::fem::detail::TransientHeat3DStepCache cache;
    const auto r=toxal::fem::detail::solve_prepared_transient_heat_3d(
        prepared,opt,prepared.initial_state,cache);
    const auto* robin=cache.time_dependent_robin.next_matrix();
    require(cache.operators && robin,"Missing checked operators.");
    const auto& A=cache.operators->system;
    require(robin->at(i,j)==0 && robin->at(j,i)==0 &&
            A.at(i,j)==A.at(j,i) && A.at(i,j)==lhs_i,
            "The repaired pair did not match its uncontaminated scalar reconstruction.");
    auto jacobi=opt;
    jacobi.solver_options.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
    const auto jref=solve_transient_heat_3d(problem,jacobi);
    double delta=0;
    for (std::size_t k=0;k<r.temperature.size();++k)
        delta=std::max(delta,std::abs(r.temperature[k]-jref.temperature[k]));
    const double balance=std::abs(r.diagnostics.back().balance_residual);
    require(delta<1e-7 && balance<1e-8,"Fixed-step thermal gates exceeded.");
    std::cout<<"fixed_step_pass,"<<delta<<','<<balance<<'\n';
}

} // namespace

int main(int argc, char** argv) {
    try {
        const bool report_only = argc == 2 && std::string_view(argv[1]) == "--matrix";
        const auto p = scene();
        const auto prepared = toxal::fem::detail::prepare_transient_heat_3d(p, t0);
        if (argc==2 && std::string_view(argv[1])=="--cancellation-step") {
            verify_cancellation_step(p,prepared);
            return 0;
        }
        std::size_t unequal = 0;
        double defect = 0;
        prepared.mass.for_each_nonzero([&](std::size_t i, std::size_t j, double value) {
            const double transpose = prepared.mass.at(j, i);
            if (value != transpose) {
                ++unequal;
                defect = std::max(defect, std::abs(value - transpose));
            }
        });
        std::cout << std::setprecision(17)
                  << "cells,mass_nnz,unequal_transposes,max_defect\n"
                  << p.diffusion.mesh.elements.size() << ',' << prepared.mass.non_zeros()
                  << ',' << unequal << ',' << defect << std::endl;
        if (report_only) return 0;
        AdaptiveHeat3DOptions opt;
        opt.start_time = t0;
        opt.end_time = 1.125;
        opt.initial_step = opt.max_step = .625;
        opt.min_step = 1e-5;
        opt.scheme = TransientHeat3DScheme::CrankNicolson;
        opt.absolute_tolerance = 1e-6;
        opt.relative_tolerance = 1e-7;
        opt.solver_options = {4000, 1e-12, 1e-13,
            toxal::linalg::PreconditionerType::IncompleteCholesky0};
        const auto ic0 = solve_adaptive_heat_3d(p, opt);
        require(unequal == 0, "Static capacity matrix is not exactly symmetric.");
        opt.solver_options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
        const auto jacobi = solve_adaptive_heat_3d(p, opt);
        require(ic0.final_time == opt.end_time && jacobi.final_time == opt.end_time &&
                ic0.rejected_steps > 0 && ic0.accepted_steps == jacobi.accepted_steps &&
                ic0.rejected_steps == jacobi.rejected_steps,
                "Adaptive timelines diverged or never exercised rejections.");
        require(ic0.temperature.size() == jacobi.temperature.size(), "Field size mismatch.");
        double maximum_field_delta = 0;
        for (std::size_t i = 0; i < ic0.temperature.size(); ++i) {
            const double delta = std::abs(ic0.temperature[i] - jacobi.temperature[i]);
            require(std::isfinite(delta), "Non-finite field delta.");
            maximum_field_delta = std::max(maximum_field_delta, delta);
        }
        double maximum_balance = 0;
        for (const auto& d : ic0.diagnostics) {
            require(std::isfinite(d.balance_residual), "Non-finite heat balance.");
            maximum_balance = std::max(maximum_balance, std::abs(d.balance_residual));
        }
        require(maximum_field_delta < 1e-7 && maximum_balance < 1e-8,
                "Final temperature or heat balance exceeded its regression tolerance.");
        std::cout << "accepted,rejected,max_final_delta_K,max_ic0_heat_balance_J\n"
                  << ic0.accepted_steps << ',' << ic0.rejected_steps << ','
                  << maximum_field_delta << ',' << maximum_balance << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
