#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    try {
        if (argc != 2) throw std::invalid_argument("Usage: adaptive TRACE");
        std::ofstream out(argv[1]);
        if (!out) throw std::runtime_error("Cannot open adaptive trace");
        out << std::setprecision(17);
        const auto exact=[](double t) {return 5+t*t*t;};
        auto box=make_box_mesh_3d(0,1,0,1,0,1,16,16,16);
        TransientHeat3DProblem p;
        p.diffusion.mesh=std::move(box.mesh);
        p.initial_temperature.assign(p.diffusion.mesh.nodes.size(),exact(.25));
        p.time_dependent_volumetric_capacity=[](double,double y,double,double t) {
            return (2+y)*(1+.25*t);
        };
        p.time_dependent_diffusivity=[](double x,double,double,double t) {
            return (1+x)*(1+.25*t);
        };
        p.time_dependent_source=[&](double,double y,double,double t) {
            return (2+y)*(.25*exact(t)+(1+.25*t)*3*t*t);
        };
        for (const auto& face : box.boundary_faces) {
            if (std::ranges::all_of(face,[&](auto i){return p.diffusion.mesh.nodes[i].x==1;})) {
                p.time_dependent_robin_faces.push_back({face,
                    [](double,double,double,double t) {return 2+t;},
                    [&](double,double,double,double t) {return exact(t);}});
            }
        }
        AdaptiveHeat3DOptions opts;
        opts.start_time=.25; opts.end_time=.75;
        opts.initial_step=.5; opts.max_step=.5; opts.min_step=.0001;
        opts.absolute_tolerance=2e-6; opts.relative_tolerance=0;
        opts.max_attempts=128;
        opts.solver_options={4000,1e-12,1e-13,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        double field_error=0, energy_error=0;
        std::size_t frames=0;
        opts.on_step=[&](std::size_t index,double time,const auto& state) {
            if (index!=frames++) throw std::runtime_error("Invalid accepted frame numbering");
            out << "frame," << index << ',' << time;
            for (double value : state) {
                if (!std::isfinite(value)) throw std::runtime_error("Non-finite field");
                field_error=std::max(field_error,std::abs(value-exact(time)));
                out << ',' << value;
            }
            out << '\n';
        };
        const auto result=solve_adaptive_heat_3d(p,opts);
        for (const auto& attempt : result.attempts) {
            out << "attempt," << attempt.start_time << ',' << attempt.attempted_step
                << ',' << attempt.normalized_error << ',' << attempt.accepted << '\n';
            if (attempt.accepted != (attempt.normalized_error<=1.0)) {
                throw std::runtime_error("Adaptive acceptance disagrees with tolerance");
            }
        }
        for (const auto& d : result.diagnostics) {
            out << "energy," << d.time << ',' << d.heat_content << ',' << d.source_energy << ','
                << d.neumann_energy << ',' << d.robin_energy << ',' << d.dirichlet_energy
                << ',' << d.balance_residual << '\n';
            energy_error=std::max(energy_error,std::abs(d.balance_residual));
        }
        for (const auto& cg : result.substep_solvers) {
            if (!cg.converged) throw std::runtime_error("Nonconverged accepted substep");
            out << "cg," << cg.iterations << ',' << cg.initial_residual_norm << ','
                << cg.residual_norm << '\n';
        }
        out << "cache," << result.full_step_operator_builds << ',' << result.half_step_operator_builds
            << ',' << result.full_step_ic0_factor_builds << ',' << result.half_step_ic0_factor_builds
            << '\n';
        out.close();
        if (!out || result.final_time!=.75 || result.rejected_steps==0 ||
            frames!=result.accepted_steps+1 || result.diagnostics.size()!=result.accepted_steps ||
            result.substep_solvers.size()!=2*result.accepted_steps ||
            field_error>2e-4 || energy_error>1e-8) {
            throw std::runtime_error("Physical or trial-publication gate failed");
        }
        std::cout << std::setprecision(17) << p.diffusion.mesh.elements.size() << ','
                  << result.accepted_steps << ',' << result.rejected_steps << ','
                  << field_error << ',' << energy_error << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
