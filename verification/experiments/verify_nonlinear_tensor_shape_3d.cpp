#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <string_view>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using namespace toxal::fem;
constexpr double dt = 0.125;

double exact(double x, double, double, double) { return 300. + x*x; }

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

struct Evidence {
    double l2, h1, balance, robin_error, reaction_error;
    std::size_t iterations;
};

// Manufactured steady field advanced with the nonlinear transient solver.
// For u=T-300=x², Kxx=4+.2u, so div(K grad T)=8+1.2x².
// Cross terms change independently of Kxx. The y/z faces carry their
// independently prescribed outward fluxes even though the temperature is 1D.
TransientHeat3DProblem problem(unsigned n, bool evolving) {
    auto box = make_box_mesh_3d(0., 1., 0., 1., 0., 1., n, n, n);
    TransientHeat3DProblem p;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](auto coord, double limit) {
            return std::all_of(face.begin(), face.end(), [&](auto i) {
                return coord(box.mesh.nodes[i]) == limit;
            });
        };
        const auto x = [](auto v) { return v.x; };
        const auto y = [](auto v) { return v.y; };
        const auto z = [](auto v) { return v.z; };
        if (on(x, 0.)) {
            p.time_dependent_dirichlet_faces.push_back({face,
                [evolving](double x0, double y0, double z0, double t) {
                    return exact(x0, y0, z0, 0.) + (evolving ? t*t : 0.);
                }});
        } else if (on(x, 1.)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double, double, double, double) { return 4.; },
                [evolving](double, double, double, double t) {
                    return 303.1 + (evolving ? 1.1*t*t : 0.);
                }});
        } else {
            const bool on_y = on(y, 0.) || on(y, 1.);
            require(on_y || on(z, 0.) || on(z, 1.), "unclassified face");
            const double sign = on(y, 0.) || on(z, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign, on_y, evolving](double x0, double, double, double t) {
                    const double u = x0*x0 + (evolving ? t*t : 0.);
                    const double k = on_y ? .4+.10*u : -.3+.04*u;
                    return sign*2.*x0*k;
                }});
        }
    }
    p.diffusion.mesh = std::move(box.mesh);
    const auto& mesh = p.diffusion.mesh;
    for (const auto& v : mesh.nodes) p.initial_temperature.push_back(exact(v.x, v.y, v.z, 0.));
    // For u=x²+t², storage is (3+.2u)∂T/∂t and div(K grad T)=8+1.2x²+.4t².
    p.time_dependent_source = [evolving](double x, double, double, double t) {
        if (!evolving) return -8.-1.2*x*x;
        return 2.*t*(3.+.2*(x*x+t*t)) - 8.-1.2*x*x-.4*t*t;
    };
    p.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree;
    return p;
}

NonlinearHeatMaterial3D material(bool freeze_cross) {
    return {
        [freeze_cross](double t) {
            const double u = t-300.;
            const double cross = freeze_cross ? 0. : u;
            return SymmetricTensor3D{4.+.2*u,3.+.1*u,2.+.05*u,.4+.10*cross,
                                     -.3+.04*cross,.1};
        },
        [](double a, double b) { return 3.+.1*((a-300.)+(b-300.)); }};
}

Evidence run(unsigned n, bool freeze_cross) {
    const auto p = problem(n, false);
    const auto& mesh = p.diffusion.mesh;
    NonlinearHeatStep3DOptions opts;
    opts.time_step = dt;
    opts.absolute_tolerance_kelvin = 1e-10;
    opts.solver_options.relative_tolerance = 1e-13;
    opts.max_abs_physical_balance_joules = 1e-8;
    const auto solved = solve_nonlinear_heat_step_3d(p, material(freeze_cross), opts);
    require(solved.converged && solved.time == dt && solved.frozen_diagnostics &&
            solved.physical_storage_audit, "nonlinear solve or energy audit failed");
    const auto& b = *solved.frozen_diagnostics;
    require(std::abs(b.source_energy+8.4*dt) < 1e-10 &&
            std::abs(b.neumann_energy) < 1e-10, "closed-form source or Neumann integral failed");
    const ExactScalarField3D oracle{
        [](double x, double y, double z) { return exact(x, y, z, 0.); },
        [](double x, double, double) { return 2.*x; },
        [](double, double, double) { return 0.; },
        [](double, double, double) { return 0.; }};
    const auto error = compute_error_norms_3d(mesh, solved.temperature, oracle);
    return {error.l2, error.h1_seminorm, std::abs(solved.physical_storage_audit->balance_residual_joules),
            std::abs(b.robin_energy-8.4*dt), std::abs(b.dirichlet_energy), solved.iterations};
}

// H(T)=3u+u²/10, u=T-300. Use the exact barycentric moments
// of the uniform equal-volume P1 mesh, not the solver's storage ledger.
long double enthalpy(const TetrahedralMesh3D& mesh, const std::vector<double>& temperature) {
    long double sum = 0;
    for (const auto& tet : mesh.elements) {
        long double first = 0, squares = 0;
        for (auto i : tet) {
            const long double u = temperature.at(i) - 300.L;
            first += u;
            squares += u*u;
        }
        sum += .75L*first + (first*first+squares)/200.L;
    }
    return sum / static_cast<long double>(mesh.elements.size());
}

struct AdaptiveEvidence {
    double l2{}, h1{}, closure{}, prescribed_gap{};
    std::size_t accepted{}, rejected{};
};

AdaptiveEvidence run_adaptive(unsigned n, bool freeze_cross) {
    const auto p = problem(n, true);
    const auto law = material(freeze_cross);
    NonlinearHeatControllerOptions3D opts;
    opts.end_time = dt;
    opts.max_step = dt;
    opts.tolerance_kelvin = 1e-4;
    opts.step_options.absolute_tolerance_kelvin = 1e-10;
    opts.step_options.solver_options.relative_tolerance = 1e-13;
    opts.step_options.max_abs_physical_balance_joules = 1e-8;
    NonlinearHeatControllerState3D state;
    state.temperature = p.initial_temperature;
    state.next_step = dt;
    const auto& mesh = p.diffusion.mesh;
    auto previous_h = enthalpy(mesh, state.temperature);
    double previous_time = 0.;
    AdaptiveEvidence e;
    while (const auto step = advance_adaptive_nonlinear_heat_3d(p, law, opts, state)) {
        require(!step->attempts.empty(), "adaptive trial lacks diagnostics");
        for (auto a = step->attempts.begin(); a != step->attempts.end()-1; ++a) {
            require(a->status == NonlinearHeatAdaptiveStatus3D::TemporalError &&
                    a->estimated_error_kelvin && *a->estimated_error_kelvin > opts.tolerance_kelvin,
                    "unexpected nonlinear failure or invalid rejection");
            ++e.rejected;
        }
        const auto& accepted = step->attempts.back();
        require(accepted.status == NonlinearHeatAdaptiveStatus3D::Accepted &&
                accepted.estimated_error_kelvin &&
                *accepted.estimated_error_kelvin <= opts.tolerance_kelvin,
                "adaptive step exceeded temporal tolerance");
        double input = 0.;
        for (const auto& b : step->accepted_half_budgets) {
            require(std::isfinite(b.source_energy) && std::isfinite(b.neumann_energy) &&
                    std::isfinite(b.robin_energy) && std::isfinite(b.dirichlet_energy),
                    "non-finite accepted boundary or source energy");
            const double width = b.time - previous_time;
            require(width > 0., "accepted half-step did not advance");
            previous_time = b.time;
            const double t2 = b.time*b.time;
            const double source = width*(2.*b.time*(3.+.2*(1./3.+t2))-8.4-.4*t2);
            e.prescribed_gap = std::max({e.prescribed_gap, std::abs(b.source_energy-source),
                                        std::abs(b.neumann_energy)});
            input += b.source_energy+b.neumann_energy+b.robin_energy+b.dirichlet_energy;
        }
        const auto h = enthalpy(mesh, state.temperature);
        const auto closure = static_cast<double>(std::abs(h-previous_h-input));
        require(std::isfinite(closure), "non-finite independent enthalpy check");
        e.closure = std::max(e.closure, closure);
        previous_h = h;
        require(previous_time == state.time, "ledger and field disagree on accepted time");
        ++e.accepted;
    }
    require(state.time == dt && state.accepted_steps == e.accepted &&
            state.rejected_steps == e.rejected && e.rejected > 0,
            "adaptive case did not exercise rejected trials and reach the horizon");
    const ExactScalarField3D oracle{
        [](double x, double, double) { return 300.+x*x+dt*dt; },
        [](double x, double, double) { return 2.*x; },
        [](double, double, double) { return 0.; },
        [](double, double, double) { return 0.; }};
    const auto error = compute_error_norms_3d(mesh, state.temperature, oracle);
    e.l2 = error.l2;
    e.h1 = error.h1_seminorm;
    return e;
}

void verify_adaptive_spatial() {
    std::cout << "n,frozen_cross,L2_K,H1_K_per_m,max_macro_closure_J,prescribed_gap_J,accepted,rejected\n";
    const auto checked = [](unsigned n, bool frozen) {
        const auto e = run_adaptive(n, frozen);
        std::cout << n << ',' << frozen << ',' << e.l2 << ',' << e.h1 << ','
                  << e.closure << ',' << e.prescribed_gap << ',' << e.accepted << ',' << e.rejected << '\n';
        require(std::isfinite(e.l2) && e.l2 > 0. && std::isfinite(e.h1) && e.h1 > 0. &&
                e.closure < 1e-8 && e.prescribed_gap < 1e-10,
                "adaptive spatial accuracy or energy audit failed");
        return e;
    };
    AdaptiveEvidence previous;
    for (unsigned n : {2u, 4u, 8u}) {
        const auto e = checked(n, false);
        if (previous.accepted != 0)
            require(e.l2 < .40*previous.l2 && e.h1 < .62*previous.h1,
                    "adaptive spatial convergence regressed");
        previous = e;
    }
    require(previous.l2 < .004 && previous.h1 < .086, "fine adaptive field exceeds error limits");
    const auto wrong = checked(8, true);
    require(wrong.l2 > 1.1*previous.l2, "frozen off-diagonal tensor escaped the spatial oracle");
}

void print(unsigned n, const Evidence& e, bool frozen) {
    std::cout << n << ',' << frozen << ',' << e.l2 << ',' << e.h1 << ','
              << e.balance << ',' << e.robin_error << ',' << e.reaction_error << ','
              << e.iterations << '\n';
}
}

int main(int argc, char** argv) {
    try {
        std::cout.imbue(std::locale::classic());
        std::cout << std::setprecision(12);
        if (argc == 2 && std::string_view(argv[1]) == "--adaptive") {
            verify_adaptive_spatial();
            return 0;
        }
        require(argc == 1, "usage: toxal_nonlinear_tensor_shape_3d [--adaptive]");
        std::cout
                  << "n,frozen_cross,L2_K,H1_K_per_m,abs_balance_J,Robin_error_J,Dirichlet_error_J,Picard_iterations\n";
        Evidence prior{};
        for (unsigned n : {2u,4u,8u,16u}) {
            const auto e = run(n, false);
            print(n, e, false);
            require(e.l2 > 0. && e.h1 > 0. && e.balance < 1e-8 &&
                    std::isfinite(e.robin_error) && std::isfinite(e.reaction_error),
                    "invalid error or heat balance");
            if (prior.l2 > 0.)
                require(e.l2 < .35*prior.l2 && e.h1 < .60*prior.h1,
                        "nonlinear spatial convergence regressed");
            prior = e;
        }
        require(prior.l2 < .001 && prior.h1 < .045 &&
                prior.robin_error < 2e-5 && prior.reaction_error < 2e-5,
                "fine-mesh error or individual boundary budget exceeded its limit");
        const auto frozen = run(16, true);
        print(16, frozen, true);
        require(frozen.l2 > 2.*prior.l2 && frozen.balance < 1e-8,
                "incorrect tensor was not detected independently of heat closure");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
