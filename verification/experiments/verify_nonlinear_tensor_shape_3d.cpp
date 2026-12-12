#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/fem/nonlinear_heat_step_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <utility>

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
Evidence run(unsigned n, bool freeze_cross) {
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
            p.time_dependent_dirichlet_faces.push_back({face, exact});
        } else if (on(x, 1.)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double, double, double, double) { return 4.; },
                [](double, double, double, double) { return 303.1; }});
        } else {
            const bool on_y = on(y, 0.) || on(y, 1.);
            require(on_y || on(z, 0.) || on(z, 1.), "unclassified face");
            const double sign = on(y, 0.) || on(z, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign, on_y](double x0, double, double, double) {
                    const double k = on_y ? .4+.10*x0*x0 : -.3+.04*x0*x0;
                    return sign*2.*x0*k;
                }});
        }
    }
    p.diffusion.mesh = std::move(box.mesh);
    const auto& mesh = p.diffusion.mesh;
    for (const auto& v : mesh.nodes) p.initial_temperature.push_back(exact(v.x, v.y, v.z, 0.));
    p.time_dependent_source = [](double x, double, double, double) { return -8.-1.2*x*x; };
    p.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree;
    const NonlinearHeatMaterial3D material{
        [freeze_cross](double t) {
            const double u = t-300.;
            const double cross = freeze_cross ? 0. : u;
            return SymmetricTensor3D{4.+.2*u,3.+.1*u,2.+.05*u,.4+.10*cross,
                                     -.3+.04*cross,.1};
        },
        [](double a, double b) { return 3.+.1*((a-300.)+(b-300.)); }};
    NonlinearHeatStep3DOptions opts;
    opts.time_step = dt;
    opts.absolute_tolerance_kelvin = 1e-10;
    opts.solver_options.relative_tolerance = 1e-13;
    opts.max_abs_physical_balance_joules = 1e-8;
    const auto solved = solve_nonlinear_heat_step_3d(p, material, opts);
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

void print(unsigned n, const Evidence& e, bool frozen) {
    std::cout << n << ',' << frozen << ',' << e.l2 << ',' << e.h1 << ','
              << e.balance << ',' << e.robin_error << ',' << e.reaction_error << ','
              << e.iterations << '\n';
}
}

int main() {
    try {
        std::cout << std::setprecision(12)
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
