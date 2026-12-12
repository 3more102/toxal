#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/fem/mesh3d.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
using namespace toxal::fem;
constexpr double dt = .125;
constexpr double film = 5.;

void require(bool condition, const char* description) {
    if (!condition) throw std::runtime_error(description);
}

double temperature(double x, double, double, double t) { return 300. + x + t; }

TransientHeat3DProblem make_problem(unsigned n) {
    auto box = make_box_mesh_3d(0., 1., 0., 1., 0., 1., n, n, n);
    TransientHeat3DProblem p;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](auto coordinate, double at) {
            return std::ranges::all_of(face, [&](auto i) {
                return coordinate(box.mesh.nodes[i]) == at;
            });
        };
        const auto x = [](auto a) { return a.x; };
        const auto y = [](auto a) { return a.y; };
        const auto z = [](auto a) { return a.z; };
        if (on(x, 0.)) {
            p.time_dependent_dirichlet_faces.push_back({face, temperature});
        } else if (on(x, 1.)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double, double, double, double) { return film; },
                [](double, double, double, double t) {
                    return 301. + t + (2. + 8.*(1.+t)*(1.+t))/film;
                }});
        } else {
            const bool y_side = on(y, 0.) || on(y, 1.);
            require(y_side || on(z, 0.) || on(z, 1.), "unclassified face");
            const double sign = on(y, 0.) || on(z, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign, y_side](double a, double, double, double t) {
                    return sign*(y_side ? .25+.10*(a+t) : -.15);
                }});
        }
    }
    p.diffusion.mesh = std::move(box.mesh);
    for (const auto& v : p.diffusion.mesh.nodes)
        p.initial_temperature.push_back(temperature(v.x, v.y, v.z, 0.));
    // C = 3, div(K grad(T)) = 16(x+t), sampling at the BE endpoint.
    p.time_dependent_source = [](double x, double, double, double t) {
        return 3. - 16.*(x+t);
    };
    return p;
}

SymmetricTensor3D conductivity(double t) {
    const double u = t - 300.;
    return {2.+8.*u*u, 3.+u*u, 4.+.1*u*u, .25+.10*u, -.15, .05};
}

struct Evidence {
    double error{}, physical_gap{}, film_gap{}, base_gap{}, closure{};
    std::size_t iterations{};
};

Evidence run(const TransientHeat3DProblem& p, NonlinearHeatConductivityQuadrature3D rule) {
    const NonlinearHeatMaterial3D material{conductivity, [](double, double) { return 3.; }};
    NonlinearHeatStep3DOptions opts;
    opts.time_step = dt;
    opts.absolute_tolerance_kelvin = 1e-10;
    opts.solver_options.relative_tolerance = 1e-13;
    opts.max_abs_physical_balance_joules = 1e-8;
    opts.conductivity_quadrature = rule;
    const auto solved = solve_nonlinear_heat_step_3d(p, material, opts);
    require(solved.converged && solved.time == dt && solved.frozen_diagnostics &&
            solved.physical_storage_audit, "nonlinear solve or storage audit failed");
    const auto& ledger = *solved.frozen_diagnostics;
    const auto& audit = *solved.physical_storage_audit;
    require(std::abs(ledger.source_energy - dt*(3.-16.*(.5+dt))) < 1e-11 &&
            std::abs(ledger.neumann_energy) < 1e-11, "prescribed load integral is wrong");
    Evidence e;
    for (std::size_t i=0; i<solved.temperature.size(); ++i) {
        const auto& v = p.diffusion.mesh.nodes[i];
        e.error = std::max(e.error,
            std::abs(solved.temperature[i]-temperature(v.x, v.y, v.z, dt)));
    }
    e.physical_gap = std::abs(audit.enthalpy_change_joules - 3.*dt);
    e.film_gap = std::abs(ledger.robin_energy - dt*(2.+8.*(1.+dt)*(1.+dt)));
    e.base_gap = std::abs(ledger.dirichlet_energy + dt*(2.+8.*dt*dt));
    e.closure = std::abs(audit.balance_residual_joules);
    e.iterations = solved.iterations;
    return e;
}

void check_invalid_sample() {
    const auto p = make_problem(2);
    constexpr double selected = .2927050983124842; // 0.5 times the large barycentric coordinate
    bool sampled = false;
    const NonlinearHeatMaterial3D law{
        [&](double t) {
            if (std::abs(t-300.-selected)<.005) {
                sampled = true;
                return SymmetricTensor3D{-1., 3., 4., 0., 0., 0.};
            }
            return conductivity(t);
        }, [](double, double) { return 3.; }};
    NonlinearHeatStep3DOptions opts;
    opts.time_step = dt;
    opts.conductivity_quadrature = NonlinearHeatConductivityQuadrature3D::DegreeTwo;
    bool rejected = false;
    try {
        (void)solve_nonlinear_heat_step_3d(p, law, opts);
    } catch (const std::invalid_argument&) {
        rejected = sampled;
    }
    require(rejected, "indefinite interior sample was hidden by the cell mean");
}
}

void print(unsigned n, const char* rule, const Evidence& e) {
    std::cout << n << ',' << rule << ',' << e.error << ',' << e.physical_gap
              << ',' << e.film_gap << ',' << e.base_gap << ',' << e.closure << ','
              << e.iterations << '\n';
}

int main(int argc, char** argv) {
    try {
        std::cout.imbue(std::locale::classic());
        std::cout << std::setprecision(12)
                  << "n,rule,error_K,storage_gap_J,film_gap_J,dirichlet_gap_J,closure_J,picard\n";
        if (argc>1) {
            require(argc==3, "usage: toxal_quadratic_conductivity_3d [16|32 centroid|degree-two]");
            const std::string_view mesh = argv[1], rule = argv[2];
            require((mesh=="16" || mesh=="32") && (rule=="centroid" || rule=="degree-two"),
                    "unsupported witness mesh or quadrature");
            const unsigned n = mesh=="16" ? 16u : 32u;
            const auto p = make_problem(n);
            const auto mode = rule=="centroid" ? NonlinearHeatConductivityQuadrature3D::Centroid :
                NonlinearHeatConductivityQuadrature3D::DegreeTwo;
            print(n, argv[2], run(p, mode));
            return 0;
        }
        for (unsigned n : {2u, 4u, 8u}) {
            const auto p = make_problem(n);
            const auto centroid = run(p, NonlinearHeatConductivityQuadrature3D::Centroid);
            const auto degree_two = run(p, NonlinearHeatConductivityQuadrature3D::DegreeTwo);
            print(n, "centroid", centroid);
            print(n, "degree-two", degree_two);
            require(centroid.error > 1e-6, "centroid control did not reveal quadrature error");
            require(degree_two.error < 2e-8 && degree_two.physical_gap < 2e-8 &&
                    degree_two.film_gap < 2e-8 && degree_two.base_gap < 2e-8,
                    "degree-two stiffness missed the analytic temperature or energy");
        }
        check_invalid_sample();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
