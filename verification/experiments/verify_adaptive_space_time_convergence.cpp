#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>
#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
using namespace toxal::fem;
constexpr double dt = .5;
void check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
double exact(double x, double y, double z, double t) {
    return 2. + x*x + 2.*y + 3.*z + t/4.;
}
double stored(double t) { return (1.+t/4.)*(29./6.+t/4.); }
constexpr auto monomials = [] {
    std::array<std::array<unsigned, 4>, 10> exponents{};
    for (unsigned i = 0; i < 4; ++i) exponents[i][i] = 1;
    unsigned term = 4;
    for (unsigned i = 0; i < 4; ++i) {
        for (unsigned j = i+1; j < 4; ++j) {
            exponents[term][i] = exponents[term][j] = 1;
            ++term;
        }
    }
    return exponents;
}();
constexpr auto weights = [] {
    constexpr std::array<double, 8> factorial{1,1,2,6,24,120,720,5040};
    std::array<std::array<double, 10>, 10> m{};
    for (unsigned a = 0; a < 10; ++a) {
        for (unsigned b = 0; b <= a; ++b) {
            unsigned sum = 0;
            double numerator = a == b ? 6. : 12.;
            for (unsigned i = 0; i < 4; ++i) {
                const auto degree = monomials[a][i] + monomials[b][i];
                sum += degree;
                numerator *= factorial[degree];
            }
            m[a][b] = numerator / factorial[3+sum];
        }
    }
    return m;
}();

struct Errors { double max_nodal{}, l2{}, storage{}, closure{}, source{}, robin{}; };
Errors run(unsigned n) {
    auto box = make_box_mesh_3d(0., 1., 0., 1., 0., 1., n, n, n);
    TransientHeat3DProblem p;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](auto coordinate, double limit) {
            return std::all_of(face.begin(), face.end(), [&](auto i) {
                return coordinate(box.mesh.nodes[i]) == limit;
            });
        };
        const auto x = [](auto v) { return v.x; };
        const auto y = [](auto v) { return v.y; };
        const auto z = [](auto v) { return v.z; };
        if (on(x, 0.)) {
            p.time_dependent_dirichlet_faces.push_back({face, exact});
        } else if (on(x, 1.)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double, double, double, double t) { return 2.+t; },
                [](double a, double b, double c, double t) {
                    return exact(a,b,c,t)+(10.75+t/2.)/(2.+t);
                }});
        } else if (on(y, 0.) || on(y, 1.)) {
            const double sign = on(y, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double a, double, double, double) { return sign*(7.125+a+a*a/2.); }});
        } else {
            check(on(z, 0.) || on(z, 1.), "unclassified face");
            const double sign = on(z, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double a, double, double, double) { return sign*(6.75-a/2.); }});
        }
    }
    p.diffusion.mesh = std::move(box.mesh);
    const auto& mesh = p.diffusion.mesh;
    for (const auto& v : mesh.nodes) p.initial_temperature.push_back(exact(v.x,v.y,v.z,0.));
    p.time_dependent_diffusivity_tensor = [](double x, double, double, double t) {
        return SymmetricTensor3D{4.+x*(1.+t/4.),3.,2.,.5+x/4.,-.25,.375};
    };
    p.time_dependent_volumetric_capacity = [](double, double, double, double t) { return 1.+t/4.; };
    p.time_dependent_source = [](double x, double y, double z, double t) {
        return (2.+x*x+2.*y+3.*z)/4.+.25+t/8. -(8.5+4.*x*(1.+t/4.));
    };
    p.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree;
    AdaptiveHeat3DOptions opt;
    opt.initial_step = opt.max_step = dt;
    opt.end_time = 3.*dt;
    // Fixed macro cap isolates the mesh error; a separate test covers timestep adaptation.
    opt.absolute_tolerance = .1;
    opt.relative_tolerance = 0.;
    opt.solver_options.relative_tolerance = 1e-13;
    std::size_t frames = 0;
    opt.on_step = [&](std::size_t i, double t, const auto& field) {
        check(i == frames++ && i <= 3 && t == static_cast<double>(i)*dt &&
              field.size() == mesh.nodes.size(), "wrong accepted time grid");
    };
    const auto start = std::chrono::steady_clock::now();
    const auto result = solve_adaptive_heat_3d(p, opt);
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(result.accepted_steps == 3 && result.rejected_steps == 0 && frames == 4 &&
          result.diagnostics.size() == 3 && result.substep_solvers.size() == 6 &&
          result.final_time == 3.*dt, "wrong acceptance history");
    Errors e;
    std::vector<double> delta;
    for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
        const auto& v = mesh.nodes[i];
        const double d = result.temperature.at(i)-exact(v.x,v.y,v.z,opt.end_time);
        check(std::isfinite(d), "nonfinite field");
        delta.push_back(d);
        e.max_nodal = std::max(e.max_nodal,std::abs(d));
    }
    // Integrate (P1 numerical field - exact quadratic) squared, not a nodal RMS.
    // The unit-cube regular mesh has equal-volume tetrahedra.
    double square = 0.;
    for (const auto& tet : mesh.elements) {
        std::array<double, 10> c{delta[tet[0]],delta[tet[1]],delta[tet[2]],delta[tet[3]]};
        unsigned term = 4;
        for (unsigned i = 0; i < 4; ++i) {
            for (unsigned j = i+1; j < 4; ++j) {
                const double dx = mesh.nodes[tet[i]].x-mesh.nodes[tet[j]].x;
                c[term++] = dx*dx;
            }
        }
        for (unsigned a = 0; a < 10; ++a) {
            for (unsigned b = 0; b <= a; ++b) square += c[a]*c[b]*weights[a][b];
        }
    }
    e.l2 = std::sqrt(square/static_cast<double>(mesh.elements.size()));
    check(std::isfinite(e.l2) && e.l2 > 0., "invalid integrated field error");
    for (std::size_t i = 0; i < result.diagnostics.size(); ++i) {
        const auto& d = result.diagnostics[i];
        const double t = static_cast<double>(i+1)*dt, midpoint = t-dt/2.;
        const double source = dt*(29./24.+.25-10.5-3.*midpoint/8.);
        check(d.time == t && std::isfinite(d.heat_content) && std::isfinite(d.source_energy) &&
              std::isfinite(d.robin_energy) && std::isfinite(d.balance_residual) &&
              std::abs(d.neumann_energy) <= 1e-8, "invalid energy terms");
        e.storage = std::max(e.storage,std::abs(d.heat_content-stored(t)));
        e.source = std::max(e.source,std::abs(d.source_energy-source));
        e.robin = std::max(e.robin,std::abs(d.robin_energy-dt*(10.75+midpoint/2.)));
        e.closure = std::max(e.closure,std::abs(d.balance_residual));
    }
    check(e.closure <= 1e-8 && e.source <= 1e-8, "source or energy balance fails");
    std::cout << std::setprecision(17) << n << ',' << mesh.elements.size() << ',' << mesh.nodes.size()
              << ',' << e.max_nodal << ',' << e.l2 << ',' << e.storage << ',' << e.closure
              << ',' << e.source << ',' << e.robin << '\n';
    std::cerr << std::setprecision(17) << n << ',' << elapsed;
#if defined(__linux__)
    rusage r{};
    check(getrusage(RUSAGE_SELF, &r) == 0, "missing peak RSS");
    std::cerr << ',' << r.ru_maxrss;
#endif
    std::cerr << '\n';
    return e;
}
}

int main(int argc, char** argv) {
    try {
        check(argc == 2, "usage: PROBE 4|8|16|32|convergence");
        const std::string_view mode = argv[1];
        if (mode == "convergence") {
            const auto coarse = run(4), medium = run(8), fine = run(16);
            const auto near_second_order = [](double a, double b) {
                return a / b >= 3.4 && a / b <= 4.6;
            };
            check(near_second_order(coarse.l2,medium.l2) && near_second_order(medium.l2,fine.l2),
                  "continuous L2 error is not approximately second-order");
            check(fine.storage < medium.storage && medium.storage < coarse.storage,
                  "stored energy error did not decrease");
        } else {
            check(mode == "4" || mode == "8" || mode == "16" || mode == "32", "unknown mesh");
            run(mode == "4" ? 4U : mode == "8" ? 8U : mode == "16" ? 16U : 32U);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
