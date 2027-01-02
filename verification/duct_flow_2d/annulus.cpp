// Independent circular-annulus analytical targets, uniform polygonal meshes.
// Linux verification harness. ru_maxrss is the process high-water mark in KiB.
#include "toxal/physics/duct_flow_2d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <sys/resource.h>

namespace {
using namespace toxal;
using Order = fem::H1TriangleOrder;
using PC = linalg::PreconditionerType;
using Clock = std::chrono::steady_clock;
constexpr double pi = std::numbers::pi;
constexpr double radius = .001;
constexpr double mu = .001;

fem::TriangleMesh2D annulus(double a, std::size_t n) {
    fem::TriangleMesh2D mesh;
    const auto sectors = 8 * n;
    for (std::size_t i = 0; i <= n; ++i) {
        const double r = a + (radius - a) * double(i) / double(n);
        for (std::size_t j = 0; j < sectors; ++j) {
            const double theta = 2 * pi * double(j) / double(sectors);
            mesh.nodes.push_back({r * std::cos(theta), r * std::sin(theta)});
            if (i == n) continue;
            const auto lo = i * sectors + j;
            const auto hi = i * sectors + (j + 1) % sectors;
            // Alternating local orientations exercise both normal conventions.
            mesh.elements.push_back({lo, lo + sectors, hi + sectors});
            mesh.elements.push_back({lo, hi, hi + sectors});
        }
    }
    return mesh;
}

long long nanos(Clock::time_point begin) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - begin).count();
}

void run(const std::string& source, int ratio, std::size_t n, int p, PC pc) {
    const double a = radius * ratio / 10.;
    auto mesh = annulus(a, n);
    const double d = radius * radius - a * a;
    const double h = d / std::log(radius / a);
    const double exact_unit = pi / (8 * mu) * d * (radius * radius + a * a - h);
    const linalg::SolverOptions opts{5000, 1.e-10, 0., pc};
    const auto order = p == 1 ? Order::P1 : Order::P2;
    const auto before = Clock::now();
    const physics::DuctRateModel2D model(mesh, mu, order, opts);
    const auto setup = nanos(before);
    const auto& cg = model.unit_response().linear_solver;
    physics::DuctFlow2DProblem forward{mesh, mu, 0., order};
    int target = 0;
    for (const double rate : {1.e-10, -2.e-10, 4.e-10, -8.e-10, 1.e-9, -2.e-9, 4.e-9, -8.e-9}) {
        const auto start = Clock::now();
        const auto result = model.at_flow_rate(rate);
        const auto query = nanos(start);
        forward.pressure_drop_pa_per_m = result.pressure_drop_pa_per_m;
        const auto verify = Clock::now();
        const auto check = physics::solve_duct_flow_2d(forward, opts);
        const auto direct = nanos(verify);
        const double exact = rate / exact_unit;
        double inner = 0., outer = 0.;
        std::size_t count = 0;
        for (const auto& wall : result.walls) {
            if (wall.edge[0] < 8*n) {
                inner += wall.shear_pa;
                ++count;
            } else {
                outer += wall.shear_pa;
            }
        }
        if (count != 8*n || result.walls.size() != 16*n) throw std::runtime_error("Wall count");
        inner /= double(count);
        outer /= double(count);
        const double exact_inner = exact * (h / a - 2*a) / 4;
        const double exact_outer = exact * (2*radius - h / radius) / 4;
        rusage usage{};
        if (getrusage(RUSAGE_SELF, &usage)) throw std::runtime_error("Cannot measure RSS");
        std::cout << 'a' << ratio << "-n" << n << "-p" << p << '-' << (pc == PC::None ? "cg" : "jac")
                  << '-' << ++target << ',' << source << ',' << a << ',' << radius << ',' << mu << ','
                  << n << ',' << p << ',' << (pc == PC::None ? "none" : "jacobi") << ','
                  << cg.solution.size() << ',' << cg.iterations << ',' << cg.initial_residual_norm << ','
                  << cg.residual_norm << ',' << rate << ',' << check.flow_rate_m3_per_s << ','
                  << exact << ',' << result.pressure_drop_pa_per_m << ','
                  << std::abs(result.pressure_drop_pa_per_m - exact) << ','
                  << std::abs(result.pressure_drop_pa_per_m / exact - 1.) << ','
                  << exact_inner << ',' << inner << ',' << exact_outer << ',' << outer << ','
                  << result.pressure_work_w_per_m << ',' << result.viscous_dissipation_w_per_m << ','
                  << result.wall_drag_n_per_m << ',' << result.momentum_defect_n_per_m << ','
                  << setup << ',' << query << ',' << direct << ',' << usage.ru_maxrss << '\n';
    }
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2) throw std::invalid_argument("Pass the solver source commit");
    std::cout << "id,solver_commit,inner_m,outer_m,mu_Pa_s,n,p,pc,dofs,unit_iterations,initial_residual,"
                 "final_residual,rate_m3_s,forward_rate_m3_s,exact_Pa_m,computed_Pa_m,abs_Pa_m,relative,"
                 "exact_inner_Pa,inner_Pa,exact_outer_Pa,outer_Pa,work_W_m,dissipation_W_m,"
                 "drag_N_m,defect_N_m,setup_ns,query_ns,forward_ns,process_peak_KiB\n"
              << std::setprecision(16);
    for (int ratio = 1; ratio <= 8; ++ratio)
        for (std::size_t n : {2U, 4U, 8U, 16U})
            for (int p : {1, 2})
                for (const auto pc : {PC::None, PC::Jacobi})
                    run(argv[1], ratio, n, p, pc);
}
