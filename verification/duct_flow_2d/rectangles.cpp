// Fully developed rectangular duct validation. See README.md for derivation.
#include "toxal/physics/duct_flow_2d.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>

namespace {
constexpr double height = 1.e-3;
constexpr double viscosity = 1.e-3;
constexpr double drive = 100.;
constexpr double pi = std::numbers::pi;

double exact_rate(double width) {
    double series = 0;
    for (int i = 1023; i > 0; i -= 2) {
        const double n = i;
        series += std::tanh(n * pi * width / (2 * height)) / (n * n * n * n * n);
    }
    return drive * width * height * height * height / (12 * viscosity) *
        (1 - (192 / std::pow(pi, 5)) * height / width * series);
}

void run(int index) {
    using namespace toxal;
    using PC = linalg::PreconditionerType;
    using Order = fem::H1TriangleOrder;
    constexpr std::array pcs{PC::None, PC::Jacobi, PC::IncompleteCholesky0};
    constexpr std::array labels{"none", "jacobi", "ic0"};
    const double width = height * (1 + index / 8.);
    const double exact = exact_rate(width);
    for (const double grade : {0., 0.35, 0.7}) {
        for (const std::size_t n : {3U, 4U, 5U, 6U, 7U, 8U, 10U, 12U, 16U, 20U}) {
            auto grid = fem::make_rectangle_mesh_2d(0, width, 0, height, n, n);
            // Cluster toward both walls while preserving the domain.
            for (auto& p : grid.mesh.nodes) {
                const auto warp = [grade](double x, double span) {
                    if (x == 0 || x == span) return x;
                    return (1 - grade) * x + grade * span * (1 - std::cos(pi * x / span)) / 2;
                };
                p.x = warp(p.x, width);
                p.y = warp(p.y, height);
            }
            for (const auto order : {Order::P1, Order::P2}) {
                const physics::DuctFlow2DProblem problem{grid.mesh, viscosity, drive, order};
                for (std::size_t i = 0; i < pcs.size(); ++i) {
                    linalg::SolverOptions options{5000, 1.e-10, 0., pcs[i]};
                    std::cout << width / height << ',' << grade << ',' << n << ','
                              << (order == Order::P1 ? 1 : 2) << ',' << labels[i] << ',';
                    try {
                        const auto result = physics::solve_duct_flow_2d(problem, options);
                        const auto& cg = result.linear_solver;
                        const double q = result.flow_rate_m3_per_s;
                        const double d = result.viscous_dissipation_w_per_m;
                        const double w = result.pressure_work_w_per_m;
                        const double energy_squared = drive * exact - 2 * w + d;
                        if (!(energy_squared >= 0 && std::isfinite(energy_squared))) {
                            throw std::runtime_error("Invalid squared energy error");
                        }
                        std::cout << cg.solution.size() << ',' << cg.iterations << ','
                                  << cg.residual_norm / cg.initial_residual_norm << ','
                                  << q << ',' << exact << ',' << std::abs(q - exact) << ','
                                  << std::abs(q / exact - 1) << ',' << std::sqrt(energy_squared) << ','
                                  << std::abs(w - d) / w << '\n';
                    } catch (const std::exception& e) {
                        std::cout << "failure: " << e.what() << '\n';
                        throw;
                    }
                }
            }
        }
    }
}
} // namespace

int main(int argc, char** argv) try {
    const int begin = argc > 1 ? std::stoi(argv[1]) : 0;
    const int end = argc > 2 ? std::stoi(argv[2]) : 112;
    if (begin < 0 || end > 112 || begin >= end) {
        throw std::invalid_argument("Expected 0 <= begin < end <= 112");
    }
    std::cout << "aspect,grade,n,order,pc,dofs,iterations,residual_rel,flow,exact_flow,"
                 "abs_error,rel_error,energy_error,power_imbalance_rel\n" << std::setprecision(16);
    for (int index = begin; index < end; ++index) run(index);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
