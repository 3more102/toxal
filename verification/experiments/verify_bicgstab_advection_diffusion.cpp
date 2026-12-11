#include "toxal/linalg/bicgstab.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>

int main() {
    using namespace toxal::linalg;
    constexpr double pi = std::numbers::pi;
    constexpr double diffusion = 0.7;
    constexpr double speed = 3.0;
    double previous_error = 0.0;
    std::cout << "intervals,unknowns,iterations,l2_error,refinement_order,true_residual,capped_residual\n"
              << std::setprecision(17);
    for (const unsigned intervals : {32U, 64U, 128U}) {
        const std::size_t side = intervals - 1;
        const std::size_t unknowns = side * side;
        const double h = 1.0 / intervals;
        const double d = diffusion / (h * h);
        const double a = speed / (2.0 * h);
        std::vector<Triplet> triplets;
        triplets.reserve(5 * unknowns);
        std::vector<double> rhs(unknowns);
        std::vector<double> exact(unknowns);
        const auto for_each_node = [&](auto process) {
            for (std::size_t y = 0; y < side; ++y) {
                for (std::size_t x = 0; x < side; ++x) {
                    process(x, y, y * side + x);
                }
            }
        };
        for_each_node([&](std::size_t x, std::size_t y, std::size_t i) {
            const double px = pi * static_cast<double>(x + 1) * h;
            const double py = 2.0 * pi * static_cast<double>(y + 1) * h;
            exact[i] = std::sin(px) * std::sin(py);
            // Continuous forcing, not computed as A*u on the grid.
            rhs[i] = 5.0 * pi * pi * diffusion * exact[i]
                     + speed * pi * std::cos(px) * std::sin(py);
            triplets.push_back({i, i, 4.0 * d});
            if (x > 0) triplets.push_back({i, i - 1, -d - a});
            if (x + 1 < side) triplets.push_back({i, i + 1, -d + a});
            if (y > 0) triplets.push_back({i, i - side, -d});
            if (y + 1 < side) triplets.push_back({i, i + side, -d});
        });
        const auto matrix = CsrMatrix::from_triplets(unknowns, unknowns, triplets);
        SolverOptions options{1000, 1e-10, 1e-14, PreconditionerType::Jacobi};
        const auto solution = solve_bicgstab(matrix, rhs, options);
        options.max_iterations = 3;
        const auto capped = solve_bicgstab(matrix, rhs, options);
        const auto independent_residual = [&](const std::vector<double>& u) {
            double squared = 0.0;
            for_each_node([&](std::size_t x, std::size_t y, std::size_t i) {
                const double center = u[i];
                const double left = x > 0 ? u[i - 1] : 0.0;
                const double right = x + 1 < side ? u[i + 1] : 0.0;
                const double below = y > 0 ? u[i - side] : 0.0;
                const double above = y + 1 < side ? u[i + side] : 0.0;
                const double ax = d * (4.0 * center - left - right - below - above)
                                  + a * (right - left);
                const double r = rhs[i] - ax;
                squared += r * r;
            });
            return std::sqrt(squared);
        };
        if (!solution.converged || capped.converged || capped.iterations != 3) {
            throw std::runtime_error("BiCGSTAB convergence/cap gate failed");
        }
        const double true_residual = independent_residual(solution.solution);
        const double capped_residual = independent_residual(capped.solution);
        if (!(true_residual <= 1.02e-10 * solution.initial_residual_norm)
            || std::abs(capped.residual_norm - capped_residual) > 1e-10 * capped_residual) {
            throw std::runtime_error("independent residual gate failed");
        }
        double squared = 0.0;
        for (std::size_t i = 0; i < unknowns; ++i) {
            const double error = solution.solution[i] - exact[i];
            squared += error * error;
        }
        const double error = h * std::sqrt(squared);
        const double order = previous_error > 0.0 ? std::log2(previous_error / error) : 0.0;
        if (!std::isfinite(error) || !(error > 0.0)
            || (previous_error > 0.0 && !(order > 1.95 && order < 2.05))) {
            throw std::runtime_error("second-order verification failed");
        }
        std::cout << intervals << ',' << unknowns << ',' << solution.iterations << ','
                  << error << ',' << order << ',' << true_residual << ',' << capped_residual << '\n';
        previous_error = error;
    }
}
