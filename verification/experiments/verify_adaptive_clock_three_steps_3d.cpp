#include "toxal/fem/adaptive_heat_3d.hpp"
#include "linux_process_peak.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>
#include <vector>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
struct Frame {
    double time{};
    double max_error{};
    std::uint64_t digest{14695981039346656037ULL};
};
}

int main(int argc, char** argv) {
    using namespace toxal::fem;
    try {
        require(argc == 4, "usage: PROBE 32|64 cn|be ordinary|rounded");
        const std::string_view mesh(argv[1]), scheme(argv[2]), grid(argv[3]);
        require(mesh == "32" || mesh == "64", "unknown mesh");
        require(scheme == "cn" || scheme == "be", "unknown scheme");
        require(grid == "ordinary" || grid == "rounded", "unknown grid");
        const unsigned n = mesh == "32" ? 32U : 64U;
        const bool cn = scheme == "cn";
        const bool rounded = grid == "rounded";
        const double origin = rounded ? std::ldexp(1., 52) : 0.;
        constexpr double volume = 0.125;
        // CN integrates the source ramp exactly. BE uses right-end rectangles.
        // Rounded midpoints in relative seconds are exactly 2, 8 and 12.
        const std::array<double, 4> reference = cn ? std::array{0., 12.5, 50., 112.5} :
            rounded ? std::array{0., 19., 63., 132.} : std::array{0., 18.75, 62.5, 131.25};
        auto box = make_box_mesh_3d(0., 1., 0., .5, 0., .25, n, n, n);
        TransientHeat3DProblem problem;
        problem.diffusion.mesh = std::move(box.mesh);
        const auto cells = problem.diffusion.mesh.elements.size();
        const auto nodes = problem.diffusion.mesh.nodes.size();
        require(cells == 6ULL * n * n * n && nodes == 1ULL * (n + 1) * (n + 1) * (n + 1),
                "wrong constructed mesh");
        problem.diffusion.cell_diffusivity.assign(cells, .001);
        problem.cell_volumetric_capacity.assign(cells, 1.);
        problem.initial_temperature.assign(nodes, 0.);
        problem.time_dependent_source = [=](double, double, double, double t) { return t - origin; };

        AdaptiveHeat3DOptions options;
        options.scheme = cn ? TransientHeat3DScheme::CrankNicolson : TransientHeat3DScheme::BackwardEuler;
        options.start_time = origin;
        options.end_time = origin + 15.;
        options.initial_step = options.max_step = 5.;
        options.min_step = 1.;
        options.absolute_tolerance = 12.;
        options.relative_tolerance = 0.;
        options.solver_options.relative_tolerance = 1e-12;
        std::vector<Frame> frames;
        options.on_step = [&](std::size_t i, double t, const std::vector<double>& temperatures) {
            require(i == frames.size() && i < reference.size() && temperatures.size() == nodes,
                    "wrong published frame shape");
            require(t == origin + 5. * static_cast<double>(i), "wrong published frame time");
            Frame frame;
            frame.time = t - origin;
            for (double value : temperatures) {
                require(std::isfinite(value), "nonfinite field");
                frame.max_error = std::max(frame.max_error, std::abs(value - reference[i]));
                auto bits = std::bit_cast<std::uint64_t>(value);
                for (int j = 0; j < 8; ++j) {
                    frame.digest = (frame.digest ^ (bits & 0xffU)) * 1099511628211ULL;
                    bits >>= 8;
                }
            }
            require(frame.max_error <= 1e-8, "independent temperature check failed");
            frames.push_back(frame);
        };
        const auto started = std::chrono::steady_clock::now();
        const auto result = solve_adaptive_heat_3d(problem, options);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        require(result.accepted_steps == 3 && result.rejected_steps == 0 && frames.size() == 4 &&
                result.diagnostics.size() == 3 && result.attempts.size() == 3 &&
                result.substep_solvers.size() == 6 && result.final_time == options.end_time,
                "wrong accepted time grid");
        const double expected_error = cn ? 0. : rounded ? 13. / 24. : 6.25 / 12.;
        double source_sum = 0.;
        for (std::size_t i = 1; i < frames.size(); ++i) {
            const auto& energy = result.diagnostics[i - 1];
            const auto& attempt = result.attempts[i - 1];
            require(std::abs(energy.source_energy - volume * (reference[i] - reference[i - 1])) <= 1e-8,
                    "independent per-step source check failed");
            require(std::abs(energy.balance_residual) <= 1e-8, "energy closure check failed");
            require(std::abs(attempt.normalized_error - expected_error) <= 1e-8,
                    "independent Richardson check failed");
            source_sum += energy.source_energy;
            std::cout << std::setprecision(17) << cells << ',' << nodes << ',' << scheme << ',' << grid
                      << ',' << i << ',' << frames[i].time << ',' << reference[i] << ','
                      << frames[i].max_error << ',' << energy.source_energy << ','
                      << energy.balance_residual << ',' << attempt.normalized_error << ','
                      << std::hex << frames[i].digest << std::dec << '\n';
        }
        require(std::abs(source_sum - volume * reference.back()) <= 1e-8,
                "independent cumulative heat check failed");
        rusage usage{};
        require(getrusage(RUSAGE_SELF, &usage) == 0, "missing RSS");
        std::cerr << std::setprecision(17) << seconds << ',' << usage.ru_maxrss << ','
                  << thermal_witness::peak_virtual_kib() << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
