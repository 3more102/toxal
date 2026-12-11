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
#include <utility>
#include <vector>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
struct Frame {
    double error{};
    std::uint64_t digest{14695981039346656037ULL};
};
}

int main(int argc, char** argv) {
    using namespace toxal::fem;
    try {
        require(argc == 3, "usage: PROBE 16|32 ordinary|rounded|invalid-end");
        const std::string_view size(argv[1]), mode(argv[2]);
        require(size == "16" || size == "32", "unknown mesh");
        const unsigned n = size == "16" ? 16U : 32U;
        const bool fault = mode == "invalid-end";
        require(mode == "ordinary" || mode == "rounded" || fault, "unknown mode");
        const double origin = mode == "ordinary" ? 0.0 : std::ldexp(1., 52);
        auto box = make_box_mesh_3d(0., 1., 0., .5, 0., .25, n, n, n);
        TransientHeat3DProblem problem;
        problem.diffusion.mesh = std::move(box.mesh);
        const auto cells = problem.diffusion.mesh.elements.size();
        const auto nodes = problem.diffusion.mesh.nodes.size();
        require(cells == 6ULL * n * n * n && nodes == 1ULL * (n + 1) * (n + 1) * (n + 1), "wrong mesh grid");
        problem.diffusion.cell_diffusivity.assign(cells, .001);
        problem.initial_temperature.assign(nodes, 2.);
        problem.time_dependent_volumetric_capacity = [=](double x, double, double, double t) {
            const double s = t - origin;
            if (fault && s == 15.) return -1.;
            return (1. + 2. * x) * (1. + s / 4.);
        };
        problem.time_dependent_source = [=](double x, double, double, double t) {
            return (1. + 2. * x) * (1.5 + (t - origin) / 2.);
        };
        // Volume integral of (1+2x) is 1/4 m^3 on this box. At s=0,5,10,15,
        // integral C(x,s)T(s) dV for T(s)=2+s is therefore as follows.
        constexpr std::array<double, 4> exact_content{.5, 3.9375, 10.5, 20.1875};
        AdaptiveHeat3DOptions options;
        options.start_time = origin;
        options.end_time = origin + 15.;
        options.initial_step = options.max_step = 5.;
        options.min_step = 1.;
        options.absolute_tolerance = 1e-7;
        options.relative_tolerance = 0.;
        options.solver_options.relative_tolerance = 1e-12;
        std::vector<Frame> frames;
        options.on_step = [&](std::size_t i, double t, const std::vector<double>& values) {
            require(i == frames.size() && i < exact_content.size() && values.size() == nodes, "invalid frame");
            const double s = t - origin;
            require(s == 5. * static_cast<double>(i), "incorrect published time");
            Frame frame;
            for (double value : values) {
                require(std::isfinite(value), "nonfinite temperature");
                frame.error = std::max(frame.error, std::abs(value - (2. + s)));
                auto bits = std::bit_cast<std::uint64_t>(value);
                for (int byte = 0; byte < 8; ++byte) {
                    frame.digest = (frame.digest ^ (bits & 255U)) * 1099511628211ULL;
                    bits >>= 8;
                }
            }
            require(frame.error <= 1e-8, "independent field check failed");
            frames.push_back(frame);
        };
        const auto start = std::chrono::steady_clock::now();
        AdaptiveHeat3DResult result;
        try {
            result = solve_adaptive_heat_3d(problem, options);
        } catch (const std::invalid_argument& error) {
            const std::string_view why(error.what());
            if (!fault || why.find("volumetric heat capacity") == std::string_view::npos) throw;
            require(frames.size() == 3, "failure did not preserve exactly the two valid steps");
            std::cout << cells << ',' << nodes << ",invalid-end,10,"
                      << std::hex << frames.back().digest << '\n';
            return 0;
        }
        require(!fault, "invalid ending capacity was accepted");
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        require(result.accepted_steps == 3 && result.rejected_steps == 0 && frames.size() == 4 &&
                result.diagnostics.size() == 3 && result.substep_solvers.size() == 6 &&
                result.final_time == options.end_time, "wrong accepted step history");
        double total_source = 0.;
        for (std::size_t i = 1; i < frames.size(); ++i) {
            const auto& ledger = result.diagnostics[i - 1];
            const double d_source = exact_content[i] - exact_content[i - 1];
            require(ledger.time == origin + 5. * static_cast<double>(i), "ledger time mismatch");
            require(std::abs(ledger.source_energy - d_source) <= 1e-8, "independent/source energy mismatch");
            require(std::abs(ledger.heat_content - exact_content[i]) <= 1e-8, "independent/storage mismatch");
            require(std::abs(ledger.balance_residual) <= 1e-8 && ledger.neumann_energy == 0. &&
                    ledger.robin_energy == 0. && ledger.dirichlet_energy == 0., "insulated energy mismatch");
            total_source += ledger.source_energy;
            std::cout << std::setprecision(17) << cells << ',' << nodes << ',' << mode << ','
                      << 5 * i << ',' << frames[i].error << ',' << ledger.source_energy << ','
                      << ledger.heat_content << ',' << ledger.balance_residual << ','
                      << std::hex << frames[i].digest << std::dec << '\n';
        }
        require(std::abs(total_source - (exact_content.back() - exact_content.front())) <= 1e-8,
                "cumulative energy mismatch");
        rusage usage{};
        require(getrusage(RUSAGE_SELF, &usage) == 0, "missing peak memory");
        std::cerr << std::setprecision(17) << seconds << ',' << usage.ru_maxrss << ','
                  << thermal_witness::peak_virtual_kib() << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
