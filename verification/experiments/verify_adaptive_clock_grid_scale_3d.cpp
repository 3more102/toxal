#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

namespace {
void require(bool ok, const char* what) {
    if (!ok) throw std::runtime_error(what);
}
}

int main(int argc, char** argv) {
    using namespace toxal::fem;
    try {
        require(argc == 4, "usage: PROBE subdivisions cn|be ordinary|rounded|one-tick");
        const std::string_view size(argv[1]), scheme(argv[2]), grid(argv[3]);
        int n{};
        const auto parsed = std::from_chars(size.data(), size.data() + size.size(), n);
        require(parsed.ec == std::errc{} && parsed.ptr == size.data() + size.size() &&
            (n == 16 || n == 32 || n == 51), "use subdivisions 16, 32 or 51");
        require(scheme == "cn" || scheme == "be", "unknown scheme");
        require(grid == "ordinary" || grid == "rounded" || grid == "one-tick", "unknown grid");
        const double initial = grid == "ordinary" ? 0.0 : std::ldexp(1.0, 52);
        const double duration = grid == "one-tick" ? 1.0 : 5.0;
        constexpr double volume = 0.125;
        const bool cn = scheme == "cn";
        auto box = make_box_mesh_3d(0., 1., 0., .5, 0., .25, n, n, n);
        TransientHeat3DProblem p;
        p.diffusion.mesh = std::move(box.mesh);
        const auto cells = p.diffusion.mesh.elements.size();
        const auto nodes = p.diffusion.mesh.nodes.size();
        require(cells == 6ULL * n * n * n && nodes == 1ULL * (n + 1) * (n + 1) * (n + 1), "wrong mesh size");
        p.diffusion.cell_diffusivity.assign(cells, 0.001);
        p.cell_volumetric_capacity.assign(cells, 1.0);
        p.initial_temperature.assign(nodes, 0.0);
        p.time_dependent_source = [=](double, double, double, double t) { return t - initial; };
        AdaptiveHeat3DOptions o;
        o.scheme = cn ? TransientHeat3DScheme::CrankNicolson : TransientHeat3DScheme::BackwardEuler;
        o.start_time = initial;
        o.end_time = initial + duration;
        o.initial_step = o.max_step = duration;
        o.min_step = 1.0;
        o.absolute_tolerance = 12.0;
        o.relative_tolerance = 0.0;
        o.solver_options.relative_tolerance = 1e-12;
        std::vector<double> frames;
        o.on_step = [&](std::size_t i, double t, const std::vector<double>& values) {
            require(i == frames.size() && values.size() == nodes, "invalid published frame");
            frames.push_back(t);
        };
        const auto start = std::chrono::steady_clock::now();
        AdaptiveHeat3DResult result;
        try {
            result = solve_adaptive_heat_3d(p, o);
        } catch (const std::runtime_error& error) {
            if (grid != "one-tick" || std::string_view(error.what()).find("representable midpoint") ==
                    std::string_view::npos) throw;
            require(frames == std::vector<double>{initial}, "failed attempt published a frame");
            std::cout << cells << ',' << nodes << ',' << scheme << ',' << grid << ",initial_only\n";
            return 0;
        }
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        require(grid != "one-tick", "accepted a step with no representable midpoint");
        require(result.accepted_steps == 1 && result.rejected_steps == 0 &&
            result.substep_solvers.size() == 2 && result.diagnostics.size() == 1 &&
            result.attempts.size() == 1, "incorrect trial count");
        require(frames == std::vector<double>({initial, initial + duration}) &&
            result.final_time == initial + duration, "incorrect output grid");
        // Independent exact solution for an insulated body with uniform heat input.
        const double expected = cn ? 12.5 : grid == "rounded" ? 19.0 : 18.75;
        const double expected_error = cn ? 0.0 : grid == "rounded" ? 13.0/24.0 : 6.25/12.0;
        double error = 0.;
        std::uint64_t fingerprint = 14695981039346656037ULL;
        for (double value : result.temperature) {
            require(std::isfinite(value), "nonfinite temperature");
            error = std::max(error, std::abs(value - expected));
            auto bits = std::bit_cast<std::uint64_t>(value);
            for (int i = 0; i < 8; ++i) {
                fingerprint = (fingerprint ^ (bits & 0xffU)) * 1099511628211ULL;
                bits >>= 8;
            }
        }
        const auto& energy = result.diagnostics[0];
        require(error <= 1e-8, "independent maximum temperature error");
        require(std::abs(energy.source_energy - volume*expected) <= 1e-8,
            "independent volume-integrated input error");
        require(std::abs(energy.balance_residual) <= 1e-8, "energy conservation error");
        require(std::abs(result.attempts[0].normalized_error - expected_error) <= 1e-8,
            "independent Richardson error");
        std::cout << std::setprecision(17) << cells << ',' << nodes << ',' << scheme << ',' << grid
                  << ',' << seconds << ',' << error << ',' << energy.source_energy << ','
                  << energy.balance_residual << ',' << result.attempts[0].normalized_error << ','
                  << std::hex << fingerprint << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
