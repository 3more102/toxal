#include "toxal/fem/adaptive_heat_3d.hpp"
#include "space_time_tensor_fixture.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#if defined(__linux__)
#include <fstream>
#include <sys/resource.h>
#endif
#include <vector>

namespace {
using namespace toxal::fem;
using thermal_tensor_witness::check;
using thermal_tensor_witness::temperature;
using thermal_tensor_witness::storage;
constexpr double dt = .5;
}

int main(int argc, char** argv) {
    try {
        check(argc >= 3 && argc <= 6,
              "usage: PROBE 8|16|32|48|56|64|72 full|frozen|diagonal [fixed-profile|adaptive-profile [none|jacobi|ic0 [keep|release|release-both]]]");
        const std::string_view run_mode = argc >= 4 ? argv[3] : "";
        const bool profile = run_mode == "fixed-profile";
        const bool adaptive_profile = run_mode == "adaptive-profile";
        const std::string_view size = argv[1], mode = argv[2];
        check(size == "8" || size == "16" || size == "32" || size == "48" ||
              size == "56" || size == "64" || size == "72", "invalid mesh");
        check(argc == 3 || ((profile || adaptive_profile) && mode == "full"),
              "only the exact material supports profiling");
        const std::string_view cg_mode = argc >= 5 ? argv[4] : "none";
        const bool cache_profile = argc == 6;
        const std::string_view cache_mode = cache_profile ? argv[5] : "keep";
        check(!cache_profile || (adaptive_profile && (cache_mode == "keep" || cache_mode == "release" || cache_mode == "release-both")),
              "cache policy is only valid for adaptive profiling");
        check(cg_mode == "none" || cg_mode == "jacobi" || cg_mode == "ic0",
              "invalid CG preconditioner");
        using toxal::linalg::PreconditionerType;
        const auto preconditioner = cg_mode == "ic0" ? PreconditionerType::IncompleteCholesky0 :
            cg_mode == "jacobi" ? PreconditionerType::Jacobi : PreconditionerType::None;
        check(mode == "full" || mode == "frozen" || mode == "diagonal", "invalid tensor mode");
        const auto n = static_cast<unsigned>(std::atoi(argv[1]));
        auto p = thermal_tensor_witness::make_problem(n, mode);
        const auto& nodes = p.diffusion.mesh.nodes;
        AdaptiveHeat3DOptions opt;
        opt.initial_step = opt.max_step = dt;
        opt.end_time = 3.*dt;
        opt.absolute_tolerance = mode == "full" ? 1e-8 : 1.;
        opt.relative_tolerance = 0.;
        opt.solver_options.relative_tolerance = 1e-13;
        opt.solver_options.preconditioner = preconditioner;
        opt.release_full_trial_cache = cache_mode != "keep";
        opt.release_half_trial_cache_after_pair = cache_mode == "release-both";
        std::uint64_t field_witness = 14695981039346656037ULL;
        std::vector<double> errors;
        const double accepted_step = profile ? dt / 2. : dt;
        const auto observe = [&](std::size_t i, double t, const std::vector<double>& field) {
            check(i == errors.size() && t == static_cast<double>(i)*accepted_step &&
                  field.size() == nodes.size(), "wrong frame");
            double error = 0.;
            for (std::size_t j = 0; j < nodes.size(); ++j) {
                const auto& v = nodes[j];
                check(std::isfinite(field[j]), "nonfinite field");
                if (cache_profile) {
                    // Fold each IEEE-754 byte in canonical low-to-high order.
                    auto bits = std::bit_cast<std::uint64_t>(field[j]);
                    for (unsigned k = 0; k < 8; ++k, bits >>= 8U) {
                        field_witness = (field_witness ^ (bits & 255U)) * 1099511628211ULL;
                    }
                }
                error = std::max(error, std::abs(field[j] - temperature(v.x, v.y, v.z, t)));
            }
            errors.push_back(error);
        };
        std::vector<TransientHeatStepDiagnostics3D> ledgers;
        std::vector<TransientHeatStepTimings3D> timings;
        std::vector<toxal::linalg::SolverResult> linear_solvers;
        double seconds = 0.;
        if (profile) {
            TransientHeat3DOptions fixed;
            fixed.scheme = TransientHeat3DScheme::CrankNicolson;
            fixed.time_step = accepted_step;
            fixed.steps = 6;
            fixed.solver_options = opt.solver_options;
            fixed.solver_options.preconditioner = preconditioner;
            fixed.retain_step_solutions = false;
            fixed.on_step = observe;
            fixed.on_step_timings = [&](std::size_t i, const auto& item) {
                check(i == timings.size() + 1 && i <= fixed.steps, "missing or unordered timing");
                for (double stage : {item.endpoint_loads_seconds, item.material_seconds,
                                     item.operator_seconds, item.rhs_seconds,
                                     item.linear_solve_seconds, item.diagnostics_seconds}) {
                    check(std::isfinite(stage) && stage >= 0., "invalid stage duration");
                }
                const auto& cg = item.cg;
                for (double stage : {cg.setup_seconds, cg.matvec_seconds, cg.preconditioner_seconds,
                                     cg.initial_matvec.seconds, cg.direction_matvec.seconds,
                                     cg.true_residual_matvec.seconds}) {
                    check(std::isfinite(stage) && stage >= 0., "invalid CG stage duration");
                }
                check(cg.matvec_calls == cg.initial_matvec.calls + cg.direction_matvec.calls +
                          cg.true_residual_matvec.calls && cg.direction_matvec.calls > 0 &&
                          cg.true_residual_matvec.calls > 0, "invalid CG matvec counts");
                check((cg.preconditioner_calls > 0) == (cg_mode != "none") &&
                          cg.factor_builds == (cg_mode == "ic0" ? 1U : 0U),
                      "unexpected preconditioner accounting for changing material");
                timings.push_back(item);
            };
            const auto start = std::chrono::steady_clock::now();
            auto result = solve_transient_heat_3d(p, fixed);
            seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            check(result.final_time == opt.end_time && result.linear_solvers.size() == 6 &&
                  timings.size() == 6, "wrong fixed step or stage count");
            linear_solvers = std::move(result.linear_solvers);
            ledgers = std::move(result.diagnostics);
        } else {
            opt.on_step = observe;
            const auto start = std::chrono::steady_clock::now();
            auto result = solve_adaptive_heat_3d(p, opt);
            seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            check(result.accepted_steps == 3 && result.rejected_steps == 0 &&
                  result.substep_solvers.size() == 6 && result.final_time == opt.end_time,
                  "wrong adaptive step history");
            if (adaptive_profile) {
                std::size_t iterations = 0;
                double max_residual = 0.;
                for (const auto& solve : result.substep_solvers) {
                    const auto& tol = opt.solver_options;
                    check(solve.converged && std::isfinite(solve.initial_residual_norm) &&
                          std::isfinite(solve.residual_norm) && solve.residual_norm >= 0. &&
                          solve.residual_norm <= std::max(tol.absolute_tolerance,
                              tol.relative_tolerance * solve.initial_residual_norm),
                          "invalid accepted adaptive CG residual");
                    iterations += solve.iterations;
                    max_residual = std::max(max_residual, solve.residual_norm);
                }
                std::cerr << std::setprecision(17);
                for (const auto& a : result.attempts) {
                    std::cerr << "attempt," << a.start_time << ',' << a.attempted_step << ','
                              << a.normalized_error << ',' << a.accepted << '\n';
                }
                std::cerr << "accepted-cg," << iterations << ',' << max_residual << '\n';
            }
            if (cache_profile) {
                std::cerr << "cache," << result.full_step_operator_builds << ','
                          << result.half_step_operator_builds << ','
                          << result.full_step_ic0_factor_builds << ','
                          << result.half_step_ic0_factor_builds << ',' << field_witness << '\n';
            }
            ledgers = std::move(result.diagnostics);
        }
        check(ledgers.size() == (profile ? 6U : 3U) &&
              errors.size() == ledgers.size() + 1 && std::isfinite(seconds) && seconds > 0.,
              "wrong field, ledger or timing history");
        for (std::size_t i = 1; i < errors.size(); ++i) {
            const auto& d = ledgers[i-1];
            const auto t = static_cast<double>(i)*accepted_step;
            check(d.time == t, "incorrect ledger time");
            const auto midpoint = t - accepted_step/2.;
            const double independent_closure = storage(t)-storage(t-accepted_step)-
                  (d.source_energy+d.neumann_energy+d.robin_energy+d.dirichlet_energy);
            const std::array<double, 6> energy_errors{
                d.source_energy + accepted_step*midpoint/8., d.neumann_energy,
                d.robin_energy - accepted_step*(5.75 + midpoint/4.),
                d.dirichlet_energy + accepted_step*4.25,
                d.heat_content - storage(t), independent_closure};
            double max_error = 0.;
            for (double error : energy_errors) {
                check(std::isfinite(error), "nonfinite energy input or storage");
                max_error = std::max(max_error, std::abs(error));
            }
            check(std::isfinite(d.balance_residual) && std::abs(d.balance_residual) <= 1e-8, "solver balance");
            if (mode == "full") {
                check(errors[i] <= 1e-8 && max_error <= 1e-8, "independent thermal or energy check");
            }
            std::cout << std::setprecision(17) << p.diffusion.mesh.elements.size() << ',' << nodes.size()
                      << ',' << mode << ',' << t << ',' << errors[i] << ',' << max_error
                      << ',' << d.balance_residual << ',' << d.source_energy << ',' << d.neumann_energy
                      << ',' << d.robin_energy << ',' << d.dirichlet_energy << ',' << d.heat_content << '\n';
        }
        if (mode != "full") check(errors.back() > 1e-4, "wrong tensor was not detected");
        std::cerr << std::setprecision(17);
        for (std::size_t i = 0; i < timings.size(); ++i) {
            const auto& stage = timings[i];
            std::cerr << "stage," << i+1 << ',' << stage.endpoint_loads_seconds << ','
                      << stage.material_seconds << ',' << stage.operator_seconds << ','
                      << stage.rhs_seconds << ',' << stage.linear_solve_seconds << ','
                      << stage.diagnostics_seconds << '\n';
            const auto& solve = linear_solvers[i];
            const auto& cg = stage.cg;
            check(solve.converged && solve.iterations > 0 &&
                      std::isfinite(solve.initial_residual_norm) &&
                      std::isfinite(solve.residual_norm) && solve.residual_norm >= 0.,
                  "invalid CG convergence evidence");
            const auto& tol = opt.solver_options;
            check(solve.residual_norm <= std::max(tol.absolute_tolerance,
                                                  tol.relative_tolerance * solve.initial_residual_norm),
                  "certified CG residual above tolerance");
            std::cerr << "cg," << i+1 << ',' << cg_mode << ',' << solve.iterations
                      << ',' << solve.initial_residual_norm << ',' << solve.residual_norm
                      << ',' << cg.setup_seconds
                      << ',' << cg.matvec_seconds << ',' << cg.preconditioner_seconds
                      << ',' << cg.matvec_calls << ',' << cg.preconditioner_calls
                      << ',' << cg.factor_builds;
            for (const auto& sub : {cg.initial_matvec, cg.direction_matvec, cg.true_residual_matvec}) {
                std::cerr << ',' << sub.calls << ',' << sub.seconds;
            }
            std::cerr << '\n';
        }
#if defined(__linux__)
        if (cache_profile) {
            std::ifstream proc("/proc/self/status");
            std::string line;
            while (std::getline(proc, line) && !line.starts_with("VmPeak:")) {}
            check(line.starts_with("VmPeak:"), "missing peak address space");
            auto begin = line.find_first_of("0123456789");
            check(begin != std::string::npos, "invalid peak address space");
            std::cerr << "vmpeak-kib," << std::stoull(line.substr(begin)) << '\n';
        }
#endif
        std::cerr << seconds;
#if defined(__linux__)
        rusage resources{};
        check(getrusage(RUSAGE_SELF, &resources) == 0, "missing peak RSS");
        std::cerr << ',' << resources.ru_maxrss;
#endif
        std::cerr << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
