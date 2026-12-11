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
constexpr double horizon = 1.;
struct Frame { double time{}, min{}, max{}; };
double source(double t) { return 3.*t*t; }
double exact(double t) { return 2.+t*t*t; }
double integrate(double a,double b,bool cn) {
    return (b-a)*(cn ? (source(a)+source(b))/2. : source(b));
}
void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

double run(unsigned n,unsigned fixed_steps,bool cn,bool profile,
           toxal::linalg::PreconditionerType preconditioner,bool release_cache,bool release_both) {
    auto box = make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n);
    TransientHeat3DProblem problem;
    problem.diffusion.mesh = std::move(box.mesh);
    const auto nodes = problem.diffusion.mesh.nodes.size();
    const auto cells = problem.diffusion.mesh.elements.size();
    problem.diffusion.cell_diffusivity.assign(cells,.05);
    problem.volumetric_capacity = [](double,double,double) { return 1.; };
    problem.time_dependent_source = [](double,double,double,double t) { return source(t); };
    problem.initial_temperature.assign(nodes,exact(0.));

    AdaptiveHeat3DOptions opt;
    opt.scheme = cn ? TransientHeat3DScheme::CrankNicolson : TransientHeat3DScheme::BackwardEuler;
    opt.end_time = horizon;
    opt.max_step = opt.initial_step = fixed_steps ? horizon/static_cast<double>(fixed_steps) : horizon;
    opt.absolute_tolerance = fixed_steps ? 10. : (cn ? .002 : .015);
    opt.relative_tolerance = 0.;
    opt.solver_options.relative_tolerance = 1e-13;
    opt.solver_options.preconditioner = preconditioner;
    opt.release_full_trial_cache = release_cache;
    opt.release_half_trial_cache_after_pair = release_both;
    std::vector<Frame> frames;
    opt.on_step = [&](std::size_t i,double t,const auto& field) {
        check(i == frames.size() && field.size() == nodes, "wrong publication shape");
        check(std::all_of(field.begin(),field.end(),[](double x){return std::isfinite(x);}),
              "nonfinite temperature");
        const auto mm = std::minmax_element(field.begin(),field.end());
        frames.push_back({t,*mm.first,*mm.second});
    };

    const auto start = std::chrono::steady_clock::now();
    const auto result = solve_adaptive_heat_3d(problem,opt);
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(result.final_time == horizon && frames.size() == result.accepted_steps+1 &&
          frames.front().time == 0. && frames.back().time == horizon &&
          result.diagnostics.size() == result.accepted_steps &&
          result.substep_solvers.size() == 2*result.accepted_steps, "wrong accepted history");
    check(fixed_steps ? result.rejected_steps == 0 && result.accepted_steps == fixed_steps :
          result.rejected_steps > 0 && !result.attempts.empty() &&
          !result.attempts.front().accepted, "wrong rejection behavior");
    double accumulated=exact(0.), max_field_gap=0., max_closure=0., max_estimator_gap=0.;
    std::size_t accepted=0, rejected=0;
    for (const auto& attempt:result.attempts) {
        const double a=attempt.start_time, b=a+attempt.attempted_step;
        check(a == frames[accepted].time && b > a, "trial moved an unaccepted frame");
        const double m=a+(b-a)/2.;
        const double split=integrate(a,m,cn)+integrate(m,b,cn);
        // Exact scalar check of the normalized Richardson local estimator.
        const double norm=std::abs(split-integrate(a,b,cn))/((cn ? 3. : 1.)*opt.absolute_tolerance);
        max_estimator_gap=std::max(max_estimator_gap,std::abs(norm-attempt.normalized_error));
        check(std::isfinite(attempt.normalized_error) &&
              std::abs(norm-attempt.normalized_error) <= 2e-7 &&
              attempt.accepted == (norm <= 1.), "incorrect Richardson estimator or decision");
        if (!attempt.accepted) {
            ++rejected;
            continue;
        }
        const auto& budget=result.diagnostics.at(accepted);
        const auto& frame=frames.at(++accepted);
        check(frame.time == b && budget.time == b, "trial and ledger disagree about time");
        accumulated+=split;
        max_field_gap=std::max({max_field_gap,std::abs(frame.min-accumulated),std::abs(frame.max-accumulated)});
        max_closure=std::max(max_closure,std::abs(budget.balance_residual));
        check(std::abs(budget.heat_content-accumulated) <= 1e-8 &&
              std::abs(budget.source_energy-split) <= 1e-8 &&
              std::abs(budget.balance_residual) <= 1e-8 && budget.neumann_energy == 0. &&
              budget.robin_energy == 0. && budget.dirichlet_energy == 0., "independent heat ledger failed");
    }
    check(accepted == result.accepted_steps && rejected == result.rejected_steps &&
          max_field_gap <= 1e-8, "independent field or accepted step counts failed");
    if (profile) {
        std::size_t iterations = 0;
        double worst_residual = 0.;
        for (const auto& solve : result.substep_solvers) {
            const auto& tol = opt.solver_options;
            check(solve.converged && std::isfinite(solve.initial_residual_norm) &&
                  std::isfinite(solve.residual_norm) && solve.residual_norm >= 0. &&
                  solve.residual_norm <= std::max(tol.absolute_tolerance,
                                                  tol.relative_tolerance * solve.initial_residual_norm),
                  "invalid accepted adaptive CG residual");
            iterations += solve.iterations;
            worst_residual = std::max(worst_residual, solve.residual_norm);
        }
        std::cerr << std::setprecision(17);
        for (const auto& a : result.attempts) {
            std::cerr << "attempt," << a.start_time << ',' << a.attempted_step << ','
                      << a.normalized_error << ',' << a.accepted << '\n';
        }
        std::cerr << "accepted-cg," << iterations << ',' << worst_residual << '\n';
    }
    const double bias=(frames.back().min+frames.back().max)/2.-exact(horizon);
    check(bias > 0., "expected positive temporal quadrature bias");
    if (fixed_steps) {
        const double h=horizon/(2.*fixed_steps);
        const double expected=.5*h*h+(cn ? 0. : 1.5*h);
        check(std::abs(expected-bias) <= 1e-8, "closed-form global error mismatch");
    }
    std::cout<<std::setprecision(17)<<(cn?"CN":"BE")<<','<<n<<','<<cells<<','<<nodes<<','
             <<fixed_steps<<','<<accepted<<','<<rejected<<','<<bias<<','<<max_field_gap<<','
             <<max_estimator_gap<<','<<max_closure<<'\n';
    std::cerr<<std::setprecision(17)<<(cn?"CN":"BE")<<','<<n<<','<<fixed_steps<<','<<elapsed;
#if defined(__linux__)
    rusage resources{};
    check(getrusage(RUSAGE_SELF,&resources)==0,"missing RSS");
    std::cerr<<','<<resources.ru_maxrss;
#endif
    std::cerr<<'\n';
    return bias;
}
}

int main(int argc,char** argv) {
    try {
        check(argc>=2 && argc<=4,"usage: PROBE cn|be|cn-large|be-large [none|ic0 [release|release-both]]");
        const bool profile = argc>=3;
        const bool release_cache = argc==4;
        const bool release_both = release_cache && std::string_view(argv[3])=="release-both";
        check(!release_cache || std::string_view(argv[3])=="release" || release_both,"unknown cache policy");
        const std::string_view pc = profile ? argv[2] : "none";
        check(pc=="none" || pc=="ic0","unknown preconditioner");
        using toxal::linalg::PreconditionerType;
        const auto preconditioner = pc=="ic0" ? PreconditionerType::IncompleteCholesky0 :
                                                  PreconditionerType::None;
        const std::string_view mode=argv[1];
        check(mode=="cn"||mode=="be"||mode=="cn-large"||mode=="be-large","unknown test");
        const bool cn=mode=="cn"||mode=="cn-large";
        if (mode=="cn-large"||mode=="be-large") {
            run(32,0,cn,profile,preconditioner,release_cache,release_both);
        } else {
            std::array<double,4> errors{};
            for (unsigned i=0;i<4;++i) errors[i]=run(4,2U<<i,cn,profile,preconditioner,release_cache,release_both);
            for (unsigned i=1;i<4;++i) {
                const double rate=std::log2(errors[i-1]/errors[i]);
                check(cn ? std::abs(rate-2.) < .001 : rate > .99 && rate < 1.07,
                      "wrong observed temporal convergence rate");
            }
            run(4,0,cn,profile,preconditioner,release_cache,release_both);
        }
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
