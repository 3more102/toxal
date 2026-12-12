#include "test_framework.hpp"
#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include "toxal/io/adaptive_nonlinear_heat_checkpoint_3d.hpp"
#include "toxal/io/thermal_checkpoint_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <string>

namespace {
using namespace toxal::fem;

TransientHeat3DProblem fixture() {
    TransientHeat3DProblem p;
    p.diffusion.mesh = make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
    // The driver must use state rather than the template's initial field.
    p.initial_temperature.assign(p.diffusion.mesh.nodes.size(), 1.);
    p.time_dependent_source = [](double,double,double,double t){return 16*t;};
    return p;
}
NonlinearHeatMaterial3D material() {
    return {[](double){return SymmetricTensor3D{2,2,2,0,0,0};}, [](double,double){return 4.;}};
}
NonlinearHeatControllerState3D initial(const TransientHeat3DProblem& p) {
    return {0.,0.2,std::vector<double>(p.diffusion.mesh.nodes.size(),300.),0,0};
}
bool same(const NonlinearHeatControllerState3D& a, const NonlinearHeatControllerState3D& b) {
    return a.time==b.time && a.next_step==b.next_step && a.temperature==b.temperature &&
           a.accepted_steps==b.accepted_steps && a.rejected_steps==b.rejected_steps;
}
template<class Error, class F>
bool fails(F operation) {
    try { operation(); } catch (const Error&) {return true;}
    return false;
}
}

TOXAL_TEST(adaptive_nonlinear_controller_matches_independent_uniform_heating) {
    const auto p = fixture();
    const auto law = material();
    auto state = initial(p);
    NonlinearHeatControllerOptions3D options;
    options.tolerance_kelvin = 4e-5;
    double source = 0;
    std::size_t observed_rejections = 0;
    while (const auto trial = advance_adaptive_nonlinear_heat_3d(p,law,options,state)) {
        TOXAL_REQUIRE(!trial->attempts.empty());
        TOXAL_REQUIRE(trial->attempts.back().status == NonlinearHeatAdaptiveStatus3D::Accepted);
        observed_rejections += trial->attempts.size()-1;
        for (auto i=trial->attempts.begin(); i!=trial->attempts.end()-1; ++i) {
            TOXAL_REQUIRE(i->status == NonlinearHeatAdaptiveStatus3D::TemporalError);
        }
        const auto& [first,last] = trial->accepted_half_budgets;
        TOXAL_REQUIRE(first.time < last.time && last.time == state.time);
        source += first.source_energy+last.source_energy;
        TOXAL_REQUIRE(std::abs(first.balance_residual) < 1e-9 && std::abs(last.balance_residual) < 1e-9);
    }
    TOXAL_REQUIRE(state.time == 1 && state.accepted_steps > 10);
    TOXAL_REQUIRE(state.rejected_steps == observed_rejections && observed_rejections > 0);
    // Continuous H change is 8 J and T=302 K. Backward quadrature is
    // first order, so compare to independent targets with finite tolerance.
    for (const auto t : state.temperature) TOXAL_REQUIRE_NEAR(t,302.,0.02);
    TOXAL_REQUIRE_NEAR(source,8.,0.08);
}

TOXAL_TEST(adaptive_nonlinear_controller_replays_verified_checkpoint_exactly) {
    const auto p=fixture();
    const auto law=material();
    auto original=initial(p);
    NonlinearHeatControllerOptions3D opts;
    opts.end_time=.31;
    opts.tolerance_kelvin=1e-3;
    for (int i=0;i<3;++i) {
        TOXAL_REQUIRE(advance_adaptive_nonlinear_heat_3d(p,law,opts,original).has_value());
    }
    std::stringstream checkpoint;
    toxal::io::write_adaptive_nonlinear_heat_checkpoint_3d(checkpoint,p.diffusion.mesh,original,42);
    auto restored=toxal::io::read_adaptive_nonlinear_heat_checkpoint_3d(checkpoint,p.diffusion.mesh,42);
    TOXAL_REQUIRE(same(original,restored));
    auto old=checkpoint.str();
    const auto nested=old.find("TOXAL_THERMAL_CHECKPOINT_3D");
    TOXAL_REQUIRE(nested!=std::string::npos && old.starts_with("TOXAL_ADAPTIVE_NONLINEAR_HEAT_3D"));
    old.replace(nested,5,"\x4e\x4f\x56\x41");
    old.replace(0,5,"\x4e\x4f\x56\x41");
    std::istringstream legacy(old);
    TOXAL_REQUIRE(same(original,toxal::io::read_adaptive_nonlinear_heat_checkpoint_3d(
        legacy,p.diffusion.mesh,42)));
    for (;;) {
        const auto a=advance_adaptive_nonlinear_heat_3d(p,law,opts,original);
        const auto b=advance_adaptive_nonlinear_heat_3d(p,law,opts,restored);
        TOXAL_REQUIRE(same(original,restored));
        TOXAL_REQUIRE(a.has_value()==b.has_value());
        if (!a) break;
        TOXAL_REQUIRE(a->attempts.size()==b->attempts.size());
        for (std::size_t i=0;i<a->attempts.size();++i) {
            TOXAL_REQUIRE(a->attempts[i].width==b->attempts[i].width);
            TOXAL_REQUIRE(a->attempts[i].status==b->attempts[i].status);
            TOXAL_REQUIRE(a->attempts[i].estimated_error_kelvin==b->attempts[i].estimated_error_kelvin);
        }
        for (std::size_t i=0;i<2;++i) {
            const auto& x=a->accepted_half_budgets[i];
            const auto& y=b->accepted_half_budgets[i];
            TOXAL_REQUIRE(x.time==y.time && x.heat_content==y.heat_content && x.source_energy==y.source_energy);
            TOXAL_REQUIRE(x.neumann_energy==y.neumann_energy && x.robin_energy==y.robin_energy &&
                         x.dirichlet_energy==y.dirichlet_energy && x.balance_residual==y.balance_residual);
        }
    }
    TOXAL_REQUIRE(restored.time==opts.end_time);
}

TOXAL_TEST(adaptive_nonlinear_controller_rolls_back_exhausted_or_invalid_trials) {
    const auto p=fixture();
    const auto law=material();
    const auto before=initial(p);
    auto state=before;
    NonlinearHeatControllerOptions3D opt;
    opt.max_attempts=1;
    TOXAL_REQUIRE(fails<std::runtime_error>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    TOXAL_REQUIRE(same(state,before));
    opt.max_attempts=100;
    opt.min_step=opt.max_step=0.2;
    TOXAL_REQUIRE(fails<std::runtime_error>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    TOXAL_REQUIRE(same(state,before));
    opt.min_step=0.01;
    opt.tolerance_kelvin=std::numeric_limits<double>::infinity();
    TOXAL_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    TOXAL_REQUIRE(same(state,before));
}

TOXAL_TEST(adaptive_nonlinear_controller_clips_final_width_below_minimum) {
    const auto p=fixture();
    const auto law=material();
    auto state=initial(p);
    NonlinearHeatControllerOptions3D opts;
    opts.end_time=.01;
    opts.min_step=.1;
    opts.tolerance_kelvin=.01;
    const auto run=advance_adaptive_nonlinear_heat_3d(p,law,opts,state);
    TOXAL_REQUIRE(run.has_value() && run->attempts.size()==1);
    TOXAL_REQUIRE(run->attempts[0].width==opts.end_time && state.time==opts.end_time);
    TOXAL_REQUIRE(!advance_adaptive_nonlinear_heat_3d(p,law,opts,state).has_value());
}

TOXAL_TEST(adaptive_nonlinear_checkpoint_rejects_wrong_case_mesh_and_split_native_state) {
    const auto p=fixture();
    const auto law=material();
    auto state=initial(p);
    NonlinearHeatControllerOptions3D options;
    TOXAL_REQUIRE(advance_adaptive_nonlinear_heat_3d(p,law,options,state).has_value());
    using toxal::io::read_adaptive_nonlinear_heat_checkpoint_3d;
    std::ostringstream out;
    toxal::io::write_adaptive_nonlinear_heat_checkpoint_3d(out,p.diffusion.mesh,state,42);
    const auto saved=out.str();
    auto mesh=p.diffusion.mesh;
    mesh.nodes[0].x=0.02;
    {
        std::istringstream data(saved);
        TOXAL_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,mesh,42));}));
    }
    {
        std::istringstream data(saved);
        TOXAL_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,43));}));
    }
    std::ostringstream different_native;
    auto changed=state.temperature;
    changed[0]+=0.1;
    toxal::io::write_checksummed_transient_heat_checkpoint_3d(different_native,p.diffusion.mesh,state.time,changed);
    // The replacement is a valid native v2 field with its own correct CRC.
    // The outer controller envelope must reject the mix across records.
    const auto newline=saved.find('\n')+1;
    for (auto bytes : {saved.substr(0,newline)+different_native.str(), saved.substr(0,saved.size()-19),
                       std::string(300,'x')+"\n"+saved.substr(newline)}) {
        std::istringstream data(bytes);
        TOXAL_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,42));}));
    }
    // Change a syntactically valid controller width, leave both CRCs unchanged.
    auto header=saved;
    const auto width=header.find(' ',header.find(" 42 ")+4);
    header.replace(header.find(" 42 ")+4, width-(header.find(" 42 ")+4),"0.2");
    std::istringstream data(header);
    TOXAL_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,42));}));
}

TOXAL_TEST(adaptive_nonlinear_controller_reports_optional_physical_half_step_audits) {
    const auto p=fixture();
    const auto law=material();
    auto baseline=initial(p);
    auto audited=baseline;
    NonlinearHeatControllerOptions3D opts;
    opts.tolerance_kelvin=1e-4;
    const auto a=advance_adaptive_nonlinear_heat_3d(p,law,opts,baseline);
    opts.step_options.max_abs_physical_balance_joules=1e-8;
    const auto b=advance_adaptive_nonlinear_heat_3d(p,law,opts,audited);
    TOXAL_REQUIRE(a && b && same(baseline,audited));
    for (std::size_t i=0;i<2;++i) {
        TOXAL_REQUIRE(!a->accepted_half_storage_audits[i] && b->accepted_half_storage_audits[i]);
        const auto& audit=*b->accepted_half_storage_audits[i];
        const auto& ledger=b->accepted_half_budgets[i];
        TOXAL_REQUIRE_NEAR(audit.enthalpy_change_joules,ledger.source_energy,1e-9);
        TOXAL_REQUIRE(std::abs(audit.balance_residual_joules)<1e-9);
    }
    const auto unchanged=initial(p);
    auto rejected=unchanged;
    opts.step_options.max_abs_physical_balance_joules=-1.;
    TOXAL_REQUIRE(fails<std::invalid_argument>([&]{
        (void)advance_adaptive_nonlinear_heat_3d(p,law,opts,rejected);
    }));
    TOXAL_REQUIRE(same(rejected,unchanged));
}

TOXAL_TEST(adaptive_nonlinear_controller_integrates_positive_interior_capacity) {
    const auto p=fixture();
    auto state=initial(p);
    auto opts=NonlinearHeatControllerOptions3D{};
    opts.tolerance_kelvin=1e-3;
    opts.step_options.integrate_enthalpy_capacity=true;
    opts.step_options.max_abs_physical_balance_joules=1e-8;
    const auto result=advance_adaptive_nonlinear_heat_3d(p,material(),opts,state);
    TOXAL_REQUIRE(result && state.time>0.);
    for (std::size_t i=0;i<2;++i) {
        const auto& audit=result->accepted_half_storage_audits[i];
        TOXAL_REQUIRE(audit && std::abs(audit->balance_residual_joules)<1e-9);
    }
    // Give the same entry point a constitutive law that turns invalid at an
    // interior temperature but is positive at the old field.
    auto trial=initial(p);
    const auto accepted=trial;
    auto bad=material();
    bad.enthalpy_secant=[](double a,double b){return b>a+1e-6 ? -1. : 4.;};
    TOXAL_REQUIRE(fails<std::invalid_argument>([&]{
        (void)advance_adaptive_nonlinear_heat_3d(p,bad,opts,trial);
    }));
    TOXAL_REQUIRE(same(accepted,trial));
}

TOXAL_TEST(adaptive_nonlinear_controller_reuses_problem_with_distinct_half_step_fields) {
    auto p = fixture();
    // Invalid as a public single-step starting field, but never used by
    // the controller. The second half must instead use the first result.
    p.initial_temperature.assign(1, -42.);
    auto state = initial(p);
    state.time = .25;
    state.next_step = .125;
    NonlinearHeatControllerOptions3D opts;
    opts.end_time = .375;
    opts.tolerance_kelvin = .1;
    opts.step_options.integrate_enthalpy_capacity = true;
    opts.step_options.max_abs_physical_balance_joules = 1e-8;
    const auto law = material();
    auto reference = p;
    reference.initial_temperature = state.temperature;
    auto half = opts.step_options;
    half.start_time = state.time;
    half.time_step = .0625;
    const auto first = solve_nonlinear_heat_step_3d(reference, law, half);
    TOXAL_REQUIRE(first.converged && first.temperature != state.temperature);
    reference.initial_temperature = first.temperature;
    half.start_time = first.time;
    const auto second = solve_nonlinear_heat_step_3d(reference, law, half);
    TOXAL_REQUIRE(second.converged && second.temperature != first.temperature);
    const auto actual = advance_adaptive_nonlinear_heat_3d(p, law, opts, state);
    TOXAL_REQUIRE(actual && actual->attempts.size() == 1);
    TOXAL_REQUIRE(state.time == opts.end_time && state.temperature == second.temperature);
    TOXAL_REQUIRE((p.initial_temperature == std::vector<double>{-42.}));
    const std::array expected{&first, &second};
    for (std::size_t i=0; i<expected.size(); ++i) {
        TOXAL_REQUIRE(expected[i]->frozen_diagnostics && expected[i]->physical_storage_audit &&
                      actual->accepted_half_storage_audits[i]);
        const auto& e = *expected[i]->frozen_diagnostics;
        const auto& a = actual->accepted_half_budgets[i];
        TOXAL_REQUIRE(a.time == e.time && a.source_energy == e.source_energy &&
                      a.heat_content == e.heat_content && a.balance_residual == e.balance_residual);
        TOXAL_REQUIRE(actual->accepted_half_storage_audits[i]->enthalpy_change_joules ==
                      expected[i]->physical_storage_audit->enthalpy_change_joules);
    }
}

TOXAL_TEST(adaptive_nonlinear_trial_compares_same_representable_elapsed_time) {
    auto p = fixture();
    p.initial_temperature.assign(p.diffusion.mesh.nodes.size(), 300.);
    p.time_dependent_source = [](double, double, double, double) { return 16.; };
    NonlinearHeatStep3DOptions options;
    options.start_time = std::ldexp(1., 53); // Here adjacent doubles are 2 s apart.
    options.time_step = 4.75; // The computed endpoint is only 4 s later.
    options.integrate_enthalpy_capacity = true;
    options.max_abs_physical_balance_joules = 1e-8;
    const auto trial = try_adaptive_nonlinear_heat_step_3d(p, material(), 0.1, options);
    TOXAL_REQUIRE(trial.status == NonlinearHeatAdaptiveStatus3D::Accepted);
    TOXAL_REQUIRE(trial.time == options.start_time + 4.);
    TOXAL_REQUIRE(trial.first_half && trial.second_half && trial.estimated_error_kelvin);
    TOXAL_REQUIRE(*trial.estimated_error_kelvin < 1e-8);
    TOXAL_REQUIRE(trial.first_half->time == options.start_time + 2.);
    TOXAL_REQUIRE(trial.second_half->time == options.start_time + 4.);
    for (const auto t : trial.second_half->temperature) TOXAL_REQUIRE_NEAR(t, 316., 1e-8);
    for (const auto* half : {&*trial.first_half, &*trial.second_half}) {
        TOXAL_REQUIRE(half->frozen_diagnostics);
        TOXAL_REQUIRE_NEAR(half->frozen_diagnostics->source_energy, 32., 1e-8);
        TOXAL_REQUIRE_NEAR(half->frozen_diagnostics->balance_residual, 0., 1e-8);
    }
}
