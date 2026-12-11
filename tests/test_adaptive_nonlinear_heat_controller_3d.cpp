#include "test_framework.hpp"
#include "nova/fem/adaptive_nonlinear_heat_3d.hpp"
#include "nova/io/adaptive_nonlinear_heat_checkpoint_3d.hpp"
#include "nova/io/thermal_checkpoint_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <string>

namespace {
using namespace nova::fem;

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

NOVA_TEST(adaptive_nonlinear_controller_matches_independent_uniform_heating) {
    const auto p = fixture();
    const auto law = material();
    auto state = initial(p);
    NonlinearHeatControllerOptions3D options;
    options.tolerance_kelvin = 4e-5;
    double source = 0;
    std::size_t observed_rejections = 0;
    while (const auto trial = advance_adaptive_nonlinear_heat_3d(p,law,options,state)) {
        NOVA_REQUIRE(!trial->attempts.empty());
        NOVA_REQUIRE(trial->attempts.back().status == NonlinearHeatAdaptiveStatus3D::Accepted);
        observed_rejections += trial->attempts.size()-1;
        for (auto i=trial->attempts.begin(); i!=trial->attempts.end()-1; ++i) {
            NOVA_REQUIRE(i->status == NonlinearHeatAdaptiveStatus3D::TemporalError);
        }
        const auto& [first,last] = trial->accepted_half_budgets;
        NOVA_REQUIRE(first.time < last.time && last.time == state.time);
        source += first.source_energy+last.source_energy;
        NOVA_REQUIRE(std::abs(first.balance_residual) < 1e-9 && std::abs(last.balance_residual) < 1e-9);
    }
    NOVA_REQUIRE(state.time == 1 && state.accepted_steps > 10);
    NOVA_REQUIRE(state.rejected_steps == observed_rejections && observed_rejections > 0);
    // Continuous H change is 8 J and T=302 K. Backward quadrature is
    // first order, so compare to independent targets with finite tolerance.
    for (const auto t : state.temperature) NOVA_REQUIRE_NEAR(t,302.,0.02);
    NOVA_REQUIRE_NEAR(source,8.,0.08);
}

NOVA_TEST(adaptive_nonlinear_controller_replays_verified_checkpoint_exactly) {
    const auto p=fixture();
    const auto law=material();
    auto original=initial(p);
    NonlinearHeatControllerOptions3D opts;
    opts.end_time=.31;
    opts.tolerance_kelvin=1e-3;
    for (int i=0;i<3;++i) {
        NOVA_REQUIRE(advance_adaptive_nonlinear_heat_3d(p,law,opts,original).has_value());
    }
    std::stringstream checkpoint;
    nova::io::write_adaptive_nonlinear_heat_checkpoint_3d(checkpoint,p.diffusion.mesh,original,42);
    auto restored=nova::io::read_adaptive_nonlinear_heat_checkpoint_3d(checkpoint,p.diffusion.mesh,42);
    NOVA_REQUIRE(same(original,restored));
    for (;;) {
        const auto a=advance_adaptive_nonlinear_heat_3d(p,law,opts,original);
        const auto b=advance_adaptive_nonlinear_heat_3d(p,law,opts,restored);
        NOVA_REQUIRE(same(original,restored));
        NOVA_REQUIRE(a.has_value()==b.has_value());
        if (!a) break;
        NOVA_REQUIRE(a->attempts.size()==b->attempts.size());
        for (std::size_t i=0;i<a->attempts.size();++i) {
            NOVA_REQUIRE(a->attempts[i].width==b->attempts[i].width);
            NOVA_REQUIRE(a->attempts[i].status==b->attempts[i].status);
            NOVA_REQUIRE(a->attempts[i].estimated_error_kelvin==b->attempts[i].estimated_error_kelvin);
        }
        for (std::size_t i=0;i<2;++i) {
            const auto& x=a->accepted_half_budgets[i];
            const auto& y=b->accepted_half_budgets[i];
            NOVA_REQUIRE(x.time==y.time && x.heat_content==y.heat_content && x.source_energy==y.source_energy);
            NOVA_REQUIRE(x.neumann_energy==y.neumann_energy && x.robin_energy==y.robin_energy &&
                         x.dirichlet_energy==y.dirichlet_energy && x.balance_residual==y.balance_residual);
        }
    }
    NOVA_REQUIRE(restored.time==opts.end_time);
}

NOVA_TEST(adaptive_nonlinear_controller_rolls_back_exhausted_or_invalid_trials) {
    const auto p=fixture();
    const auto law=material();
    const auto before=initial(p);
    auto state=before;
    NonlinearHeatControllerOptions3D opt;
    opt.max_attempts=1;
    NOVA_REQUIRE(fails<std::runtime_error>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    NOVA_REQUIRE(same(state,before));
    opt.max_attempts=100;
    opt.min_step=opt.max_step=0.2;
    NOVA_REQUIRE(fails<std::runtime_error>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    NOVA_REQUIRE(same(state,before));
    opt.min_step=0.01;
    opt.tolerance_kelvin=std::numeric_limits<double>::infinity();
    NOVA_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(advance_adaptive_nonlinear_heat_3d(p,law,opt,state));}));
    NOVA_REQUIRE(same(state,before));
}

NOVA_TEST(adaptive_nonlinear_controller_clips_final_width_below_minimum) {
    const auto p=fixture();
    const auto law=material();
    auto state=initial(p);
    NonlinearHeatControllerOptions3D opts;
    opts.end_time=.01;
    opts.min_step=.1;
    opts.tolerance_kelvin=.01;
    const auto run=advance_adaptive_nonlinear_heat_3d(p,law,opts,state);
    NOVA_REQUIRE(run.has_value() && run->attempts.size()==1);
    NOVA_REQUIRE(run->attempts[0].width==opts.end_time && state.time==opts.end_time);
    NOVA_REQUIRE(!advance_adaptive_nonlinear_heat_3d(p,law,opts,state).has_value());
}

NOVA_TEST(adaptive_nonlinear_checkpoint_rejects_wrong_case_mesh_and_split_native_state) {
    const auto p=fixture();
    const auto law=material();
    auto state=initial(p);
    NonlinearHeatControllerOptions3D options;
    NOVA_REQUIRE(advance_adaptive_nonlinear_heat_3d(p,law,options,state).has_value());
    using nova::io::read_adaptive_nonlinear_heat_checkpoint_3d;
    std::ostringstream out;
    nova::io::write_adaptive_nonlinear_heat_checkpoint_3d(out,p.diffusion.mesh,state,42);
    const auto saved=out.str();
    auto mesh=p.diffusion.mesh;
    mesh.nodes[0].x=0.02;
    {
        std::istringstream data(saved);
        NOVA_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,mesh,42));}));
    }
    {
        std::istringstream data(saved);
        NOVA_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,43));}));
    }
    std::ostringstream different_native;
    auto changed=state.temperature;
    changed[0]+=0.1;
    nova::io::write_checksummed_transient_heat_checkpoint_3d(different_native,p.diffusion.mesh,state.time,changed);
    // The replacement is a valid native v2 field with its own correct CRC.
    // The outer controller envelope must reject the mix across records.
    const auto newline=saved.find('\n')+1;
    for (auto bytes : {saved.substr(0,newline)+different_native.str(), saved.substr(0,saved.size()-19),
                       std::string(300,'x')+"\n"+saved.substr(newline)}) {
        std::istringstream data(bytes);
        NOVA_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,42));}));
    }
    // Change a syntactically valid controller width, leave both CRCs unchanged.
    auto header=saved;
    const auto width=header.find(' ',header.find(" 42 ")+4);
    header.replace(header.find(" 42 ")+4, width-(header.find(" 42 ")+4),"0.2");
    std::istringstream data(header);
    NOVA_REQUIRE(fails<std::invalid_argument>([&]{static_cast<void>(read_adaptive_nonlinear_heat_checkpoint_3d(data,p.diffusion.mesh,42));}));
}

NOVA_TEST(adaptive_nonlinear_controller_reports_optional_physical_half_step_audits) {
    const auto p=fixture();
    const auto law=material();
    auto baseline=initial(p);
    auto audited=baseline;
    NonlinearHeatControllerOptions3D opts;
    opts.tolerance_kelvin=1e-4;
    const auto a=advance_adaptive_nonlinear_heat_3d(p,law,opts,baseline);
    opts.step_options.max_abs_physical_balance_joules=1e-8;
    const auto b=advance_adaptive_nonlinear_heat_3d(p,law,opts,audited);
    NOVA_REQUIRE(a && b && same(baseline,audited));
    for (std::size_t i=0;i<2;++i) {
        NOVA_REQUIRE(!a->accepted_half_storage_audits[i] && b->accepted_half_storage_audits[i]);
        const auto& audit=*b->accepted_half_storage_audits[i];
        const auto& ledger=b->accepted_half_budgets[i];
        NOVA_REQUIRE_NEAR(audit.enthalpy_change_joules,ledger.source_energy,1e-9);
        NOVA_REQUIRE(std::abs(audit.balance_residual_joules)<1e-9);
    }
    const auto unchanged=initial(p);
    auto rejected=unchanged;
    opts.step_options.max_abs_physical_balance_joules=-1.;
    NOVA_REQUIRE(fails<std::invalid_argument>([&]{
        (void)advance_adaptive_nonlinear_heat_3d(p,law,opts,rejected);
    }));
    NOVA_REQUIRE(same(rejected,unchanged));
}

NOVA_TEST(adaptive_nonlinear_controller_integrates_positive_interior_capacity) {
    const auto p=fixture();
    auto state=initial(p);
    auto opts=NonlinearHeatControllerOptions3D{};
    opts.tolerance_kelvin=1e-3;
    opts.step_options.integrate_enthalpy_capacity=true;
    opts.step_options.max_abs_physical_balance_joules=1e-8;
    const auto result=advance_adaptive_nonlinear_heat_3d(p,material(),opts,state);
    NOVA_REQUIRE(result && state.time>0.);
    for (std::size_t i=0;i<2;++i) {
        const auto& audit=result->accepted_half_storage_audits[i];
        NOVA_REQUIRE(audit && std::abs(audit->balance_residual_joules)<1e-9);
    }
    // Give the same entry point a constitutive law that turns invalid at an
    // interior temperature but is positive at the old field.
    auto trial=initial(p);
    const auto accepted=trial;
    auto bad=material();
    bad.enthalpy_secant=[](double a,double b){return b>a+1e-6 ? -1. : 4.;};
    NOVA_REQUIRE(fails<std::invalid_argument>([&]{
        (void)advance_adaptive_nonlinear_heat_3d(p,bad,opts,trial);
    }));
    NOVA_REQUIRE(same(accepted,trial));
}
