#include "test_framework.hpp"
#include "toxal/physics/electrical_terminal_power_3d.hpp"
#include "toxal/physics/nonlinear_electrothermal_3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace {
using namespace toxal::fem;
using namespace toxal::physics;
struct Bar { ScalarDiffusion3DProblem p; std::vector<int> tags; };
auto constant(double v) { return [v](double,double,double){ return v; }; }

Bar electrodes(std::size_t ny) {
    Bar out;
    const auto box=make_box_mesh_3d(0,1,0,1,0,1,2,ny,2);
    out.p.mesh=box.mesh;
    for (const auto& face:box.boundary_faces) {
        const auto at=[&](double end) {
            return std::all_of(face.begin(),face.end(),[&](auto i){return box.mesh.nodes[i].x==end;});
        };
        if (at(0)) {out.tags.push_back(1);out.p.dirichlet_faces.push_back({face,constant(0)});}
        if (at(1)) {out.tags.push_back(2);out.p.dirichlet_faces.push_back({face,constant(2)});}
    }
    return out;
}
template<class F> bool fails(F action) {
    try {action();} catch (const std::invalid_argument&) {return true;}
    return false;
}
}

TOXAL_TEST(dc_terminal_power_matches_analytical_bar_and_respects_current_signs) {
    auto bar=electrodes(2);
    bar.p.diffusivity=constant(3);
    const auto result=solve_dc_joule_heating_3d(bar.p);
    const auto audit=audit_dc_terminal_power_3d(bar.p,bar.tags,result);
    TOXAL_REQUIRE(audit.terminals.size()==2);
    TOXAL_REQUIRE(audit.terminals[0].terminal_tag==1 && audit.terminals[1].terminal_tag==2);
    TOXAL_REQUIRE_NEAR(audit.terminals[0].outward_current_amperes,6.,1e-8);
    TOXAL_REQUIRE_NEAR(audit.terminals[1].outward_current_amperes,-6.,1e-8);
    TOXAL_REQUIRE_NEAR(audit.total_outward_current_amperes,0.,1e-8);
    TOXAL_REQUIRE_NEAR(audit.total_input_power_watts,12.,1e-8);
    TOXAL_REQUIRE_NEAR(audit.terminal_minus_joule_watts,0.,1e-8);
}

TOXAL_TEST(dc_terminal_power_rejects_mixed_tags_and_disallowed_inputs) {
    auto bar=electrodes(2);
    bar.p.diffusivity=constant(3);
    const auto solved=solve_dc_joule_heating_3d(bar.p);
    auto wrong=bar.tags;
    std::fill(wrong.begin(),wrong.end(),1);
    TOXAL_REQUIRE(fails([&]{static_cast<void>(audit_dc_terminal_power_3d(bar.p,wrong,solved));}));
    wrong=bar.tags; wrong[0]=0;
    TOXAL_REQUIRE(fails([&]{static_cast<void>(audit_dc_terminal_power_3d(bar.p,wrong,solved));}));
    auto inconsistent=solved;
    const auto v=bar.p.dirichlet_faces.front().face.front();
    inconsistent.electrical_solution.values[v]+=0.25;
    TOXAL_REQUIRE(fails([&]{static_cast<void>(audit_dc_terminal_power_3d(bar.p,bar.tags,inconsistent));}));
    bar.p.source=constant(1);
    TOXAL_REQUIRE(fails([&]{static_cast<void>(audit_dc_terminal_power_3d(bar.p,bar.tags,solved));}));
}

TOXAL_TEST(dc_terminal_power_checks_two_way_feedback_against_analytical_reference) {
    const auto bar=electrodes(12);
    NonlinearElectrothermal3DProblem problem;
    problem.base.electrical=bar.p;
    problem.base.electrical.cell_diffusivity.assign(bar.p.mesh.elements.size(),3.);
    problem.base.thermal.mesh=bar.p.mesh;
    problem.base.thermal.diffusivity=constant(2);
    problem.conductivity_scale=[](double t){return 1+0.2*(t-300);};
    for (std::size_t i=0;i<bar.p.mesh.nodes.size();++i) {
        const double y=bar.p.mesh.nodes[i].y;
        if (y==0 || y==1) problem.base.thermal.dirichlet_constraints.push_back({i,300.});
    }
    NonlinearElectrothermal3DOptions options;
    options.absolute_tolerance_kelvin=2e-9;
    options.relative_tolerance=0.;
    options.max_iterations=60;
    toxal::linalg::SolverOptions linear;
    linear.relative_tolerance=1e-13;
    const auto solved=solve_nonlinear_electrothermal_3d(problem,options,linear,linear);
    TOXAL_REQUIRE(solved.converged);
    const double beta=std::sqrt(1.2);
    const double exact_power=12.*2.*std::tan(beta/2)/beta;
    double t_error=0;
    for (std::size_t i=0;i<bar.p.mesh.nodes.size();++i) {
        const double y=bar.p.mesh.nodes[i].y;
        const double exact=300.+(std::cos(beta*(y-.5))/std::cos(beta/2)-1.)/0.2;
        t_error=std::max(t_error,std::abs(solved.fields.thermal_solution.values[i]-exact));
    }
    auto used=problem.base.electrical;
    for (std::size_t i=0;i<used.mesh.elements.size();++i) {
        long double mean=0;
        for (const auto node:used.mesh.elements[i]) mean+=solved.last_temperature_iterate[node];
        used.cell_diffusivity[i]*=problem.conductivity_scale(static_cast<double>(mean/4));
    }
    DCJouleHeating3DResult electrical;
    electrical.electrical_solution=solved.fields.electrical_solution;
    electrical.total_joule_power_watts=solved.fields.total_joule_power_watts;
    const auto audit=audit_dc_terminal_power_3d(used,bar.tags,electrical);
    TOXAL_REQUIRE(t_error<0.01);
    TOXAL_REQUIRE(std::abs(audit.total_input_power_watts-exact_power)<0.01*exact_power);
    TOXAL_REQUIRE(std::abs(audit.terminal_minus_joule_watts)<0.01*exact_power);
    TOXAL_REQUIRE(std::abs(audit.total_outward_current_amperes)<0.01*exact_power/2);
    // Using the frozen, temperature-independent reference loses the physical feedback.
    const auto frozen=audit_dc_terminal_power_3d(problem.base.electrical,bar.tags,electrical);
    TOXAL_REQUIRE(std::abs(frozen.total_input_power_watts-exact_power)>0.05*exact_power);
}
