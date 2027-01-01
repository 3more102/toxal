#include "test_framework.hpp"
#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>

namespace {
constexpr auto header = "TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
constexpr auto rows = "300 100 2 3 4 0 0 0\n310 200 4 5 6 1 0 0\n"
                      "330 240 6 7 8 0 1 0\n400 380 8 9 10 0 0 0";

auto read(const std::string& text) {
    std::istringstream stream(text);
    return toxal::model::read_tabulated_thermal_material_3d(stream);
}

template<class F> bool rejects(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}

TOXAL_TEST(tabulated_thermal_material_interpolates_tensor_and_owns_input) {
    const auto law = read(std::string(header) + rows);
    const auto left = law.conductivity(300);
    const auto mid = law.conductivity(305);
    const auto right = law.conductivity(400);
    TOXAL_REQUIRE(left.xx == 2 && right.zz == 10);
    TOXAL_REQUIRE(mid.xx == 3 && mid.yy == 4 && mid.zz == 5 && mid.xy == 0.5);
    TOXAL_REQUIRE(law.conductivity(320).xz == 0.5);
    const auto crlf = read("TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\r\n"
                           "300 1 1 1 1 0 0 0\r\n400 2 1 1 1 0 0 0\r\n");
    TOXAL_REQUIRE(crlf.enthalpy_secant(350,350) == 1.5);
}

TOXAL_TEST(tabulated_thermal_material_integrates_knots_and_handles_close_temperatures) {
    const auto law = read(std::string(header) + rows);
    TOXAL_REQUIRE(law.enthalpy_secant(300,320) == 180);
    TOXAL_REQUIRE(law.enthalpy_secant(320,300) == 180);
    TOXAL_REQUIRE(law.enthalpy_secant(310,310) == 200);
    TOXAL_REQUIRE_NEAR(law.enthalpy_secant(std::nextafter(310.0,300.0),310.0), 200.0, 1e-10);
    TOXAL_REQUIRE_NEAR(law.enthalpy_secant(300,400), 276.0, 1e-12);
}

TOXAL_TEST(tabulated_thermal_enthalpy_secant_agrees_with_segment_overlap_oracle) {
    const auto law = read(std::string(header) +
        "300 210 2 3 4 0 0 0\n310 50 4 5 6 1 0 0\n"
        "330 240 6 7 8 0 1 0\n400 115 8 9 10 0 0 0");
    constexpr std::array<long double,4> knots{300.L,310.L,330.L,400.L};
    constexpr std::array<long double,4> capacities{210.L,50.L,240.L,115.L};
    const std::array sample_points{
        300., std::nextafter(300.,310.), 305., std::nextafter(310.,300.), 310.,
        std::nextafter(310.,330.), 315., 326., std::nextafter(330.,310.), 330.,
        std::nextafter(330.,400.), 349., 375., std::nextafter(400.,330.), 400.};
    for (std::size_t i=0;i<sample_points.size();++i) {
        for (std::size_t j=i;j<sample_points.size();++j) {
            const long double left=sample_points[i], right=sample_points[j];
            long double expected=0.;
            for (std::size_t k=1;k<knots.size();++k) {
                const long double low=std::max(left,knots[k-1]), high=std::min(right,knots[k]);
                if (high < low || (high==low && left!=right)) continue;
                // Exact integral of the affine segment equals its midpoint
                // value times the measure of the intersecting interval.
                const long double span=knots[k]-knots[k-1];
                const auto fraction=((low-knots[k-1])+(high-knots[k-1]))/(2.L*span);
                const auto c=capacities[k-1]+fraction*(capacities[k]-capacities[k-1]);
                if (left==right) { expected=c; break; }
                expected+=c*((high-low)/(right-left));
            }
            const auto fwd=law.enthalpy_secant(sample_points[i],sample_points[j]);
            TOXAL_REQUIRE_NEAR(fwd,expected,2e-12);
            TOXAL_REQUIRE(fwd==law.enthalpy_secant(sample_points[j],sample_points[i]));
        }
    }
    // Positive finite endpoints may have products far beyond binary64 range.
    const auto large = read(std::string(header) +
        "300 1e308 1 1 1 0 0 0\n310 1.6e308 1 1 1 0 0 0\n400 1e308 1 1 1 0 0 0");
    const double value=large.enthalpy_secant(300.,400.);
    TOXAL_REQUIRE(std::isfinite(value));
    TOXAL_REQUIRE_NEAR(value/1e308,1.3,5e-15);
}

TOXAL_TEST(tabulated_thermal_material_rejects_invalid_input_and_extrapolation) {
    const std::string accepted = std::string(header) + rows;
    const std::string good = "300 1 1 1 1 0 0 0\n";
    for (const std::string bad : {"300 1 1 1 1 0 0 0", "299 1 1 1 1 0 0 0",
         "400 0 1 1 1 0 0 0", "400 1 1 1 1 2 0 0", "400 1 1 1 1 0 0",
         "400 1 1 1 1 0 0 0 extra", "400 1e500 1 1 1 0 0 0"}) {
        TOXAL_REQUIRE(rejects([&] { static_cast<void>(read(header + good + bad)); }));
    }
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(read(header + good)); }));
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(read(header + good + std::string(530, ' ') + rows)); }));
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(read(std::string("TOXAL_THERMAL_MATERIAL_V1 C J/(m3*K) W/(m*K)\n") + rows)); }));
    const auto law = read(accepted);
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(law.conductivity(299)); }));
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(law.enthalpy_secant(399,401)); }));
    TOXAL_REQUIRE(rejects([&] { static_cast<void>(law.enthalpy_secant(350,std::numeric_limits<double>::quiet_NaN())); }));
}

TOXAL_TEST(tabulated_thermal_material_heats_uniform_insulated_box_using_exact_enthalpy) {
    using namespace toxal::fem;
    const auto law = read(std::string(header) + rows);
    TransientHeat3DProblem p;
    p.diffusion.mesh = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 2, 2, 2).mesh;
    p.initial_temperature.assign(p.diffusion.mesh.nodes.size(), 300);
    // From 300K to 310K: 1500 J/m³; from 310K to 320K: 2100 J/m³.
    // The one-second step has no boundary flux and deposits 3600 J/m³.
    p.diffusion.source = [](double, double, double) { return 3600.0; };
    NonlinearHeatStep3DOptions options;
    options.time_step = 1.0;
    options.max_iterations = 80;
    options.relaxation = 0.7;
    const auto result = solve_nonlinear_heat_step_3d(p,law,options);
    TOXAL_REQUIRE(result.converged && result.time == 1.0);
    for (const auto t : result.temperature) TOXAL_REQUIRE_NEAR(t,320.0,1e-7);
}

TOXAL_TEST(tabulated_affine_cell_certificate_is_strict_and_interval_local) {
    const auto law=read(std::string(header)+rows);
    const std::array old{302.,303.,304.,305.};
    const std::array iterate{304.,306.,305.,307.};
    const auto forward=law.certified_affine_secants(old,iterate);
    const auto reverse=law.certified_affine_secants(iterate,old);
    TOXAL_REQUIRE(forward && forward==reverse);
    for (std::size_t i=0;i<old.size();++i) {
        TOXAL_REQUIRE_NEAR((*forward)[i],100.+5.*(old[i]+iterate[i]-600.),1e-12);
    }
    for (const double boundary : {299.,300.,std::nextafter(300.,310.),
                                  std::nextafter(310.,300.),310.,311.,
                                  std::numeric_limits<double>::quiet_NaN(),
                                  std::numeric_limits<double>::infinity()}) {
        auto rejected=iterate;
        rejected[1]=boundary;
        TOXAL_REQUIRE(!law.certified_affine_secants(old,rejected));
    }
}

TOXAL_TEST(certified_affine_solver_requires_contract_and_retains_sampled_fallback) {
    using namespace toxal::fem;
    auto law=read(std::string(header)+rows);
    TransientHeat3DProblem p;
    p.diffusion.mesh=make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
    for (const auto& node:p.diffusion.mesh.nodes)
        p.initial_temperature.push_back(309.+2.*node.x);
    NonlinearHeatStep3DOptions options;
    options.integrate_enthalpy_capacity=true;
    options.audit_physical_storage=true;
    options.collect_timings=true;
    const auto baseline=solve_nonlinear_heat_step_3d(p,law,options);
    options.use_certified_affine_capacity=true;
    const auto guarded=solve_nonlinear_heat_step_3d(p,law,options);
    TOXAL_REQUIRE(baseline.converged && guarded.converged && baseline.temperature==guarded.temperature);
    TOXAL_REQUIRE(baseline.physical_storage_audit && guarded.physical_storage_audit);
    TOXAL_REQUIRE(baseline.physical_storage_audit->balance_residual_joules==
                 guarded.physical_storage_audit->balance_residual_joules);
    TOXAL_REQUIRE(guarded.timings && guarded.timings->preparation_affine_capacity_cells==0);
    TOXAL_REQUIRE(guarded.timings->preparation_interior_capacity_cells==guarded.iterations*p.diffusion.mesh.elements.size());
    law.certified_affine_secants=[](const auto&,const auto&) {
        return std::array{1.,1.,0.,1.};
    };
    TOXAL_REQUIRE(rejects([&]{(void)solve_nonlinear_heat_step_3d(p,law,options);}));
    law.certified_affine_secants={};
    TOXAL_REQUIRE(rejects([&]{(void)solve_nonlinear_heat_step_3d(p,law,options);}));
}

TOXAL_TEST(certified_affine_heat_preserves_exact_uniform_enthalpy_in_thin_mesh) {
    using namespace toxal::fem;
    const auto material=read(std::string(header)+rows);
    constexpr double volume=.04*.5*.2;
    for (const bool crosses : {false,true}) {
        TransientHeat3DProblem problem;
        problem.diffusion.mesh=make_box_mesh_3d(0,.04,0,.5,0,.2,6,3,2).mesh;
        problem.initial_temperature.assign(problem.diffusion.mesh.nodes.size(),crosses?309.:305.);
        // 305→307: mean C=160, delta=2. 309→312: 195 J/m³ to
        // the 310 K knot plus 404 J/m³ above it. The walls are insulated.
        const double deposited=crosses?599.:320.;
        const double expected=crosses?312.:307.;
        problem.diffusion.source=[deposited](double,double,double) { return 2*deposited; };
        NonlinearHeatStep3DOptions options;
        options.time_step=.5;
        options.integrate_enthalpy_capacity=true;
        options.collect_timings=true;
        options.audit_quadrature=NonlinearHeatAuditQuadrature3D::Gauss8;
        options.max_abs_physical_balance_joules=1e-9;
        options.solver_options.relative_tolerance=1e-13;
        options.absolute_tolerance_kelvin=4e-10;
        auto compare=options;
        compare.use_certified_affine_capacity=true;
        const auto sampled=solve_nonlinear_heat_step_3d(problem,material,options);
        const auto hybrid=solve_nonlinear_heat_step_3d(problem,material,compare);
        TOXAL_REQUIRE(sampled.converged && hybrid.converged && hybrid.time==.5);
        TOXAL_REQUIRE(sampled.frozen_diagnostics && sampled.physical_storage_audit && sampled.timings);
        TOXAL_REQUIRE(hybrid.frozen_diagnostics && hybrid.physical_storage_audit && hybrid.timings);
        TOXAL_REQUIRE(sampled.timings->preparation_affine_capacity_cells==0);
        const auto cells=problem.diffusion.mesh.elements.size();
        TOXAL_REQUIRE(hybrid.timings->preparation_affine_capacity_cells+
            hybrid.timings->preparation_interior_capacity_cells==cells*hybrid.iterations);
        TOXAL_REQUIRE(hybrid.timings->preparation_affine_capacity_cells>=cells);
        TOXAL_REQUIRE(crosses==(hybrid.timings->preparation_interior_capacity_cells>0));
        for (std::size_t i=0;i<hybrid.temperature.size();++i) {
            TOXAL_REQUIRE_NEAR(hybrid.temperature[i],expected,2e-8);
            TOXAL_REQUIRE_NEAR(hybrid.temperature[i],sampled.temperature[i],2e-9);
        }
        const auto& ledger=*hybrid.frozen_diagnostics;
        TOXAL_REQUIRE_NEAR(ledger.source_energy,volume*deposited,1e-11);
        TOXAL_REQUIRE(ledger.neumann_energy==0. && ledger.robin_energy==0. && ledger.dirichlet_energy==0.);
        TOXAL_REQUIRE_NEAR(hybrid.physical_storage_audit->enthalpy_change_joules,volume*deposited,1e-9);
        if (crosses) {
            const auto old=problem.initial_temperature;
            const auto adaptive=try_adaptive_nonlinear_heat_step_3d(problem,material,1e-7,compare);
            TOXAL_REQUIRE(adaptive.status==NonlinearHeatAdaptiveStatus3D::Accepted);
            TOXAL_REQUIRE(adaptive.first_half && adaptive.second_half);
            TOXAL_REQUIRE(adaptive.first_half->time==.25 && adaptive.time==.5);
            TOXAL_REQUIRE(adaptive.first_half->physical_storage_audit &&
                         adaptive.second_half->physical_storage_audit);
            const double storage=adaptive.first_half->physical_storage_audit->enthalpy_change_joules +
                adaptive.second_half->physical_storage_audit->enthalpy_change_joules;
            TOXAL_REQUIRE_NEAR(storage,volume*deposited,2e-9);
            for (const auto t:adaptive.second_half->temperature) TOXAL_REQUIRE_NEAR(t,expected,2e-8);
            TOXAL_REQUIRE(problem.initial_temperature==old);
        }
    }
}

TOXAL_TEST(tabulated_capacity_retains_small_weight_with_large_capacity) {
    const auto law=read(std::string(header)+
        "1 1152921504606846976 1 1 1 0 0 0\n"
        "2 1152921504606846976 1 1 1 0 0 0\n"
        "3 1 1 1 1 0 0 0\n"
        "1152921504606846976 1 1 1 1 0 0 0\n");
    // Exact normalized enthalpy integral:
    // [2^60 +(2^60+1)/2 +(2^60-3)]/(2^60-1).
    TOXAL_REQUIRE_NEAR(law.enthalpy_secant(1.,0x1p60),2.5,1e-14);
    TOXAL_REQUIRE(law.enthalpy_secant(1.,0x1p60)==law.enthalpy_secant(0x1p60,1.));
}

TOXAL_TEST(tabulated_capacity_preserves_endpoint_interpolation_and_sensitivity) {
    std::istringstream stream(std::string(header)+
        "1 1152921504606846976 1 1 1 0 0 0\n"
        "1152921504606846976 1 1 1 1 0 0 0\n");
    const auto model=toxal::model::read_tabulated_thermal_material_3d_with_sensitivity(stream);
    const double t=std::nextafter(0x1p60,1.);
    TOXAL_REQUIRE_NEAR(model.material.enthalpy_secant(t,t),129.,1e-12);
    TOXAL_REQUIRE(model.sensitivity(t).capacity==model.material.enthalpy_secant(t,t));
}

TOXAL_TEST(tabulated_capacity_retains_weighted_product_after_ratio_underflow) {
    std::ostringstream text;
    text.precision(std::numeric_limits<double>::max_digits10);
    text<<header<<0x1p-1000<<' '<<0x1p-1000<<" 1 1 1 0 0 0\n"
        <<0x1p1000<<' '<<0x1p1000<<" 1 1 1 0 0 0\n";
    const auto law=read(text.str());
    TOXAL_REQUIRE(law.enthalpy_secant(0x1p-999,0x1p-999)==0x1p-999);
    std::ostringstream rows;
    rows.precision(std::numeric_limits<double>::max_digits10);
    rows<<header<<0x1p-1000<<' '<<0x1p1000<<" 1 1 1 0 0 0\n"
        <<0x1p-999<<' '<<0x1p1000<<" 1 1 1 0 0 0\n"
        <<0x1p-998<<' '<<0x1p-1000<<" 1 1 1 0 0 0\n"
        <<0x1p1000<<' '<<0x1p-1000<<" 1 1 1 0 0 0\n";
    const auto integral=read(rows.str());
    TOXAL_REQUIRE_NEAR(integral.enthalpy_secant(0x1p-1000,0x1p1000)/0x1p-1000,3.,1e-14);
}

TOXAL_TEST(tabulated_grouped_capacity_retains_short_hot_capacity_plateau) {
    std::ostringstream text;
    text.precision(17);text<<header;
    for(int i=1;i<=32;++i) text<<i<<' '<<(i<=16?0x1p60:1.)<<" 1 1 1 0 0 0\n";
    text<<0x1p60<<" 1 1 1 1 0 0 0\n";
    std::istringstream stream(text.str());
    const auto grouped=toxal::model::read_tabulated_thermal_material_3d_grouped(stream);
    const auto ordinary=read(text.str());
    TOXAL_REQUIRE_NEAR(grouped.enthalpy_secant(1,0x1p60),16.5,1e-13);
    TOXAL_REQUIRE_NEAR(ordinary.enthalpy_secant(1,0x1p60),16.5,1e-13);
}
