#include "test_framework.hpp"
#include "toxal/physics/photothermal_1d.hpp"
#include "toxal/physics/planar_photothermal_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>

namespace {
using namespace toxal;

constexpr double length = 0x1p-20;
constexpr double area = length*length;
constexpr double wavelength = 1.5*length;
constexpr double incident_flux = 5e8;
constexpr double conductivity = 1.7;
constexpr double callback_source = 1e12;
constexpr double cell_source = 2e12;
constexpr std::size_t optical_cells = 64;
const std::array layers{optics::Layer{{1.7,0.0},length/2},
                        optics::Layer{{2.25,0.18},length/2}};

physics::PlanarPhotothermal3DProblem make_fixture(unsigned nz, unsigned transverse = 4) {
    physics::PlanarPhotothermal3DProblem p;
    p.vacuum_wavelength_m = wavelength;
    p.incident_index = 1.0;
    p.exit_index = 1.35;
    p.irradiance_W_m2 = incident_flux;
    p.aperture_m2 = area;
    const auto box = fem::make_box_mesh_3d(0,length,0,length,0,length,transverse,transverse,nz);
    p.thermal.mesh = box.mesh;
    p.thermal.diffusivity = [](double,double,double) { return conductivity; };
    p.thermal.source = [](double,double,double) { return callback_source; };
    p.thermal.cell_source.assign(box.mesh.elements.size(),cell_source);
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](double z) {
            return std::all_of(face.begin(),face.end(),[&](auto i){return box.mesh.nodes[i].z == z;});
        };
        if (on(0.0) || on(length)) {
            p.thermal.dirichlet_faces.push_back({face,[](double,double,double){return 0.0;}});
        }
    }
    for (std::size_t i = 0; i != optical_cells; ++i) {
        p.optical_planes_m.push_back(length * static_cast<double>(i)/optical_cells);
        const auto n = layers[i < optical_cells/2 ? 0 : 1].index;
        p.relative_permittivity.push_back(n*n);
    }
    p.optical_planes_m.push_back(length);
    return p;
}

const linalg::SolverOptions solve_opts{
    4000, 2e-11, 1e-21, linalg::PreconditionerType::IncompleteCholesky0};
} // namespace

TOXAL_TEST(planar_photothermal_solves_nonmatching_live_optics_and_heat) {
    double prior_error = 0.0;
    for (const unsigned nz : {65u,129u}) {
        const unsigned transverse = (nz-1)/16;
        const auto p = make_fixture(nz,transverse); // None of the 63 interior optical planes is aligned.
        const auto start = std::chrono::steady_clock::now();
        const auto result = physics::solve_planar_photothermal_3d(p,solve_opts);
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        const auto stack = optics::normal_incidence_stack(wavelength,p.incident_index,p.exit_index,layers);
        const auto absorption = result.deposited_heat.absorbed_W;
        const auto reference_watts = incident_flux*area*stack.absorptance;
        const auto background_watts = (callback_source+cell_source)*area*length;
        const std::vector<double> k(optical_cells, conductivity);
        const auto ref = optics::solve_photothermal_1d(p.optical_planes_m,k,result.optical,incident_flux,0.0,0.0);
        double max_error = 0;
        for (std::size_t i = 0; i < p.thermal.mesh.nodes.size(); ++i) {
            const double z = p.thermal.mesh.nodes[i].z;
            const auto interval = std::min(optical_cells-1,static_cast<std::size_t>(z/length*optical_cells));
            const double local = z-p.optical_planes_m[interval];
            const double optical_T = ref.temperature_K[interval] - local*
                (ref.face_flux_W_m2[interval]+0.5*local*ref.cell_heat_W_m3[interval])/conductivity;
            const double thermal_T = (callback_source+cell_source)*z*(length-z)/(2.0*conductivity);
            max_error = std::max(max_error,std::abs(optical_T+thermal_T-result.thermal.values[i]));
        }
        const auto& energy = result.thermal_power_audit;
        std::cout << std::setprecision(14) << "LIVE_NONMATCHING_PHOTOTHERMAL tets=" << p.thermal.mesh.elements.size()
                  << " free_nodes=" << energy.free_nodes << " optical_W=" << absorption
                  << " independent_stack_W=" << reference_watts << " background_W=" << background_watts
                  << " thermal_W=" << energy.generated_heat << " wall_W=" << energy.constraint_outward_heat
                  << " residual_W=" << energy.signed_balance_defect << " max_temp_error_K=" << max_error
                  << " seconds=" << seconds << '\n';
        TOXAL_REQUIRE_NEAR(absorption,reference_watts,0.003*reference_watts);
        TOXAL_REQUIRE_NEAR(energy.generated_heat,absorption+background_watts,2e-15);
        TOXAL_REQUIRE_NEAR(energy.constraint_outward_heat,energy.generated_heat,1e-13);
        TOXAL_REQUIRE(result.optical_power_audit.max_interface_jump < 1e-9);
        if (prior_error > 0.0) {
            TOXAL_REQUIRE(max_error < 0.08);
            TOXAL_REQUIRE(max_error < 0.5*prior_error);
        } else {
            TOXAL_REQUIRE(max_error < 0.2);
        }
        prior_error = max_error;
        TOXAL_REQUIRE(p.thermal.cell_source.front() == cell_source);
    }
}

TOXAL_TEST(planar_photothermal_dark_keeps_both_background_sources) {
    auto p = make_fixture(9);
    p.irradiance_W_m2 = 0.0;
    const auto result = physics::solve_planar_photothermal_3d(p,solve_opts);
    TOXAL_REQUIRE(result.deposited_heat.absorbed_W == 0.0);
    const double expected = (callback_source+cell_source)*area*length;
    TOXAL_REQUIRE_NEAR(result.thermal_power_audit.generated_heat,expected,1e-19);
    TOXAL_REQUIRE_NEAR(result.thermal_power_audit.constraint_outward_heat,expected,1e-18);
}

TOXAL_TEST(planar_photothermal_rejects_bad_geometry_and_incomplete_thermal_solve) {
    auto p = make_fixture(9);
    auto capped = solve_opts;
    capped.max_iterations = 1;
    bool rejected = false;
    try { (void)physics::solve_planar_photothermal_3d(p,capped); }
    catch (const std::runtime_error& error) {
        rejected = std::string(error.what()).find("thermal solve did not converge") != std::string::npos;
    }
    TOXAL_REQUIRE(rejected);
    p.aperture_m2 = area*1.1;
    rejected = false;
    try { (void)physics::solve_planar_photothermal_3d(p,solve_opts); }
    catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);
    p.aperture_m2 = area;
    p.thermal.cell_source.pop_back();
    rejected = false;
    try { (void)physics::solve_planar_photothermal_3d(p,solve_opts); }
    catch (const std::invalid_argument&) { rejected = true; }
    TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(planar_photothermal_consistent_p1_agrees_with_exact_planar_reference) {
    auto p = make_fixture(65);
    const auto averaged = physics::solve_planar_photothermal_3d(p,solve_opts);
    p.projection = physics::PlanarHeatProjection::ConsistentP1;
    const auto start = std::chrono::steady_clock::now();
    const auto exact = physics::solve_planar_photothermal_3d(p,solve_opts);
    const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const auto& ledger = exact.thermal_power_audit;
    const auto expected_watts = exact.deposited_heat.absorbed_W + (callback_source+cell_source)*area*length;
    TOXAL_REQUIRE(exact.deposited_heat.nodal_load_W.size() == p.thermal.mesh.nodes.size());
    TOXAL_REQUIRE_NEAR(ledger.generated_heat,expected_watts,2e-15);
    TOXAL_REQUIRE_NEAR(ledger.constraint_outward_heat,expected_watts,1e-13);
    const auto ref = optics::solve_photothermal_1d(
        p.optical_planes_m, std::vector<double>(optical_cells,conductivity), exact.optical,
        incident_flux, 0.0, 0.0);
    double max_average_error = 0.0, max_exact_error = 0.0;
    for (std::size_t i = 0; i < p.thermal.mesh.nodes.size(); ++i) {
        const double z = p.thermal.mesh.nodes[i].z;
        const auto j = std::min(optical_cells-1,static_cast<std::size_t>(z/length*optical_cells));
        const auto dz = z-p.optical_planes_m[j];
        const double expected = ref.temperature_K[j] - dz *
            (ref.face_flux_W_m2[j] + 0.5*dz*ref.cell_heat_W_m3[j])/conductivity
            + (callback_source+cell_source)*z*(length-z)/(2*conductivity);
        max_average_error = std::max(max_average_error,std::abs(averaged.thermal.values[i]-expected));
        max_exact_error = std::max(max_exact_error,std::abs(exact.thermal.values[i]-expected));
    }
    std::cout << std::setprecision(14) << "CONSISTENT_PLANAR_P1 tets=" << p.thermal.mesh.elements.size()
              << " free_nodes=" << ledger.free_nodes << " average_err_K=" << max_average_error
              << " p1_err_K=" << max_exact_error << " total_W=" << expected_watts
              << " balance_W=" << ledger.signed_balance_defect << " seconds=" << seconds << '\n';
    TOXAL_REQUIRE(max_exact_error < 0.14);
    TOXAL_REQUIRE(max_exact_error < 0.8*max_average_error);
}

TOXAL_TEST(assembled_steady_load_dimension_sign_and_energy_are_consistent) {
    auto p = make_fixture(9);
    const std::vector<double> malformed{1.0};
    const auto base = fem::solve_scalar_diffusion_3d(p.thermal,solve_opts);
    bool solve_rejected = false;
    try { (void)fem::solve_scalar_diffusion_3d_with_assembled_load(p.thermal,malformed,solve_opts); }
    catch (const std::invalid_argument&) { solve_rejected = true; }
    TOXAL_REQUIRE(solve_rejected);
    bool audit_rejected = false;
    try {
        (void)fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(
            p.thermal,base.values,malformed);
    } catch (const std::invalid_argument&) { audit_rejected = true; }
    TOXAL_REQUIRE(audit_rejected);
    std::vector<double> sinks(p.thermal.mesh.nodes.size());
    const auto free_node = std::find_if(p.thermal.mesh.nodes.begin(),p.thermal.mesh.nodes.end(),
        [](const auto& v){ return v.z > 0 && v.z < length; });
    sinks[static_cast<std::size_t>(free_node-p.thermal.mesh.nodes.begin())] = -0.25e-6;
    // This constrained contribution changes the reaction, not the free field.
    sinks.front() = -0.125e-6;
    const auto loaded = fem::solve_scalar_diffusion_3d_with_assembled_load(p.thermal,sinks,solve_opts);
    TOXAL_REQUIRE(loaded.linear_solver.converged);
    const auto audit = fem::evaluate_diffusion_energy_balance_3d_with_assembled_load(p.thermal,loaded.values,sinks);
    const double expected = (callback_source+cell_source)*area*length - 0.375e-6;
    TOXAL_REQUIRE_NEAR(audit.generated_heat,expected,1e-19);
    TOXAL_REQUIRE_NEAR(audit.constraint_outward_heat,expected,1e-17);
}

TOXAL_TEST(reverse_planar_p1_transfer_recovers_affine_means_and_load_duality) {
    const auto mesh = fem::make_box_mesh_3d(0,1,0,2,0,1,2,2,5).mesh;
    const std::array planes{0.0,0.17,0.51,0.83,1.0};
    const std::array absorptance{0.07,0.13,0.19,0.23};
    std::vector<double> field;
    for (const auto& p : mesh.nodes)
        field.push_back(-7.0 + 2.0*p.x + 3.0*p.y - 4.0*p.z);
    const auto means = physics::average_planar_p1_field_3d(mesh,planes,field,2.0);
    const auto loads = physics::project_planar_absorption_p1_heat_3d(mesh,planes,absorptance,5.0,2.0);
    long double integral_from_slabs=0, integral_from_nodes=0;
    for (std::size_t i=0; i<means.size(); ++i) {
        TOXAL_REQUIRE_NEAR(means[i],-3.0-2.0*(planes[i]+planes[i+1]),2e-13);
        integral_from_slabs += static_cast<long double>(means[i])*loads.slab_power_W[i];
    }
    for (std::size_t i=0; i<field.size(); ++i)
        integral_from_nodes += static_cast<long double>(field[i])*loads.nodal_load_W[i];
    TOXAL_REQUIRE_NEAR(integral_from_slabs,integral_from_nodes,2e-13);
    for (int invalid=0; invalid<3; ++invalid) {
        auto cells=planes;
        auto values=field;
        double area=2.0;
        if (invalid==0) values.pop_back();
        if (invalid==1) area=2.1;
        if (invalid==2) cells[2]=cells[1];
        bool rejected=false;
        try { (void)physics::average_planar_p1_field_3d(mesh,cells,values,area); }
        catch (const std::invalid_argument&) { rejected=true; }
        TOXAL_REQUIRE(rejected);
    }
}

namespace {
physics::PlanarPhotothermal3DProblem warm_planar_fixture(unsigned nz) {
    auto p=make_fixture(nz,2);
    for (auto& face : p.thermal.dirichlet_faces)
        face.value=[](double,double,double){return 300.0;};
    p.projection=physics::PlanarHeatProjection::ConsistentP1;
    return p;
}
} // namespace

TOXAL_TEST(planar_thermo_optic_uses_nonmatching_feedback_and_independent_1d_heat_reference) {
    auto fine=warm_planar_fixture(129);
    std::vector<optics::Complex> coefficients(optical_cells);
    std::fill(coefficients.begin()+optical_cells/2,coefficients.end(),optics::Complex{0.001,0.0004});
    const auto one_way=physics::solve_planar_photothermal_3d(fine,solve_opts);
    // The benchmark solves an independent 1D piecewise-constant-source
    // conduction problem at each Picard iterate, avoiding all tetrahedral
    // quadrature and all cut-cell transfer routines in the reference.
    auto epsilon=fine.relative_permittivity;
    std::vector<double> reference_t(optical_cells,300.0);
    const std::vector<double> k(optical_cells,conductivity);
    const auto reference_step=[&] {
        for (std::size_t i=0;i<optical_cells;++i)
            epsilon[i]=fine.relative_permittivity[i]+coefficients[i]*(reference_t[i]-300.0);
        return optics::solve_helmholtz_1d(wavelength,fine.incident_index,fine.exit_index,
                                         fine.optical_planes_m,epsilon);
    };
    double reference_defect=0.0;
    for (unsigned n=0;n<45;++n) {
        const auto optical=reference_step();
        const auto thermal=optics::solve_photothermal_1d(fine.optical_planes_m,k,optical,
                                                        incident_flux,300.0,300.0);
        reference_defect=0.0;
        for (std::size_t i=0;i<optical_cells;++i) {
            const double lo=fine.optical_planes_m[i],hi=fine.optical_planes_m[i+1],d=hi-lo;
            const double mean=thermal.temperature_K[i] -
                (0.5*d*thermal.face_flux_W_m2[i]+d*d*thermal.cell_heat_W_m3[i]/6)/conductivity +
                (callback_source+cell_source)*(length*(lo+hi)/2.0-(lo*lo+lo*hi+hi*hi)/3.0)/
                (2.0*conductivity);
            reference_defect=std::max(reference_defect,std::abs(mean-reference_t[i]));
            reference_t[i]=std::lerp(reference_t[i],mean,0.7);
        }
    }
    TOXAL_REQUIRE(reference_defect < 1e-9);
    const auto ref=reference_step();
    const double ref_power=incident_flux*area*ref.absorptance;
    double coarse_error=0;
    for (const unsigned nz : {33u,129u}) {
        const auto p=nz==129 ? fine : warm_planar_fixture(nz);
        const auto start=std::chrono::steady_clock::now();
        const auto coupled=physics::solve_planar_thermo_optic_3d(p,coefficients,{},solve_opts);
        const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        TOXAL_REQUIRE(coupled.converged);
        TOXAL_REQUIRE(coupled.max_temperature_defect_K <= 1e-6);
        TOXAL_REQUIRE(coupled.max_permittivity_defect <= 1e-8);
        double error=0;
        for (std::size_t i=0;i<optical_cells;++i) {
            const auto reconstructed=p.relative_permittivity[i] +
                coefficients[i]*(coupled.slab_temperature_solved_K[i]-300.0);
            TOXAL_REQUIRE(std::abs(reconstructed-coupled.permittivity_used[i])<=1e-8);
            error=std::max(error,std::abs(coupled.slab_temperature_solved_K[i]-reference_t[i]));
        }
        const auto& energy=coupled.fields.thermal_power_audit;
        const auto measured=coupled.fields.deposited_heat.absorbed_W;
        TOXAL_REQUIRE(std::abs(measured-one_way.deposited_heat.absorbed_W)>1e-7);
        TOXAL_REQUIRE_NEAR(measured,ref_power,0.003*ref_power);
        TOXAL_REQUIRE_NEAR(energy.generated_heat,measured+(callback_source+cell_source)*area*length,2e-15);
        TOXAL_REQUIRE_NEAR(energy.constraint_outward_heat,energy.generated_heat,1e-12);
        if (nz==33) coarse_error=error;
        else {
            TOXAL_REQUIRE(error < coarse_error*0.5);
            TOXAL_REQUIRE(error < 0.15);
        }
        std::cout << std::setprecision(12) << "PLANAR_THERMO_OPTIC tets=" << p.thermal.mesh.elements.size()
                  << " free_nodes=" << energy.free_nodes << " mean_error_K=" << error
                  << " fixed_point_K=" << coupled.max_temperature_defect_K
                  << " optical_W=" << measured << " reference_W=" << ref_power
                  << " one_way_W=" << one_way.deposited_heat.absorbed_W
                  << " balance_W=" << energy.signed_balance_defect
                  << " iterations=" << coupled.iterations << " seconds=" << seconds << '\n';
    }
}

TOXAL_TEST(planar_thermo_optic_rejects_gain_and_reports_unrelaxed_nonconvergence) {
    auto p=warm_planar_fixture(9);
    auto options=physics::PlanarThermoOptic3DOptions{};
    options.relaxation=1e-10;
    options.max_iterations=1;
    std::vector<optics::Complex> coefficients(optical_cells,{0.001,0.0});
    const auto one_way=physics::solve_planar_photothermal_3d(p,solve_opts);
    const auto capped=physics::solve_planar_thermo_optic_3d(p,coefficients,options,solve_opts);
    TOXAL_REQUIRE(!capped.converged && capped.iterations==1);
    TOXAL_REQUIRE(capped.max_temperature_defect_K>1.0);
    TOXAL_REQUIRE(capped.permittivity_used==p.relative_permittivity);
    TOXAL_REQUIRE(capped.fields.thermal.values==one_way.thermal.values);
    coefficients.front()={0.0,-1.0};
    bool rejected=false;
    try { (void)physics::solve_planar_thermo_optic_3d(p,coefficients,options,solve_opts); }
    catch (const std::invalid_argument& e) {
        rejected=std::string(e.what()).find("optical gain")!=std::string::npos;
    }
    TOXAL_REQUIRE(rejected);
}
