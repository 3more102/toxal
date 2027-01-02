cmake_minimum_required(VERSION 3.20)

project(TOXAL_Multiphysics
    VERSION 0.8.0
    DESCRIPTION "Toxal independent multiphysics simulation platform"
    LANGUAGES CXX
)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(cmake/ToxalSourceGuard.cmake)
find_package(Threads REQUIRED)

option(TOXAL_BUILD_TESTS "Build TOXAL automated tests" ON)
option(TOXAL_BUILD_EXAMPLES "Build TOXAL examples" ON)
option(TOXAL_ENABLE_X86_FMA_IC0 "Allow runtime-dispatched x86 FMA for internal IC(0)" ON)

function(toxal_enable_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive-)
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Wconversion -Wshadow
        )
    endif()
endfunction()

add_library(toxal_core
    src/linalg/csr_matrix.cpp
    src/linalg/csr_parallel_matvec.cpp
    src/linalg/algebraic_multigrid.cpp
    src/linalg/conjugate_gradient.cpp
    src/linalg/compatible_graph_laplacian.cpp
    src/linalg/passive_graph_uniformization.cpp
    src/linalg/driven_graph_uniformization.cpp
    src/linalg/scheduled_driven_graph.cpp
    src/linalg/passive_graph_kron.cpp
    src/linalg/passive_graph_sensitivity.cpp
    src/linalg/passive_graph_box.cpp
    src/linalg/passive_graph_box_partition.cpp
    src/linalg/csr_condition_bounds.cpp
    src/linalg/reliable_cg_refinement.cpp
    src/linalg/verified_gmres.cpp
    src/linalg/csr_goal_certificate.cpp
    src/linalg/csr_goal_adaptive.cpp
    src/linalg/csr_block_response.cpp
    src/linalg/passive_graph_identification.cpp
    src/linalg/passive_graph_interval_identification.cpp
    src/linalg/csr_schur_certificate.cpp
    src/linalg/passive_graph_nonlinear.cpp
    src/linalg/passive_graph_nonlinear_box.cpp
    src/linalg/passive_graph_nonlinear_tightening.cpp
    src/linalg/passive_graph_nonlinear_schedule.cpp
    src/linalg/incomplete_cholesky.cpp
    src/linalg/incomplete_lu.cpp
    src/linalg/additive_schwarz.cpp
    src/linalg/ic0_apply_dispatch.cpp
    src/linalg/bicgstab.cpp
    src/linalg/gmres.cpp
    src/nonlinear/newton_solver.cpp
    src/fem/mesh2d.cpp
    src/physics/optical_oblique_layer_absorption_log.cpp
    src/fem/p1_discrepancy_3d.cpp
    src/physics/optical_oblique_log_sensitivity.cpp
    src/linalg/passive_graph_interval_schedule.cpp
    src/fvm/capacity_projection_error_3d.cpp
    src/physics/optical_log_frequency_sensitivity.cpp
    src/linalg/passive_graph_gradient_box.cpp
    src/fvm/weighted_cell_operator_3d.cpp
    src/fem/rt1_constitutive_gap_3d.cpp
    src/physics/optical_coherent_absorption.cpp
    src/linalg/nonlinear_graph_time_residual.cpp
    src/linalg/passive_graph_relaxation.cpp
    src/fem/affine_tensor_residual_3d.cpp
    src/physics/optical_complex_bloch_log.cpp
    src/linalg/passive_graph_spectrum.cpp
    src/physics/optical_incoherent_transport.cpp
    src/fem/affine_robin_operator_3d.cpp
    src/linalg/passive_graph_harmonic.cpp
    src/linalg/affine_residual_envelope.cpp
    src/physics/optical_repeated_stack_log.cpp
    src/linalg/certified_affine_envelope.cpp
    src/physics/optical_uniaxial_log_stack.cpp
    src/linalg/passive_graph_harmonic_band.cpp
    src/physics/optical_graded_stack.cpp
    src/linalg/passive_graph_harmonic_goal.cpp
    src/fem/quadratic_defect_3d.cpp
    src/physics/optical_diffuse_angular_transport.cpp
    src/linalg/certified_nonlinear_time_residual.cpp
    src/physics/optical_conductive_sheet_stack.cpp
    src/linalg/passive_graph_source_response.cpp
    src/physics/optical_circular_polarization_log.cpp
    src/fem/refined_p1_dual_transfer.cpp
    src/physics/optical_rotated_birefringent_log.cpp
    src/linalg/passive_graph_energy_gap.cpp
    src/physics/optical_spectral_band.cpp
    src/physics/anisotropic_laminate_static.cpp
    src/physics/anisotropic_laminate_energy_sensitivity.cpp
    src/fem/mesh3d.cpp
    src/fem/tetrahedron_h1.cpp
    src/fem/nedelec_tetrahedron_3d.cpp
    src/fem/nedelec_order2_3d.cpp
    src/physics/maxwell_3d.cpp
    src/physics/photothermal_3d.cpp
    src/physics/planar_absorption_heat_3d.cpp
    src/physics/planar_photothermal_3d.cpp
    src/physics/cartesian_optical_heat_3d.cpp
    src/physics/cartesian_tetra_heat_3d.cpp
    src/physics/thermo_optic_3d.cpp
    src/physics/maxwell_cavity_3d.cpp
    src/physics/maxwell_cavity_order2_3d.cpp
    src/physics/maxwell_cavity_sparse_3d.cpp
    src/linalg/symmetric_eigen.cpp
    src/linalg/sparse_symmetric_eigen.cpp
    src/fem/h1_space_3d.cpp
    src/fem/conductivity_3d.cpp
    src/fem/constrained_diffusion.cpp
    src/fem/diffusion_nullspace.cpp
    src/fem/diffusion_3d.cpp
    src/fem/thermal_layout_optimization_3d.cpp
    src/fvm/steady_heat_2d.cpp
    src/fvm/steady_scalar_transport_1d.cpp
    src/fvm/transient_scalar_transport_1d.cpp
    src/fvm/transient_scalar_transport_2d.cpp
    src/fvm/laminar_planar_channel.cpp
    src/fvm/periodic_velocity_projection_2d.cpp
    src/fvm/radiative_continuation_2d.cpp
    src/fvm/steady_heat_3d.cpp
    src/fvm/conservative_cell_transfer_3d.cpp
    src/fvm/capacity_weighted_cell_transfer_3d.cpp
    src/fem/p1_flux_3d.cpp
    src/fem/interior_flux_jumps_3d.cpp
    src/fem/residual_error_estimator_3d.cpp
    src/fem/adaptive_diffusion_3d.cpp
    src/fem/tagged_boundary_flux_3d.cpp
    src/fem/transient_heat_3d.cpp
    src/fem/nonlinear_heat_step_3d.cpp
    src/fem/adaptive_nonlinear_heat_3d.cpp
    src/fem/adaptive_heat_3d.cpp
    src/fem/energy_balance_3d.cpp
    src/fem/conservative_face_heat_3d.cpp
    src/physics/linear_elasticity_3d.cpp
    src/physics/optics.cpp
    src/physics/optical_log_stack.cpp
    src/physics/optical_oblique_log_stack.cpp
    src/physics/optical_log_sensitivity.cpp
    src/physics/optical_layer_absorption_log.cpp
    src/physics/optical_stack_batch.cpp
    src/physics/laminate_effective_medium.cpp
    src/physics/optical_helmholtz_1d.cpp
    src/physics/optical_radial_helmholtz.cpp
    src/physics/optical_inverse_design.cpp
    src/physics/optical_fdtd_1d.cpp
    src/physics/optical_lorentz_fdtd_1d.cpp
    src/physics/optical_lorentz_local_exact_1d.cpp
    src/physics/lorentz_dielectric_fit.cpp
    src/physics/passive_dispersion_fit.cpp
    src/physics/maxwell_order2_shifted_solver_3d.cpp
    src/physics/optical_fdtd_3d.cpp
    src/physics/optical_fdtd_pml_3d.cpp
    src/physics/optical_fdtd_cpml_3d.cpp
    src/physics/optical_bloch_1d.cpp
    src/physics/optical_bloch_scan_1d.cpp
    src/physics/waveguide_modes_2d.cpp
    src/physics/adaptive_waveguide_2d.cpp
    src/physics/scalar_optical_cavity_2d.cpp
    src/physics/scalar_cavity_sensitivity_2d.cpp
    src/physics/scalar_cavity_spectral_order_2d.cpp
    src/physics/scalar_cavity_tracking_2d.cpp
    src/fem/equilibrated_flux_3d.cpp
    src/fem/rt1_flux_3d.cpp
    src/physics/maxwell_closed_response_3d.cpp
    src/physics/maxwell_closed_error_bound_3d.cpp
    src/physics/optical_kerr_helmholtz_1d.cpp
    src/physics/optical_electrothermal_3d.cpp
    src/physics/adaptive_stationary_electrothermal_3d.cpp
    src/physics/scalar_diffusion_uq_2d.cpp
    src/physics/certified_planar_heat_3d.cpp
    src/physics/electrothermal_reduced_basis_3d.cpp
    src/physics/electrothermal_discrete_certificate_3d.cpp
    src/linalg/recycled_coarse_cg.cpp
    src/linalg/partitioned_csr.cpp
    src/fem/scalar_model_uncertainty_1d.cpp
    src/physics/scalar_cavity_layout_2d.cpp
    src/physics/semiconductor_drift_diffusion_1d.cpp
    src/physics/thermal_discrete_certificate_3d.cpp
    src/fem/thermal_conductivity_inverse_3d.cpp
    src/physics/waveguide_mode_tracking_2d.cpp
    src/physics/electrostatics_3d.cpp
    src/physics/semiconductor_poisson_1d.cpp
    src/physics/semiconductor_terminal_response_1d.cpp
    src/physics/electrothermal_3d.cpp
    src/physics/thermal_reduced_basis_3d.cpp
    src/physics/thermoelastic_3d.cpp
    src/physics/electrical_terminal_power_3d.cpp
    src/physics/nonlinear_electrothermal_3d.cpp
    src/physics/transient_electrothermal_3d.cpp
    src/physics/adaptive_transient_electrothermal_3d.cpp
    src/physics/electrode_charge_3d.cpp
    src/physics/floating_electrodes_3d.cpp
    src/physics/floating_conductor_schur_3d.cpp
    src/model/thermal_project.cpp
    src/model/tabulated_thermal_material_3d.cpp
    src/model/oriented_thermal_material_3d.cpp
    src/io/thermal_project.cpp
    src/io/atomic_file.cpp
    src/io/gmsh22_tetrahedral.cpp
    src/io/gmsh_tetrahedral.cpp
    src/io/vtk_legacy_3d.cpp
    src/io/vtk_series.cpp
    src/io/thermal_checkpoint_3d.cpp
    src/io/adaptive_nonlinear_heat_checkpoint_3d.cpp
    src/io/adaptive_electrothermal_checkpoint_3d.cpp
    src/io/adaptive_electrothermal_checkpoint_file_3d.cpp
    src/fem/mesh_refinement_2d.cpp
    src/fem/mesh_refinement_3d.cpp
    src/fem/poisson_1d.cpp
    src/fem/coupled_scalar_diffusion_1d.cpp
    src/fem/poisson_1d_p2.cpp
    src/fem/diffusion_2d.cpp
    src/fem/diffusion_h1_2d.cpp
    src/fem/transient_heat_2d.cpp
    src/fem/adaptive_heat_2d.cpp
    src/fem/error_norms_2d.cpp
    src/fem/error_norms_3d.cpp
    src/fem/nonlinear_diffusion_1d.cpp
    src/fem/h1_space_2d.cpp
)

add_library(TOXAL::Core ALIAS toxal_core)
target_link_libraries(toxal_core PUBLIC Threads::Threads)
if(NOT TOXAL_ENABLE_X86_FMA_IC0)
    set_property(SOURCE src/linalg/ic0_apply_dispatch.cpp APPEND PROPERTY
        COMPILE_DEFINITIONS TOXAL_DISABLE_X86_FMA_IC0)
endif()
target_compile_features(toxal_core PUBLIC cxx_std_20)
target_include_directories(toxal_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
set_target_properties(toxal_core PROPERTIES
    CXX_EXTENSIONS OFF
    EXPORT_NAME Core
    POSITION_INDEPENDENT_CODE ON
)
toxal_enable_warnings(toxal_core)

add_executable(toxal-run apps/toxal-run/main.cpp apps/toxal-run/laminate_sensitivity_cli.cpp)
set_target_properties(toxal-run PROPERTIES EXPORT_NAME Runner)
target_compile_definitions(toxal-run PRIVATE TOXAL_RUN_VERSION="${PROJECT_VERSION}")
if(BUILD_SHARED_LIBS)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        file(RELATIVE_PATH runner_to_library "${CMAKE_INSTALL_FULL_BINDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
        set_property(TARGET toxal-run APPEND PROPERTY INSTALL_RPATH "$ORIGIN/${runner_to_library}")
    elseif(WIN32)
        set_property(TARGET toxal_core PROPERTY WINDOWS_EXPORT_ALL_SYMBOLS ON)
    endif()
endif()
if(MINGW)
    target_link_options(toxal-run PRIVATE -municode)
endif()
target_include_directories(toxal-run PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src/io")
target_link_libraries(toxal-run PRIVATE TOXAL::Core)
toxal_enable_warnings(toxal-run)
toxal_assert_unique_target_sources(toxal-run)

if(TOXAL_BUILD_EXAMPLES)
    add_executable(toxal_coherent_two_port examples/coherent_two_port/main.cpp)
    target_link_libraries(toxal_coherent_two_port PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_coherent_two_port)
    toxal_assert_unique_target_sources(toxal_coherent_two_port)

    add_executable(toxal_planar_photothermal examples/planar_photothermal/main.cpp)
    target_link_libraries(toxal_planar_photothermal PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_planar_photothermal)
    toxal_assert_unique_target_sources(toxal_planar_photothermal)

    add_executable(toxal_poisson_1d examples/poisson_1d/main.cpp)
    target_link_libraries(toxal_poisson_1d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_poisson_1d)

    add_executable(toxal_diffusion_2d examples/diffusion_2d/main.cpp)
    target_link_libraries(toxal_diffusion_2d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_diffusion_2d)

    add_executable(toxal_diffusion_3d examples/diffusion_3d/main.cpp)
    target_link_libraries(toxal_diffusion_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_diffusion_3d)

    add_executable(toxal_adaptive_diffusion_3d examples/adaptive_diffusion_3d/main.cpp)
    target_link_libraries(toxal_adaptive_diffusion_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_diffusion_3d)

    add_executable(toxal_gmsh_diffusion_3d examples/gmsh_diffusion_3d/main.cpp)
    target_link_libraries(toxal_gmsh_diffusion_3d PRIVATE TOXAL::Core)
    set_target_properties(toxal_gmsh_diffusion_3d PROPERTIES EXPORT_NAME GmshDiffusion3D)
    toxal_enable_warnings(toxal_gmsh_diffusion_3d)

    add_executable(toxal_transient_heat_3d examples/transient_heat_3d/main.cpp)
    target_link_libraries(toxal_transient_heat_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_transient_heat_3d)

    add_executable(toxal_fvm_heat_pulses_3d examples/fvm_heat_pulses_3d/main.cpp)
    target_link_libraries(toxal_fvm_heat_pulses_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_heat_pulses_3d)
    toxal_assert_unique_target_sources(toxal_fvm_heat_pulses_3d)
    add_executable(toxal_cartesian_photothermal_3d examples/cartesian_photothermal_3d/main.cpp)
    target_link_libraries(toxal_cartesian_photothermal_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_cartesian_photothermal_3d)
    toxal_assert_unique_target_sources(toxal_cartesian_photothermal_3d)
    if(BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
        set_property(TARGET toxal_fvm_heat_pulses_3d toxal_cartesian_photothermal_3d APPEND PROPERTY
            INSTALL_RPATH "$ORIGIN/${runner_to_library}")
    endif()

    add_executable(toxal_tabulated_thermal_material_3d examples/tabulated_thermal_material_3d/main.cpp)
    target_link_libraries(toxal_tabulated_thermal_material_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_tabulated_thermal_material_3d)

    add_executable(toxal_gmsh_transient_heat_3d examples/gmsh_transient_heat_3d/main.cpp)
    target_link_libraries(toxal_gmsh_transient_heat_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_gmsh_transient_heat_3d)

    add_executable(toxal_electrostatics_3d examples/electrostatics_3d/main.cpp)
    target_link_libraries(toxal_electrostatics_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrostatics_3d)

    add_executable(toxal_electrothermal_3d examples/electrothermal_3d/main.cpp)
    target_link_libraries(toxal_electrothermal_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_3d)

    add_executable(toxal_transient_heat_2d examples/transient_heat_2d/main.cpp)
    target_link_libraries(toxal_transient_heat_2d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_transient_heat_2d)

    add_executable(toxal_transient_flux_2d examples/transient_flux_2d/main.cpp)
    target_link_libraries(toxal_transient_flux_2d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_transient_flux_2d)

    add_executable(toxal_adaptive_heat_2d examples/adaptive_heat_2d/main.cpp)
    target_link_libraries(toxal_adaptive_heat_2d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_heat_2d)

    add_executable(toxal_nonlinear_diffusion_1d examples/nonlinear_diffusion_1d/main.cpp)
    target_link_libraries(toxal_nonlinear_diffusion_1d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_nonlinear_diffusion_1d)

    add_executable(toxal_waveguide_modes_2d examples/waveguide_modes_2d/main.cpp)
    target_link_libraries(toxal_waveguide_modes_2d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_waveguide_modes_2d)

    add_executable(toxal_maxwell_cavity_sparse_3d examples/maxwell_cavity_sparse_3d/main.cpp)
    target_link_libraries(toxal_maxwell_cavity_sparse_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_maxwell_cavity_sparse_3d)
endif()

if(TOXAL_BUILD_TESTS)
    enable_testing()
    add_test(NAME toxal_runner_version COMMAND "${CMAKE_COMMAND}"
        "-DRunner=$<TARGET_FILE:toxal-run>" "-DExpected=${PROJECT_VERSION}"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_runner_version.cmake")
    add_test(NAME toxal_box_vtk_suffix COMMAND "${CMAKE_COMMAND}"
        "-DRunner=$<TARGET_FILE:toxal-run>"
        "-DProject=${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/convecting_wall.toxal"
        "-DWork=${CMAKE_CURRENT_BINARY_DIR}/box-vtk-suffix"
        -P "${CMAKE_CURRENT_SOURCE_DIR}/tests/check_box_vtk_suffix.cmake")
    add_executable(toxal_cartesian_tetra_heat_3d_tests tests/test_main.cpp tests/test_cartesian_tetra_heat_3d.cpp)
    target_include_directories(toxal_cartesian_tetra_heat_3d_tests PRIVATE tests)
    target_link_libraries(toxal_cartesian_tetra_heat_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_cartesian_tetra_heat_3d_tests)
    toxal_assert_unique_target_sources(toxal_cartesian_tetra_heat_3d_tests)
    add_test(NAME toxal_cartesian_tetra_heat_3d_tests COMMAND toxal_cartesian_tetra_heat_3d_tests)

    add_executable(toxal_integrated_cartesian_thermoelastic
        verification/experiments/integrated_cartesian_thermoelastic/cross.cpp)
    target_link_libraries(toxal_integrated_cartesian_thermoelastic PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_integrated_cartesian_thermoelastic)
    toxal_assert_unique_target_sources(toxal_integrated_cartesian_thermoelastic)
    add_test(NAME toxal_integrated_cartesian_thermoelastic
        COMMAND toxal_integrated_cartesian_thermoelastic
        "${CMAKE_CURRENT_BINARY_DIR}/integrated-cartesian-thermoelastic")

    add_executable(toxal_tests
        tests/test_main.cpp
        tests/test_thermal_project.cpp
        tests/test_tabulated_thermal_material_3d.cpp
        tests/test_tabulated_thermal_sensitivity_3d.cpp
        tests/test_oriented_thermal_material_3d.cpp
        tests/test_csr_matrix.cpp
        tests/test_csr_parallel_matvec.cpp
        tests/test_algebraic_multigrid.cpp
        tests/test_conjugate_gradient.cpp
        tests/test_compatible_graph_laplacian.cpp
        tests/test_passive_graph_uniformization.cpp
        tests/test_driven_graph_uniformization.cpp
        tests/test_scheduled_driven_graph.cpp
        tests/test_passive_graph_kron.cpp
        tests/test_passive_graph_sensitivity.cpp
        tests/test_passive_graph_box.cpp
        tests/test_passive_graph_box_partition.cpp
        tests/test_csr_condition_bounds.cpp
        tests/test_reliable_cg_refinement.cpp
        tests/test_verified_gmres.cpp
        tests/test_csr_goal_certificate.cpp
        tests/test_csr_goal_adaptive.cpp
        tests/test_csr_block_response.cpp
        tests/test_passive_graph_identification.cpp
        tests/test_passive_graph_interval_identification.cpp
        tests/test_csr_schur_certificate.cpp
        tests/test_passive_graph_nonlinear.cpp
        tests/test_passive_graph_nonlinear_box.cpp
        tests/test_passive_graph_nonlinear_tightening.cpp
        tests/test_passive_graph_nonlinear_schedule.cpp
        tests/test_generation6_wave3_interactions.cpp
        tests/test_generation7_wave2_interactions.cpp
        tests/test_generation6_wave2_interactions.cpp
        tests/test_incomplete_cholesky.cpp
        tests/test_incomplete_lu.cpp
        tests/test_additive_schwarz.cpp
        tests/test_thermal_conductivity_inverse_3d.cpp
        tests/test_thermal_discrete_certificate_3d.cpp
        tests/test_thermal_conductivity_box_3d.cpp
        tests/test_certified_planar_heat_3d.cpp
        tests/test_maxwell_cavity_audit_3d.cpp
        tests/test_lorentz_dielectric_fit.cpp
        tests/test_passive_dispersion_fit.cpp
        tests/test_adaptive_waveguide_2d.cpp
        tests/test_scalar_cavity_tracking_2d.cpp
        tests/test_equilibrated_flux_3d.cpp
        tests/test_rt1_flux_3d.cpp
        tests/test_recycled_coarse_cg.cpp
        tests/test_partitioned_csr.cpp
        tests/test_scalar_model_uncertainty_1d.cpp
        tests/test_electrothermal_reduced_basis_3d.cpp
        tests/test_shifted_ic0.cpp
        tests/test_shifted_ic0_checkpoint.cpp
        tests/test_bicgstab.cpp
        tests/test_gmres.cpp
        tests/test_sparse_symmetric_eigen.cpp
        tests/test_newton_solver.cpp
        tests/test_poisson_1d.cpp
        tests/test_coupled_scalar_diffusion_1d.cpp
        tests/test_poisson_1d_p2.cpp
        tests/test_diffusion_2d.cpp
        tests/test_fvm_steady_heat_2d.cpp
        tests/test_steady_scalar_transport_1d.cpp
        tests/test_transient_scalar_transport_1d.cpp
        tests/test_transient_scalar_transport_2d.cpp
        tests/test_laminar_planar_channel.cpp
        tests/test_periodic_velocity_projection_2d.cpp
        tests/test_radiative_steady_heat_2d.cpp
        tests/test_radiative_continuation_2d.cpp
        tests/test_fvm_steady_heat_3d.cpp
        tests/test_fvm_conservative_transfer_3d.cpp
        tests/test_fvm_capacity_weighted_transfer_3d.cpp
        tests/test_fvm_transient_heat_2d.cpp
        tests/test_fvm_transient_heat_3d.cpp
        tests/test_fvm_sdirk2_heat_3d.cpp
        tests/test_mesh_topology_3d.cpp
        tests/test_p1_discrepancy_3d.cpp
        tests/test_passive_graph_interval_schedule.cpp
        tests/test_fvm_capacity_projection_error_3d.cpp
        tests/test_passive_graph_gradient_box.cpp
        tests/test_fvm_weighted_cell_operator_3d.cpp
        tests/test_rt1_constitutive_gap_3d.cpp
        tests/test_nonlinear_graph_time_residual.cpp
        tests/test_passive_graph_relaxation.cpp
        tests/test_passive_graph_spectrum.cpp
        tests/test_affine_robin_operator_3d.cpp
        tests/test_passive_graph_harmonic.cpp
        tests/test_affine_residual_envelope.cpp
        tests/test_stationary_robin_quadrature_3d.cpp
        tests/test_certified_affine_envelope.cpp
        tests/test_passive_graph_harmonic_band.cpp
        tests/test_passive_graph_harmonic_goal.cpp
        tests/test_quadratic_defect_3d.cpp
        tests/test_certified_nonlinear_time_residual.cpp
        tests/test_p1_exact_flux_3d.cpp
        tests/test_exact_dorfler_3d.cpp
        tests/test_passive_graph_source_response.cpp
        tests/test_refined_p1_dual_transfer.cpp
        tests/test_passive_graph_energy_gap.cpp
        tests/test_transient_cell_affine_capacity_3d.cpp
        tests/test_affine_tensor_residual_3d.cpp
        tests/test_h1_space_3d.cpp
        tests/test_maxwell_3d.cpp
        tests/test_nedelec_scale_covariance.cpp
        tests/test_maxwell_real_block_builder.cpp
        tests/test_photothermal_3d.cpp
        tests/test_planar_absorption_heat_3d.cpp
        tests/test_planar_photothermal_3d.cpp
        tests/test_planar_transfer_cache_3d.cpp
        tests/test_cartesian_optical_heat_3d.cpp
        tests/test_thermo_optic_3d.cpp
        tests/test_maxwell_power_audit_3d.cpp
        tests/test_maxwell_cavity_3d.cpp
        tests/test_maxwell_cavity_order2_3d.cpp
        tests/test_maxwell_cavity_sparse_3d.cpp
        tests/test_maxwell_cavity_physical_ritz_3d.cpp
        tests/test_waveguide_modes_2d.cpp
        tests/test_waveguide_lightline.cpp
        tests/test_waveguide_mode_tracking_2d.cpp
        tests/test_diffusion_3d.cpp
        tests/test_diffusion_matrix_free_3d.cpp
        tests/test_diffusion_tensor_matrix_free_3d.cpp
        tests/test_diffusion_sensitivity_3d.cpp
        tests/test_thermal_layout_optimization_3d.cpp
        tests/test_diffusion_3d_reduced_constraints.cpp
        tests/test_cell_conduction_3d.cpp
        tests/test_p1_flux_3d.cpp
        tests/test_interior_flux_jumps_3d.cpp
        tests/test_residual_error_estimator_3d.cpp
        tests/test_adaptive_diffusion_3d.cpp
        tests/test_tagged_boundary_flux_3d.cpp
        tests/test_energy_balance_3d.cpp
        tests/test_conservative_face_heat_3d.cpp
        tests/test_linear_elasticity_3d.cpp
        tests/test_thermoelastic_3d.cpp
        tests/test_elasticity_geometry_scale_3d.cpp
        tests/test_electrostatics_3d.cpp
        tests/test_electrostatic_si_defaults_3d.cpp
        tests/test_electrothermal_3d.cpp
        tests/test_thermal_reduced_basis_3d.cpp
        tests/test_electrical_terminal_power_3d.cpp
        tests/test_nonlinear_electrothermal_3d.cpp
        tests/test_electrothermal_aitken.cpp
        tests/test_transient_electrothermal_3d.cpp
        tests/test_floating_electrodes_3d.cpp
        tests/test_floating_conductor_schur_3d.cpp
        tests/test_floating_schur_convergence_3d.cpp
        tests/test_transient_heat_3d.cpp
        tests/test_adaptive_heat_3d.cpp
        tests/test_adaptive_nonlinear_heat_controller_3d.cpp
        tests/test_transient_heat_3d_restart.cpp
        tests/test_thermal_checkpoint_3d.cpp
        tests/test_adaptive_electrothermal_checkpoint_3d.cpp
        tests/test_adaptive_electrothermal_checkpoint_file_3d.cpp
        tests/test_gmsh22_tetrahedral.cpp
        tests/test_gmsh41_tetrahedral.cpp
        tests/test_vtk_legacy_3d.cpp
        tests/test_vtk_series.cpp
        tests/test_transient_heat_3d_streaming.cpp
        tests/test_diffusion_h1_2d.cpp
        tests/test_transient_heat_2d.cpp
        tests/test_adaptive_heat_2d.cpp
        tests/test_error_norms_2d.cpp
        tests/test_error_norms_3d.cpp
        tests/test_mesh_topology_2d.cpp
        tests/test_mesh_refinement_2d.cpp
        tests/test_mesh_refinement_3d.cpp
        tests/test_adaptive_refinement_storage_3d.cpp
        tests/test_adaptive_refinement_multicycle_3d.cpp
        tests/test_nonlinear_diffusion_1d.cpp
        tests/test_scalar_cavity_spectral_order_2d.cpp
        tests/test_h1_space_2d.cpp
    )
    target_include_directories(toxal_tests PRIVATE tests)
    target_link_libraries(toxal_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_tests)
    add_test(NAME toxal_unit_tests COMMAND toxal_tests)

    add_executable(toxal_bicgstab_advection_diffusion
        verification/experiments/verify_bicgstab_advection_diffusion.cpp)
    target_link_libraries(toxal_bicgstab_advection_diffusion PRIVATE toxal_core)
    add_test(NAME toxal_bicgstab_advection_diffusion COMMAND toxal_bicgstab_advection_diffusion)

    add_executable(toxal_thermal_exponential_storage
        verification/experiments/verify_thermal_exponential_storage.cpp)
    target_link_libraries(toxal_thermal_exponential_storage PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_exponential_storage)
    toxal_assert_unique_target_sources(toxal_thermal_exponential_storage)
    add_test(NAME toxal_thermal_exponential_storage COMMAND toxal_thermal_exponential_storage)
    add_test(NAME toxal_thermal_exponential_storage_audit COMMAND toxal_thermal_exponential_storage --audit)
    add_test(NAME toxal_thermal_exponential_storage_integrated COMMAND toxal_thermal_exponential_storage --integrated)
    set_tests_properties(toxal_thermal_exponential_storage_audit
                         toxal_thermal_exponential_storage_integrated PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_thermal_tabulated_storage
        verification/experiments/verify_thermal_tabulated_storage.cpp)
    target_link_libraries(toxal_thermal_tabulated_storage PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_tabulated_storage)
    toxal_assert_unique_target_sources(toxal_thermal_tabulated_storage)
    add_test(NAME toxal_thermal_tabulated_storage COMMAND toxal_thermal_tabulated_storage)
    set_tests_properties(toxal_thermal_tabulated_storage PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_profile COMMAND toxal_thermal_tabulated_storage 4 --profile)
    set_tests_properties(toxal_thermal_tabulated_storage_profile PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_oriented COMMAND toxal_thermal_tabulated_storage 4 --oriented)
    set_tests_properties(toxal_thermal_tabulated_storage_oriented PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_mixed_oriented COMMAND toxal_thermal_tabulated_storage 4 --mixed-oriented)
    set_tests_properties(toxal_thermal_tabulated_storage_mixed_oriented PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_varying_tensor COMMAND toxal_thermal_tabulated_storage 4 --varying-tensor)
    set_tests_properties(toxal_thermal_tabulated_storage_varying_tensor PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_curved_tensor COMMAND toxal_thermal_tabulated_storage 4 --curved-tensor)
    set_tests_properties(toxal_thermal_tabulated_storage_curved_tensor PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_hybrid_capacity COMMAND toxal_thermal_tabulated_storage 4 --compare-capacity)
    set_tests_properties(toxal_thermal_tabulated_storage_hybrid_capacity PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_tabulated_storage_dense_fallback
        COMMAND toxal_thermal_tabulated_storage 8 --dense-compare-capacity)
    set_tests_properties(toxal_thermal_tabulated_storage_dense_fallback PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_thermal_tabulated_intervals
        verification/experiments/verify_thermal_tabulated_intervals.cpp)
    target_link_libraries(toxal_thermal_tabulated_intervals PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_tabulated_intervals)
    toxal_assert_unique_target_sources(toxal_thermal_tabulated_intervals)
    add_test(NAME toxal_thermal_tabulated_intervals COMMAND toxal_thermal_tabulated_intervals)
    add_test(NAME toxal_thermal_tabulated_intervals_grouped
        COMMAND toxal_thermal_tabulated_intervals 4096 --compare-grouped)
    set_tests_properties(toxal_thermal_tabulated_intervals_grouped PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    set_tests_properties(toxal_thermal_tabulated_intervals PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_thermal_grouped_nonmonotone
        verification/experiments/verify_thermal_grouped_nonmonotone.cpp)
    target_link_libraries(toxal_thermal_grouped_nonmonotone PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_grouped_nonmonotone)
    toxal_assert_unique_target_sources(toxal_thermal_grouped_nonmonotone)
    add_test(NAME toxal_thermal_grouped_nonmonotone COMMAND toxal_thermal_grouped_nonmonotone)
    set_tests_properties(toxal_thermal_grouped_nonmonotone PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_grouped_nonmonotone_affine
        COMMAND toxal_thermal_grouped_nonmonotone 4 --affine)
    set_tests_properties(toxal_thermal_grouped_nonmonotone_affine PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_grouped_nonmonotone_offgrid
        COMMAND toxal_thermal_grouped_nonmonotone 3 --offgrid)
    set_tests_properties(toxal_thermal_grouped_nonmonotone_offgrid PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_grouped_nonmonotone_split_aligned
        COMMAND toxal_thermal_grouped_nonmonotone 4 --split-aligned)
    set_tests_properties(toxal_thermal_grouped_nonmonotone_split_aligned PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_thermal_grouped_nonmonotone_cross_flux
        COMMAND toxal_thermal_grouped_nonmonotone 4 --cross-flux-control)
    set_tests_properties(toxal_thermal_grouped_nonmonotone_cross_flux PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_thermal_oriented_nonaffine
        verification/experiments/verify_thermal_oriented_nonaffine.cpp)
    target_link_libraries(toxal_thermal_oriented_nonaffine PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_oriented_nonaffine)
    toxal_assert_unique_target_sources(toxal_thermal_oriented_nonaffine)
    add_test(NAME toxal_thermal_oriented_nonaffine COMMAND toxal_thermal_oriented_nonaffine)

    add_executable(toxal_thermal_m2_enthalpy
        verification/experiments/verify_thermal_m2_enthalpy.cpp)
    target_link_libraries(toxal_thermal_m2_enthalpy PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_thermal_m2_enthalpy)
    toxal_assert_unique_target_sources(toxal_thermal_m2_enthalpy)
    add_test(NAME toxal_thermal_m2_enthalpy COMMAND toxal_thermal_m2_enthalpy)
    set_tests_properties(toxal_thermal_m2_enthalpy PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_nonlinear_tensor_shape_3d
        verification/experiments/verify_nonlinear_tensor_shape_3d.cpp)
    target_link_libraries(toxal_nonlinear_tensor_shape_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_nonlinear_tensor_shape_3d)
    toxal_assert_unique_target_sources(toxal_nonlinear_tensor_shape_3d)
    add_test(NAME toxal_nonlinear_tensor_shape_3d COMMAND toxal_nonlinear_tensor_shape_3d)
    set_tests_properties(toxal_nonlinear_tensor_shape_3d PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_nonlinear_tensor_shape_adaptive_3d
        COMMAND toxal_nonlinear_tensor_shape_3d --adaptive)
    set_tests_properties(toxal_nonlinear_tensor_shape_adaptive_3d PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_quadratic_conductivity_3d
        verification/experiments/verify_quadratic_conductivity_3d.cpp)
    target_link_libraries(toxal_quadratic_conductivity_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_quadratic_conductivity_3d)
    toxal_assert_unique_target_sources(toxal_quadratic_conductivity_3d)
    add_test(NAME toxal_quadratic_conductivity_3d COMMAND toxal_quadratic_conductivity_3d)
    set_tests_properties(toxal_quadratic_conductivity_3d PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_adaptive_mixed_tensor_heat_3d
        verification/experiments/verify_adaptive_mixed_tensor_heat_3d.cpp)
    target_link_libraries(toxal_adaptive_mixed_tensor_heat_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_mixed_tensor_heat_3d)
    toxal_assert_unique_target_sources(toxal_adaptive_mixed_tensor_heat_3d)
    add_test(NAME toxal_adaptive_mixed_tensor_heat_3d COMMAND toxal_adaptive_mixed_tensor_heat_3d)
    set_tests_properties(toxal_adaptive_mixed_tensor_heat_3d PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_adaptive_space_time_tensor
        verification/experiments/verify_adaptive_space_time_tensor.cpp)
    target_link_libraries(toxal_adaptive_space_time_tensor PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_space_time_tensor)
    toxal_assert_unique_target_sources(toxal_adaptive_space_time_tensor)
    foreach(mode IN ITEMS full frozen diagonal)
        add_test(NAME toxal_adaptive_space_time_tensor_${mode}
            COMMAND toxal_adaptive_space_time_tensor 8 ${mode})
        set_tests_properties(toxal_adaptive_space_time_tensor_${mode}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME toxal_transient_space_time_tensor_phase_profile
        COMMAND toxal_adaptive_space_time_tensor 8 full fixed-profile)
    set_tests_properties(toxal_transient_space_time_tensor_phase_profile
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    foreach(preconditioner IN ITEMS jacobi ic0)
        add_test(NAME toxal_transient_space_time_tensor_cg_${preconditioner}
            COMMAND toxal_adaptive_space_time_tensor 8 full fixed-profile ${preconditioner})
        set_tests_properties(toxal_transient_space_time_tensor_cg_${preconditioner}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME toxal_adaptive_space_time_tensor_cg_ic0
        COMMAND toxal_adaptive_space_time_tensor 8 full adaptive-profile ic0)
    set_tests_properties(toxal_adaptive_space_time_tensor_cg_ic0
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_test(NAME toxal_adaptive_space_time_tensor_cache_release
        COMMAND toxal_adaptive_space_time_tensor 8 full adaptive-profile ic0 release)
    set_tests_properties(toxal_adaptive_space_time_tensor_cache_release
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_adaptive_space_time_convergence
        verification/experiments/verify_adaptive_space_time_convergence.cpp)
    target_link_libraries(toxal_adaptive_space_time_convergence PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_space_time_convergence)
    toxal_assert_unique_target_sources(toxal_adaptive_space_time_convergence)
    add_test(NAME toxal_adaptive_space_time_convergence
        COMMAND toxal_adaptive_space_time_convergence convergence)
    set_tests_properties(toxal_adaptive_space_time_convergence
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_ic0_deferred_overflow
        verification/experiments/verify_ic0_deferred_overflow.cpp)
    target_link_libraries(toxal_ic0_deferred_overflow PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_ic0_deferred_overflow)
    toxal_assert_unique_target_sources(toxal_ic0_deferred_overflow)
    add_test(NAME toxal_ic0_deferred_overflow COMMAND toxal_ic0_deferred_overflow)
    set_tests_properties(toxal_ic0_deferred_overflow PROPERTIES LABELS thermal_m2 TIMEOUT 30)

    add_executable(toxal_tensor_spatial_convergence
        verification/experiments/verify_tensor_spatial_convergence.cpp)
    target_link_libraries(toxal_tensor_spatial_convergence PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_tensor_spatial_convergence)
    toxal_assert_unique_target_sources(toxal_tensor_spatial_convergence)
    add_test(NAME toxal_tensor_spatial_convergence COMMAND toxal_tensor_spatial_convergence)
    set_tests_properties(toxal_tensor_spatial_convergence PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_dynamic_capacity_quadrature
        verification/experiments/verify_dynamic_capacity_quadrature.cpp)
    target_link_libraries(toxal_dynamic_capacity_quadrature PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_dynamic_capacity_quadrature)
    toxal_assert_unique_target_sources(toxal_dynamic_capacity_quadrature)
    add_test(NAME toxal_dynamic_capacity_quadrature COMMAND toxal_dynamic_capacity_quadrature)
    set_tests_properties(toxal_dynamic_capacity_quadrature
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_spacetime_storage
        verification/experiments/verify_spacetime_storage.cpp)
    target_link_libraries(toxal_spacetime_storage PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_spacetime_storage)
    toxal_assert_unique_target_sources(toxal_spacetime_storage)
    add_test(NAME toxal_spacetime_storage COMMAND toxal_spacetime_storage)
    set_tests_properties(toxal_spacetime_storage
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_spacetime_storage_quadratic
        COMMAND toxal_spacetime_storage quadratic compact)
    set_tests_properties(toxal_spacetime_storage_quadratic
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_spacetime_storage_temporal
        COMMAND toxal_spacetime_storage temporal compact)
    set_tests_properties(toxal_spacetime_storage_temporal
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_spacetime_storage_temporal_adaptive
        COMMAND toxal_spacetime_storage temporal-adaptive compact)
    set_tests_properties(toxal_spacetime_storage_temporal_adaptive
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME toxal_spacetime_storage_temporal_rounded
        COMMAND toxal_spacetime_storage temporal-rounded compact)
    set_tests_properties(toxal_spacetime_storage_temporal_rounded
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_adaptive_cubic_time
        verification/experiments/verify_adaptive_cubic_time.cpp)
    target_link_libraries(toxal_adaptive_cubic_time PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_cubic_time)
    toxal_assert_unique_target_sources(toxal_adaptive_cubic_time)
    foreach(scheme IN ITEMS cn be)
        add_test(NAME toxal_adaptive_cubic_time_${scheme} COMMAND toxal_adaptive_cubic_time ${scheme})
        set_tests_properties(toxal_adaptive_cubic_time_${scheme}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    foreach(scheme IN ITEMS cn be)
        add_test(NAME toxal_adaptive_cubic_time_${scheme}_ic0
            COMMAND toxal_adaptive_cubic_time ${scheme} ic0)
        set_tests_properties(toxal_adaptive_cubic_time_${scheme}_ic0
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME toxal_adaptive_cubic_time_be_cache_release
        COMMAND toxal_adaptive_cubic_time be ic0 release)
    set_tests_properties(toxal_adaptive_cubic_time_be_cache_release
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_test(NAME toxal_adaptive_cubic_time_be_release_both
        COMMAND toxal_adaptive_cubic_time be ic0 release-both)
    set_tests_properties(toxal_adaptive_cubic_time_be_release_both
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(toxal_adaptive_material_routes
        verification/experiments/profile_adaptive_material_routes.cpp)
    target_link_libraries(toxal_adaptive_material_routes PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_material_routes)
    toxal_assert_unique_target_sources(toxal_adaptive_material_routes)
    foreach(route IN ITEMS ss sd ds dd)
        add_test(NAME toxal_adaptive_material_route_${route}
            COMMAND toxal_adaptive_material_routes 8 ${route})
        set_tests_properties(toxal_adaptive_material_route_${route}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_executable(toxal_fvm_layered_transient_3d
        verification/experiments/verify_fvm_layered_transient_3d.cpp)
    target_link_libraries(toxal_fvm_layered_transient_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_layered_transient_3d)
    toxal_assert_unique_target_sources(toxal_fvm_layered_transient_3d)
    foreach(mode IN ITEMS cn be wrong-wall capped)
        add_test(NAME toxal_fvm_layered_transient_3d_${mode}
            COMMAND toxal_fvm_layered_transient_3d 8 ${mode})
        set_tests_properties(toxal_fvm_layered_transient_3d_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()

    add_test(NAME toxal_fvm_layered_transient_3d_cn_cache5
        COMMAND toxal_fvm_layered_transient_3d 8 cn 5)
    set_tests_properties(toxal_fvm_layered_transient_3d_cn_cache5
        PROPERTIES LABELS thermal_fvm TIMEOUT 120)

    add_executable(toxal_fvm_layered_orthotropic_heat_3d
        verification/experiments/verify_fvm_layered_orthotropic_heat_3d.cpp)
    target_link_libraries(toxal_fvm_layered_orthotropic_heat_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_layered_orthotropic_heat_3d)
    toxal_assert_unique_target_sources(toxal_fvm_layered_orthotropic_heat_3d)
    foreach(mode IN ITEMS mg ic0 capped)
        add_test(NAME toxal_fvm_layered_orthotropic_heat_3d_${mode}
            COMMAND toxal_fvm_layered_orthotropic_heat_3d 8 ${mode})
        set_tests_properties(toxal_fvm_layered_orthotropic_heat_3d_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()
    foreach(mode IN ITEMS mg ic0 capped)
        add_test(NAME toxal_fvm_layered_orthotropic_heat_3d_profile_${mode}
            COMMAND toxal_fvm_layered_orthotropic_heat_3d 8 ${mode} --profile)
        set_tests_properties(toxal_fvm_layered_orthotropic_heat_3d_profile_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()

    add_executable(toxal_fvm_steady_warm_start_3d
        verification/experiments/verify_fvm_steady_warm_start_3d.cpp)
    target_link_libraries(toxal_fvm_steady_warm_start_3d PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_steady_warm_start_3d)
    toxal_assert_unique_target_sources(toxal_fvm_steady_warm_start_3d)
    add_test(NAME toxal_fvm_steady_warm_start_3d COMMAND toxal_fvm_steady_warm_start_3d 12 cold-first)
    add_test(NAME toxal_fvm_steady_warm_start_3d_profile
        COMMAND toxal_fvm_steady_warm_start_3d 12 warm-first --profile)
    set_tests_properties(toxal_fvm_steady_warm_start_3d_profile PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    set_tests_properties(toxal_fvm_steady_warm_start_3d PROPERTIES LABELS thermal_fvm TIMEOUT 120)

    add_executable(toxal_fvm_wall_heat_3d_reference
        verification/experiments/verify_fvm_wall_heat_3d.cpp)
    target_link_libraries(toxal_fvm_wall_heat_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_wall_heat_3d_reference)
    toxal_assert_unique_target_sources(toxal_fvm_wall_heat_3d_reference)
    add_test(NAME toxal_fvm_wall_heat_3d_reference COMMAND toxal_fvm_wall_heat_3d_reference 16)
    add_test(NAME toxal_fvm_wall_heat_3d_independent_reference
        COMMAND toxal_fvm_wall_heat_3d_reference 16 --independent)

    add_executable(toxal_fvm_adaptive_storage_3d_reference
        verification/experiments/verify_fvm_adaptive_storage_3d.cpp)
    target_link_libraries(toxal_fvm_adaptive_storage_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_adaptive_storage_3d_reference)
    toxal_assert_unique_target_sources(toxal_fvm_adaptive_storage_3d_reference)
    add_test(NAME toxal_fvm_adaptive_storage_3d_reference COMMAND toxal_fvm_adaptive_storage_3d_reference 12)

    add_executable(toxal_fvm_cell_transfer_3d_reference
        verification/experiments/verify_fvm_cell_transfer_3d.cpp)
    target_link_libraries(toxal_fvm_cell_transfer_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_fvm_cell_transfer_3d_reference)
    toxal_assert_unique_target_sources(toxal_fvm_cell_transfer_3d_reference)
    add_test(NAME toxal_fvm_cell_transfer_3d_reference COMMAND toxal_fvm_cell_transfer_3d_reference)

    add_executable(toxal_cartesian_optical_heat_3d_reference
        verification/experiments/verify_cartesian_optical_heat_3d.cpp)
    target_link_libraries(toxal_cartesian_optical_heat_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_cartesian_optical_heat_3d_reference)
    toxal_assert_unique_target_sources(toxal_cartesian_optical_heat_3d_reference)
    add_test(NAME toxal_cartesian_optical_heat_3d_reference COMMAND toxal_cartesian_optical_heat_3d_reference)

    add_executable(toxal_csr_triplet_assembly_reference
        verification/experiments/verify_csr_triplet_assembly.cpp)
    target_link_libraries(toxal_csr_triplet_assembly_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_csr_triplet_assembly_reference)
    toxal_assert_unique_target_sources(toxal_csr_triplet_assembly_reference)
    add_test(NAME toxal_csr_triplet_assembly_ordered COMMAND toxal_csr_triplet_assembly_reference ordered)
    add_test(NAME toxal_csr_triplet_assembly_scrambled COMMAND toxal_csr_triplet_assembly_reference scrambled)

    add_executable(toxal_elastic_reactions_3d_reference
        verification/experiments/verify_elastic_reactions_3d.cpp)
    target_link_libraries(toxal_elastic_reactions_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_elastic_reactions_3d_reference)
    toxal_assert_unique_target_sources(toxal_elastic_reactions_3d_reference)
    add_test(NAME toxal_elastic_reactions_3d_reference COMMAND toxal_elastic_reactions_3d_reference)
    add_test(NAME toxal_elastic_sliding_3d_reference COMMAND toxal_elastic_reactions_3d_reference --sliding)
    add_test(NAME toxal_elastic_settlement_3d_reference COMMAND toxal_elastic_reactions_3d_reference --sliding --settlement)

    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        add_executable(toxal_periodic_velocity_projection_2d_probe tests/verification/periodic_velocity_projection_2d_probe.cpp)
        target_link_libraries(toxal_periodic_velocity_projection_2d_probe PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_periodic_velocity_projection_2d_probe)
        add_test(NAME toxal_periodic_velocity_projection_2d_oracle
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/periodic_velocity_projection_2d_oracle.py"
                $<TARGET_FILE:toxal_periodic_velocity_projection_2d_probe>
                "${CMAKE_CURRENT_BINARY_DIR}/periodic_velocity_projection_2d_oracle")
        add_executable(toxal_laminar_planar_channel_probe tests/verification/laminar_planar_channel_probe.cpp)
        target_link_libraries(toxal_laminar_planar_channel_probe PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_laminar_planar_channel_probe)
        add_test(NAME toxal_laminar_planar_channel_oracle
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/laminar_planar_channel_oracle.py"
                $<TARGET_FILE:toxal_laminar_planar_channel_probe>
                "${CMAKE_CURRENT_BINARY_DIR}/laminar_planar_channel_oracle")
        add_executable(toxal_transient_scalar_transport_2d_probe tests/verification/transient_scalar_transport_2d_probe.cpp)
        target_link_libraries(toxal_transient_scalar_transport_2d_probe PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_transient_scalar_transport_2d_probe)
        add_test(NAME toxal_transient_scalar_transport_2d_oracle
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/transient_scalar_transport_2d_oracle.py"
                $<TARGET_FILE:toxal_transient_scalar_transport_2d_probe>
                "${CMAKE_CURRENT_BINARY_DIR}/transient_scalar_transport_2d_oracle")
        add_executable(toxal_transient_scalar_transport_1d_probe tests/verification/transient_scalar_transport_1d_probe.cpp)
        target_link_libraries(toxal_transient_scalar_transport_1d_probe PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_transient_scalar_transport_1d_probe)
        add_test(NAME toxal_transient_scalar_transport_1d_oracle
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/transient_scalar_transport_1d_oracle.py"
                $<TARGET_FILE:toxal_transient_scalar_transport_1d_probe>
                "${CMAKE_CURRENT_BINARY_DIR}/transient_scalar_transport_1d_oracle")
        add_executable(toxal_scalar_transport_1d_probe tests/verification/scalar_transport_1d_probe.cpp)
        target_link_libraries(toxal_scalar_transport_1d_probe PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_scalar_transport_1d_probe)
        add_test(NAME toxal_scalar_transport_1d_oracle
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/verification/scalar_transport_1d_oracle.py"
                $<TARGET_FILE:toxal_scalar_transport_1d_probe>
                "${CMAKE_CURRENT_BINARY_DIR}/scalar_transport_1d_oracle")
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            add_test(NAME toxal_thermal_m1_preflight_only
                COMMAND "${Python3_EXECUTABLE}" -B
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_thermal_m1_preflight.py")
            set_tests_properties(toxal_thermal_m1_preflight_only PROPERTIES LABELS thermal_m1 TIMEOUT 30)
        endif()
        add_test(NAME toxal_thermal_m1_evidence_rollup
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_summarize_thermal_m1_runs.py")
        set_tests_properties(toxal_thermal_m1_evidence_rollup PROPERTIES LABELS thermal_m1 TIMEOUT 30)
        add_test(NAME toxal_thermal_scale30_evidence
            COMMAND "${Python3_EXECUTABLE}" -B
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_verify_scale30_repeat.py")
        set_tests_properties(toxal_thermal_scale30_evidence PROPERTIES LABELS thermal_scale TIMEOUT 30)
        add_test(NAME toxal_thermal_m2_analytical_oracle
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_thermal_m2_reference.py")
        set_tests_properties(toxal_thermal_m2_analytical_oracle PROPERTIES LABELS thermal_m2 TIMEOUT 30)
        add_executable(toxal_tensor_checkpoint_restart
            verification/experiments/verify_tensor_checkpoint_restart.cpp)
        target_link_libraries(toxal_tensor_checkpoint_restart PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_tensor_checkpoint_restart)
        toxal_assert_unique_target_sources(toxal_tensor_checkpoint_restart)
        add_test(NAME toxal_tensor_checkpoint_restart
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_tensor_checkpoint_restart.py"
                "$<TARGET_FILE:toxal_tensor_checkpoint_restart>")
        set_tests_properties(toxal_tensor_checkpoint_restart PROPERTIES LABELS thermal_m2 TIMEOUT 120)
        add_executable(toxal_dynamic_capacity_checkpoint_restart
            verification/experiments/verify_tensor_checkpoint_restart.cpp)
        target_compile_definitions(toxal_dynamic_capacity_checkpoint_restart
            PRIVATE TOXAL_RESTART_CUBIC_CAPACITY)
        target_link_libraries(toxal_dynamic_capacity_checkpoint_restart PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_dynamic_capacity_checkpoint_restart)
        toxal_assert_unique_target_sources(toxal_dynamic_capacity_checkpoint_restart)
        add_test(NAME toxal_dynamic_capacity_checkpoint_restart
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_tensor_checkpoint_restart.py"
                "$<TARGET_FILE:toxal_dynamic_capacity_checkpoint_restart>" 8
                "$<TARGET_FILE:toxal_tensor_checkpoint_restart>")
        set_tests_properties(toxal_dynamic_capacity_checkpoint_restart PROPERTIES LABELS thermal_m2 TIMEOUT 120)
        add_executable(toxal_adaptive_nonlinear_restart_3d
            verification/experiments/verify_adaptive_nonlinear_restart_3d.cpp)
        target_link_libraries(toxal_adaptive_nonlinear_restart_3d PRIVATE TOXAL::Core)
        toxal_enable_warnings(toxal_adaptive_nonlinear_restart_3d)
        toxal_assert_unique_target_sources(toxal_adaptive_nonlinear_restart_3d)
        add_test(NAME toxal_adaptive_nonlinear_restart_3d
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_adaptive_nonlinear_restart_3d.py"
                "$<TARGET_FILE:toxal_adaptive_nonlinear_restart_3d>")
        add_test(NAME toxal_laminate_sensitivity_cli
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_laminate_sensitivity_cli.py"
            "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/laminate/two_phase.thermal-laminate")
        add_test(NAME toxal_mesh_inspection
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_mesh_inspection.py"
            "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
        add_test(NAME toxal_mesh_steady_reference
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_mesh_steady.py"
            "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh")
        foreach(suite wall generated persistence)
            add_test(NAME toxal_thermal_project_${suite}
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
                "${suite}" "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/convecting_wall.toxal")
        endforeach()
        add_test(NAME toxal_thermal_project_cube
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            cube "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/internally_heated_cube.toxal")
        add_test(NAME toxal_thermal_project_anisotropic
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            anisotropic "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/anisotropic_wall.toxal")
        add_test(NAME toxal_thermal_project_heated_films
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            heated-films "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/convecting_wall.toxal")
        add_test(NAME toxal_thermal_project_nonuniform_robin
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_nonuniform_robin.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_mixed_face_reactions
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_mixed_face_reactions.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_fixed_face_reactions
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_fixed_face_reactions.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_heated_plate
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_heated_plate.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_signed_sink
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/benchmark_signed_sink.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_fourier_field
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_fourier.py"
            "$<TARGET_FILE:toxal-run>" --self-test)
        add_test(NAME toxal_thermal_project_axis_permutation
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_axis_permutation.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_dimensional_similarity
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_dimensional_similarity.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_conductivity_sweep
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_conductivity_sweep.py"
                "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/convecting_wall.toxal")
        add_test(NAME toxal_thermal_project_film_sweep
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_film_sweep.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_source_sweep
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_source_sweep.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_centered_solve
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_centered_thermal_solve.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_offset_heat_ledger
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_offset_heat_ledger.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_reciprocity
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_reciprocity.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_preconditioner_agreement
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_preconditioner_agreement.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_load_superposition
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_load_superposition.py"
            "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_temperature_envelope
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_temperature_envelope.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_variational_stationarity
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_variational_stationarity.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_film_regimes
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_box_film_regimes.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_film_role_switch
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_film_role_switch.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_tensor_two_film
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_tensor_two_film.py"
                "$<TARGET_FILE:toxal-run>")
        add_test(NAME toxal_thermal_project_two_film
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            two-film "$<TARGET_FILE:toxal-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/anisotropic_wall.toxal")
    endif()
    add_executable(toxal_optics_small_index_tests tests/test_optical_small_index_transfer.cpp)
    target_link_libraries(toxal_optics_small_index_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optics_small_index_tests)
    toxal_assert_unique_target_sources(toxal_optics_small_index_tests)
    add_test(NAME toxal_optics_small_index_tests COMMAND toxal_optics_small_index_tests)

    add_executable(toxal_optical_log_stack_tests tests/test_optical_log_stack.cpp)
    target_link_libraries(toxal_optical_log_stack_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_log_stack_tests)
    toxal_assert_unique_target_sources(toxal_optical_log_stack_tests)
    add_test(NAME toxal_optical_log_stack_tests COMMAND toxal_optical_log_stack_tests)
    add_executable(toxal_optical_oblique_layer_absorption_log_tests tests/test_optical_oblique_layer_absorption_log.cpp)
    target_link_libraries(toxal_optical_oblique_layer_absorption_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_oblique_layer_absorption_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_oblique_layer_absorption_log_tests)
    add_test(NAME toxal_optical_oblique_layer_absorption_log_tests COMMAND toxal_optical_oblique_layer_absorption_log_tests)
    add_executable(toxal_optical_oblique_log_sensitivity_tests tests/test_optical_oblique_log_sensitivity.cpp)
    target_link_libraries(toxal_optical_oblique_log_sensitivity_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_oblique_log_sensitivity_tests)
    toxal_assert_unique_target_sources(toxal_optical_oblique_log_sensitivity_tests)
    add_test(NAME toxal_optical_oblique_log_sensitivity_tests COMMAND toxal_optical_oblique_log_sensitivity_tests)
    add_executable(toxal_optical_log_frequency_sensitivity_tests tests/test_optical_log_frequency_sensitivity.cpp)
    target_link_libraries(toxal_optical_log_frequency_sensitivity_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_log_frequency_sensitivity_tests)
    toxal_assert_unique_target_sources(toxal_optical_log_frequency_sensitivity_tests)
    add_test(NAME toxal_optical_log_frequency_sensitivity_tests COMMAND toxal_optical_log_frequency_sensitivity_tests)
    add_executable(toxal_optical_coherent_absorption_tests tests/test_optical_coherent_absorption.cpp)
    target_link_libraries(toxal_optical_coherent_absorption_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_coherent_absorption_tests)
    toxal_assert_unique_target_sources(toxal_optical_coherent_absorption_tests)
    add_test(NAME toxal_optical_coherent_absorption_tests COMMAND toxal_optical_coherent_absorption_tests)
    add_executable(toxal_optical_incoherent_transport_tests tests/test_optical_incoherent_transport.cpp)
    target_link_libraries(toxal_optical_incoherent_transport_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_incoherent_transport_tests)
    toxal_assert_unique_target_sources(toxal_optical_incoherent_transport_tests)
    add_test(NAME toxal_optical_incoherent_transport_tests COMMAND toxal_optical_incoherent_transport_tests)

    add_executable(toxal_optical_repeated_stack_log_tests tests/test_optical_repeated_stack_log.cpp)
    target_link_libraries(toxal_optical_repeated_stack_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_repeated_stack_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_repeated_stack_log_tests)
    add_test(NAME toxal_optical_repeated_stack_log_tests COMMAND toxal_optical_repeated_stack_log_tests)

    add_executable(toxal_optical_uniaxial_log_stack_tests tests/test_optical_uniaxial_log_stack.cpp)
    target_link_libraries(toxal_optical_uniaxial_log_stack_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_uniaxial_log_stack_tests)
    toxal_assert_unique_target_sources(toxal_optical_uniaxial_log_stack_tests)
    add_test(NAME toxal_optical_uniaxial_log_stack_tests COMMAND toxal_optical_uniaxial_log_stack_tests)

    add_executable(toxal_optical_graded_stack_tests tests/test_optical_graded_stack.cpp)
    target_link_libraries(toxal_optical_graded_stack_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_graded_stack_tests)
    toxal_assert_unique_target_sources(toxal_optical_graded_stack_tests)
    add_test(NAME toxal_optical_graded_stack_tests COMMAND toxal_optical_graded_stack_tests)

    add_executable(toxal_optical_diffuse_angular_transport_tests tests/test_optical_diffuse_angular_transport.cpp)
    target_link_libraries(toxal_optical_diffuse_angular_transport_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_diffuse_angular_transport_tests)
    toxal_assert_unique_target_sources(toxal_optical_diffuse_angular_transport_tests)
    add_test(NAME toxal_optical_diffuse_angular_transport_tests COMMAND toxal_optical_diffuse_angular_transport_tests)

    add_executable(toxal_optical_conductive_sheet_stack_tests tests/test_optical_conductive_sheet_stack.cpp)
    target_link_libraries(toxal_optical_conductive_sheet_stack_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_conductive_sheet_stack_tests)
    toxal_assert_unique_target_sources(toxal_optical_conductive_sheet_stack_tests)
    add_test(NAME toxal_optical_conductive_sheet_stack_tests COMMAND toxal_optical_conductive_sheet_stack_tests)

    add_executable(toxal_optical_circular_polarization_log_tests tests/test_optical_circular_polarization_log.cpp)
    target_link_libraries(toxal_optical_circular_polarization_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_circular_polarization_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_circular_polarization_log_tests)
    add_test(NAME toxal_optical_circular_polarization_log_tests COMMAND toxal_optical_circular_polarization_log_tests)

    add_executable(toxal_optical_rotated_birefringent_log_tests tests/test_optical_rotated_birefringent_log.cpp)
    target_link_libraries(toxal_optical_rotated_birefringent_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_rotated_birefringent_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_rotated_birefringent_log_tests)
    add_test(NAME toxal_optical_rotated_birefringent_log_tests COMMAND toxal_optical_rotated_birefringent_log_tests)

    add_executable(toxal_optical_spectral_band_tests tests/test_optical_spectral_band.cpp)
    target_link_libraries(toxal_optical_spectral_band_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_spectral_band_tests)
    toxal_assert_unique_target_sources(toxal_optical_spectral_band_tests)
    add_test(NAME toxal_optical_spectral_band_tests COMMAND toxal_optical_spectral_band_tests)

    add_executable(toxal_anisotropic_laminate_energy_sensitivity_tests tests/test_anisotropic_laminate_energy_sensitivity.cpp)
    target_link_libraries(toxal_anisotropic_laminate_energy_sensitivity_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_anisotropic_laminate_energy_sensitivity_tests)
    toxal_assert_unique_target_sources(toxal_anisotropic_laminate_energy_sensitivity_tests)
    add_test(NAME toxal_anisotropic_laminate_energy_sensitivity_tests COMMAND toxal_anisotropic_laminate_energy_sensitivity_tests)

    add_executable(toxal_anisotropic_laminate_static_tests tests/test_anisotropic_laminate_static.cpp)
    target_link_libraries(toxal_anisotropic_laminate_static_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_anisotropic_laminate_static_tests)
    toxal_assert_unique_target_sources(toxal_anisotropic_laminate_static_tests)
    add_test(NAME toxal_anisotropic_laminate_static_tests COMMAND toxal_anisotropic_laminate_static_tests)

    add_executable(toxal_optical_complex_bloch_log_tests tests/test_optical_complex_bloch_log.cpp)
    target_link_libraries(toxal_optical_complex_bloch_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_complex_bloch_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_complex_bloch_log_tests)
    add_test(NAME toxal_optical_complex_bloch_log_tests COMMAND toxal_optical_complex_bloch_log_tests)

    add_executable(toxal_optical_oblique_log_stack_tests tests/test_optical_oblique_log_stack.cpp)
    target_link_libraries(toxal_optical_oblique_log_stack_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_oblique_log_stack_tests)
    toxal_assert_unique_target_sources(toxal_optical_oblique_log_stack_tests)
    add_test(NAME toxal_optical_oblique_log_stack_tests COMMAND toxal_optical_oblique_log_stack_tests)

    add_executable(toxal_optical_log_sensitivity_tests tests/test_optical_log_sensitivity.cpp)
    target_link_libraries(toxal_optical_log_sensitivity_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_log_sensitivity_tests)
    toxal_assert_unique_target_sources(toxal_optical_log_sensitivity_tests)
    add_test(NAME toxal_optical_log_sensitivity_tests COMMAND toxal_optical_log_sensitivity_tests)

    add_executable(toxal_optical_layer_absorption_log_tests tests/test_optical_layer_absorption_log.cpp)
    target_link_libraries(toxal_optical_layer_absorption_log_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_layer_absorption_log_tests)
    toxal_assert_unique_target_sources(toxal_optical_layer_absorption_log_tests)
    add_test(NAME toxal_optical_layer_absorption_log_tests COMMAND toxal_optical_layer_absorption_log_tests)

    add_executable(toxal_optics_reference_tests tests/test_optics_reference.cpp)
    target_link_libraries(toxal_optics_reference_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optics_reference_tests)
    toxal_assert_unique_target_sources(toxal_optics_reference_tests)
    add_test(NAME toxal_optics_reference_tests COMMAND toxal_optics_reference_tests)
    add_executable(toxal_optical_stack_batch_tests tests/test_optical_stack_batch.cpp)
    target_link_libraries(toxal_optical_stack_batch_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_stack_batch_tests)
    toxal_assert_unique_target_sources(toxal_optical_stack_batch_tests)
    add_test(NAME toxal_optical_stack_batch_tests COMMAND toxal_optical_stack_batch_tests)
    add_executable(toxal_semiconductor_poisson_1d_tests tests/test_semiconductor_poisson_1d.cpp)
    target_link_libraries(toxal_semiconductor_poisson_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_semiconductor_poisson_1d_tests)
    toxal_assert_unique_target_sources(toxal_semiconductor_poisson_1d_tests)
    add_test(NAME toxal_semiconductor_poisson_1d_tests COMMAND toxal_semiconductor_poisson_1d_tests)

    add_executable(toxal_semiconductor_continuation_1d_tests tests/test_semiconductor_continuation_1d.cpp)
    target_link_libraries(toxal_semiconductor_continuation_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_semiconductor_continuation_1d_tests)
    toxal_assert_unique_target_sources(toxal_semiconductor_continuation_1d_tests)
    add_test(NAME toxal_semiconductor_continuation_1d_tests COMMAND toxal_semiconductor_continuation_1d_tests)

    add_executable(toxal_semiconductor_terminal_response_1d_tests tests/test_semiconductor_terminal_response_1d.cpp)
    target_link_libraries(toxal_semiconductor_terminal_response_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_semiconductor_terminal_response_1d_tests)
    toxal_assert_unique_target_sources(toxal_semiconductor_terminal_response_1d_tests)
    add_test(NAME toxal_semiconductor_terminal_response_1d_tests COMMAND toxal_semiconductor_terminal_response_1d_tests)
    add_executable(toxal_laminate_effective_medium_tests tests/test_laminate_effective_medium.cpp)
    target_link_libraries(toxal_laminate_effective_medium_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_laminate_effective_medium_tests)
    toxal_assert_unique_target_sources(toxal_laminate_effective_medium_tests)
    add_test(NAME toxal_laminate_effective_medium_tests COMMAND toxal_laminate_effective_medium_tests)

    add_executable(toxal_optical_plasmon_stability_tests tests/test_optical_plasmon_stability.cpp)
    target_link_libraries(toxal_optical_plasmon_stability_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_plasmon_stability_tests)
    toxal_assert_unique_target_sources(toxal_optical_plasmon_stability_tests)
    add_test(NAME toxal_optical_plasmon_stability_tests COMMAND toxal_optical_plasmon_stability_tests)
    add_executable(toxal_optics_oblique_critical_tests tests/test_optics_oblique_critical.cpp)
    target_link_libraries(toxal_optics_oblique_critical_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optics_oblique_critical_tests)
    toxal_assert_unique_target_sources(toxal_optics_oblique_critical_tests)
    add_test(NAME toxal_optics_oblique_critical_tests COMMAND toxal_optics_oblique_critical_tests)
    add_executable(toxal_passive_dispersion_fit_reference tests/test_main.cpp tests/test_passive_dispersion_fit.cpp)
    target_link_libraries(toxal_passive_dispersion_fit_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_passive_dispersion_fit_reference)
    add_test(NAME toxal_passive_dispersion_fit_reference COMMAND toxal_passive_dispersion_fit_reference)
    add_executable(toxal_optical_radial_helmholtz_tests tests/test_optical_radial_helmholtz.cpp)
    target_link_libraries(toxal_optical_radial_helmholtz_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_radial_helmholtz_tests)
    toxal_assert_unique_target_sources(toxal_optical_radial_helmholtz_tests)
    add_test(NAME toxal_optical_radial_helmholtz_tests COMMAND toxal_optical_radial_helmholtz_tests)

    add_executable(toxal_g4_radial_helmholtz_benchmark verification/experiments/optical_radial_helmholtz/driver.cpp)
    target_link_libraries(toxal_g4_radial_helmholtz_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_radial_helmholtz_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_radial_helmholtz_benchmark)

    add_executable(toxal_optical_helmholtz_1d_tests tests/test_optical_helmholtz_1d.cpp)
    target_link_libraries(toxal_optical_helmholtz_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_helmholtz_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_helmholtz_1d_tests)
    add_test(NAME toxal_optical_helmholtz_1d_tests COMMAND toxal_optical_helmholtz_1d_tests)

    add_executable(toxal_optical_inverse_design_tests tests/test_optical_inverse_design.cpp)
    target_link_libraries(toxal_optical_inverse_design_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_inverse_design_tests)
    toxal_assert_unique_target_sources(toxal_optical_inverse_design_tests)
    add_test(NAME toxal_optical_inverse_design_tests COMMAND toxal_optical_inverse_design_tests)

    add_executable(toxal_maxwell_closed_error_bound_3d_tests tests/test_maxwell_closed_error_bound_3d.cpp)
    target_link_libraries(toxal_maxwell_closed_error_bound_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_maxwell_closed_error_bound_3d_tests)
    toxal_assert_unique_target_sources(toxal_maxwell_closed_error_bound_3d_tests)
    add_test(NAME toxal_maxwell_closed_error_bound_3d_tests COMMAND toxal_maxwell_closed_error_bound_3d_tests)

    add_executable(toxal_maxwell_closed_response_3d_tests tests/test_maxwell_closed_response_3d.cpp)
    target_link_libraries(toxal_maxwell_closed_response_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_maxwell_closed_response_3d_tests)
    toxal_assert_unique_target_sources(toxal_maxwell_closed_response_3d_tests)
    add_test(NAME toxal_maxwell_closed_response_3d_tests COMMAND toxal_maxwell_closed_response_3d_tests)

    add_executable(toxal_optical_kerr_helmholtz_branch_1d_tests tests/test_optical_kerr_helmholtz_branch_1d.cpp)
    target_link_libraries(toxal_optical_kerr_helmholtz_branch_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_kerr_helmholtz_branch_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_kerr_helmholtz_branch_1d_tests)
    add_test(NAME toxal_optical_kerr_helmholtz_branch_1d_tests COMMAND toxal_optical_kerr_helmholtz_branch_1d_tests)

    add_executable(toxal_semiconductor_sheet_charge_1d_tests tests/test_semiconductor_sheet_charge_1d.cpp)
    target_link_libraries(toxal_semiconductor_sheet_charge_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_semiconductor_sheet_charge_1d_tests)
    toxal_assert_unique_target_sources(toxal_semiconductor_sheet_charge_1d_tests)
    add_test(NAME toxal_semiconductor_sheet_charge_1d_tests COMMAND toxal_semiconductor_sheet_charge_1d_tests)

    add_executable(toxal_g4_cavity_tracking_benchmark verification/experiments/scalar_cavity_tracking_2d/benchmark.cpp)
    target_link_libraries(toxal_g4_cavity_tracking_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_cavity_tracking_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_cavity_tracking_benchmark)

    add_executable(toxal_g4_kerr_branch_benchmark verification/experiments/kerr_helmholtz_branch_1d/driver.cpp)
    target_link_libraries(toxal_g4_kerr_branch_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_kerr_branch_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_kerr_branch_benchmark)

    add_executable(toxal_g4_semiconductor_sheet_benchmark verification/semiconductor_sheet_charge_1d/driver.cpp)
    target_link_libraries(toxal_g4_semiconductor_sheet_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_semiconductor_sheet_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_semiconductor_sheet_benchmark)

    add_executable(toxal_g4_equilibrated_flux_benchmark verification/experiments/equilibrated_flux_3d/benchmark.cpp)
    target_link_libraries(toxal_g4_equilibrated_flux_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_equilibrated_flux_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_equilibrated_flux_benchmark)

    add_executable(toxal_optical_kerr_helmholtz_1d_tests tests/test_main.cpp tests/test_optical_kerr_helmholtz_1d.cpp)
    target_link_libraries(toxal_optical_kerr_helmholtz_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_kerr_helmholtz_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_kerr_helmholtz_1d_tests)
    add_test(NAME toxal_optical_kerr_helmholtz_1d_tests COMMAND toxal_optical_kerr_helmholtz_1d_tests)

    add_executable(toxal_semiconductor_drift_diffusion_1d_tests tests/test_semiconductor_drift_diffusion_1d.cpp)
    target_link_libraries(toxal_semiconductor_drift_diffusion_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_semiconductor_drift_diffusion_1d_tests)
    toxal_assert_unique_target_sources(toxal_semiconductor_drift_diffusion_1d_tests)
    add_test(NAME toxal_semiconductor_drift_diffusion_1d_tests COMMAND toxal_semiconductor_drift_diffusion_1d_tests)

    add_executable(toxal_optical_electrothermal_3d_reference tests/test_main.cpp tests/test_optical_electrothermal_3d.cpp)
    target_link_libraries(toxal_optical_electrothermal_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_electrothermal_3d_reference)
    toxal_assert_unique_target_sources(toxal_optical_electrothermal_3d_reference)
    add_test(NAME toxal_optical_electrothermal_3d_reference COMMAND toxal_optical_electrothermal_3d_reference)

    add_executable(toxal_scalar_cavity_layout_2d_tests tests/test_main.cpp tests/test_scalar_cavity_layout_2d.cpp)
    target_link_libraries(toxal_scalar_cavity_layout_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_cavity_layout_2d_tests)
    toxal_assert_unique_target_sources(toxal_scalar_cavity_layout_2d_tests)
    add_test(NAME toxal_scalar_cavity_layout_2d_tests COMMAND toxal_scalar_cavity_layout_2d_tests)

    add_executable(toxal_optical_electrothermal_3d_benchmark verification/experiments/optical_electrothermal_3d/driver.cpp)
    target_link_libraries(toxal_optical_electrothermal_3d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_electrothermal_3d_benchmark)
    toxal_assert_unique_target_sources(toxal_optical_electrothermal_3d_benchmark)

    add_executable(toxal_scalar_cavity_layout_2d_benchmark verification/experiments/scalar_cavity_layout_2d/benchmark.cpp)
    target_link_libraries(toxal_scalar_cavity_layout_2d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_cavity_layout_2d_benchmark)
    toxal_assert_unique_target_sources(toxal_scalar_cavity_layout_2d_benchmark)

    add_executable(toxal_adaptive_electrothermal_budget_3d_tests tests/test_adaptive_electrothermal_budget_3d.cpp)
    target_link_libraries(toxal_adaptive_electrothermal_budget_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_electrothermal_budget_3d_tests)
    toxal_assert_unique_target_sources(toxal_adaptive_electrothermal_budget_3d_tests)
    add_test(NAME toxal_adaptive_electrothermal_budget_3d_tests COMMAND toxal_adaptive_electrothermal_budget_3d_tests)

    add_executable(toxal_g4_electrothermal_budget_benchmark verification/adaptive_electrothermal_budget_3d/driver.cpp)
    target_link_libraries(toxal_g4_electrothermal_budget_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_electrothermal_budget_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_electrothermal_budget_benchmark)

    add_executable(toxal_adaptive_stationary_electrothermal_3d_tests tests/test_adaptive_stationary_electrothermal_3d.cpp)
    target_link_libraries(toxal_adaptive_stationary_electrothermal_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_adaptive_stationary_electrothermal_3d_tests)
    toxal_assert_unique_target_sources(toxal_adaptive_stationary_electrothermal_3d_tests)
    add_test(NAME toxal_adaptive_stationary_electrothermal_3d_tests COMMAND toxal_adaptive_stationary_electrothermal_3d_tests)

    add_executable(toxal_scalar_diffusion_uq_2d_tests tests/test_scalar_diffusion_uq_2d.cpp)
    target_link_libraries(toxal_scalar_diffusion_uq_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_diffusion_uq_2d_tests)
    toxal_assert_unique_target_sources(toxal_scalar_diffusion_uq_2d_tests)
    add_test(NAME toxal_scalar_diffusion_uq_2d_tests COMMAND toxal_scalar_diffusion_uq_2d_tests)

    add_executable(toxal_partitioned_csr_reference tests/test_main.cpp tests/test_partitioned_csr.cpp)
    target_link_libraries(toxal_partitioned_csr_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_partitioned_csr_reference)
    toxal_assert_unique_target_sources(toxal_partitioned_csr_reference)
    add_test(NAME toxal_partitioned_csr_reference COMMAND toxal_partitioned_csr_reference)

    add_executable(toxal_scalar_cavity_uncertainty_box_2d_tests tests/test_scalar_cavity_uncertainty_box_2d.cpp)
    target_link_libraries(toxal_scalar_cavity_uncertainty_box_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_cavity_uncertainty_box_2d_tests)
    toxal_assert_unique_target_sources(toxal_scalar_cavity_uncertainty_box_2d_tests)
    add_test(NAME toxal_scalar_cavity_uncertainty_box_2d_tests COMMAND toxal_scalar_cavity_uncertainty_box_2d_tests)

    add_executable(toxal_g4_partitioned_csr_benchmark verification/experiments/partitioned_csr/driver.cpp)
    target_link_libraries(toxal_g4_partitioned_csr_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_partitioned_csr_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_partitioned_csr_benchmark)

    add_executable(toxal_g4_model_uncertainty_benchmark verification/experiments/scalar_model_uncertainty_1d/benchmark.cpp)
    target_link_libraries(toxal_g4_model_uncertainty_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_model_uncertainty_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_model_uncertainty_benchmark)

    add_executable(toxal_scalar_cavity_uncertainty_box_2d_benchmark verification/scalar_cavity_uncertainty_box_2d/driver.cpp)
    target_link_libraries(toxal_scalar_cavity_uncertainty_box_2d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_cavity_uncertainty_box_2d_benchmark)
    toxal_assert_unique_target_sources(toxal_scalar_cavity_uncertainty_box_2d_benchmark)

    add_executable(toxal_electrothermal_discrete_certificate_3d_reference tests/test_main.cpp tests/test_electrothermal_discrete_certificate_3d.cpp)
    target_link_libraries(toxal_electrothermal_discrete_certificate_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_discrete_certificate_3d_reference)
    toxal_assert_unique_target_sources(toxal_electrothermal_discrete_certificate_3d_reference)
    add_test(NAME toxal_electrothermal_discrete_certificate_3d_reference COMMAND toxal_electrothermal_discrete_certificate_3d_reference)
    add_executable(toxal_electrothermal_functional_certificate_3d_reference
        tests/test_main.cpp tests/test_electrothermal_functional_certificate_3d.cpp)
    target_link_libraries(toxal_electrothermal_functional_certificate_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_functional_certificate_3d_reference)
    add_test(NAME toxal_electrothermal_functional_certificate_3d_reference
        COMMAND toxal_electrothermal_functional_certificate_3d_reference)
    add_executable(toxal_electrothermal_functional_certificate_3d_benchmark
        verification/experiments/electrothermal_functional_certificate_3d/driver.cpp)
    target_link_libraries(toxal_electrothermal_functional_certificate_3d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_functional_certificate_3d_benchmark)

    add_executable(toxal_amg_strong_block_tests tests/test_amg_strong_block.cpp)
    target_link_libraries(toxal_amg_strong_block_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_amg_strong_block_tests)
    toxal_assert_unique_target_sources(toxal_amg_strong_block_tests)
    add_test(NAME toxal_amg_strong_block_tests COMMAND toxal_amg_strong_block_tests)

    add_executable(toxal_g4_electrothermal_certificate_benchmark verification/experiments/electrothermal_discrete_certificate_3d/driver.cpp)
    target_link_libraries(toxal_g4_electrothermal_certificate_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_electrothermal_certificate_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_electrothermal_certificate_benchmark)

    add_executable(toxal_g4_recycled_coarse_cg_benchmark verification/experiments/recycled_coarse_cg/benchmark.cpp)
    target_link_libraries(toxal_g4_recycled_coarse_cg_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_recycled_coarse_cg_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_recycled_coarse_cg_benchmark)

    add_executable(toxal_g4_amg_strong_block_benchmark verification/amg_strong_block/driver.cpp)
    target_link_libraries(toxal_g4_amg_strong_block_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_amg_strong_block_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_amg_strong_block_benchmark)

    add_executable(toxal_electrothermal_reduced_basis_3d_reference tests/test_main.cpp tests/test_electrothermal_reduced_basis_3d.cpp)
    target_link_libraries(toxal_electrothermal_reduced_basis_3d_reference PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_reduced_basis_3d_reference)
    toxal_assert_unique_target_sources(toxal_electrothermal_reduced_basis_3d_reference)
    add_test(NAME toxal_electrothermal_reduced_basis_3d_reference COMMAND toxal_electrothermal_reduced_basis_3d_reference)
    add_executable(toxal_radiative_steady_heat_2d_tests tests/test_main.cpp tests/test_radiative_steady_heat_2d.cpp)
    target_link_libraries(toxal_radiative_steady_heat_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_radiative_steady_heat_2d_tests)
    add_test(NAME toxal_radiative_steady_heat_2d_tests COMMAND toxal_radiative_steady_heat_2d_tests)
    add_executable(toxal_radiative_steady_heat_2d_benchmark verification/experiments/radiative_steady_heat_2d/driver.cpp)
    target_link_libraries(toxal_radiative_steady_heat_2d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_radiative_steady_heat_2d_benchmark)
    add_executable(toxal_radiative_continuation_2d_tests tests/test_main.cpp tests/test_radiative_continuation_2d.cpp)
    target_link_libraries(toxal_radiative_continuation_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_radiative_continuation_2d_tests)
    add_test(NAME toxal_radiative_continuation_2d_tests COMMAND toxal_radiative_continuation_2d_tests)
    add_executable(toxal_radiative_continuation_2d_benchmark verification/experiments/radiative_continuation_2d/driver.cpp)
    target_link_libraries(toxal_radiative_continuation_2d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_radiative_continuation_2d_benchmark)
    add_executable(toxal_nested_thermal_reduced_basis_3d_tests
        tests/test_main.cpp tests/test_nested_thermal_reduced_basis_3d.cpp)
    target_link_libraries(toxal_nested_thermal_reduced_basis_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_nested_thermal_reduced_basis_3d_tests)
    add_test(NAME toxal_nested_thermal_reduced_basis_3d_tests COMMAND toxal_nested_thermal_reduced_basis_3d_tests)
    add_executable(toxal_nested_thermal_reduced_basis_3d_benchmark
        verification/experiments/nested_thermal_reduced_basis_3d/driver.cpp)
    target_link_libraries(toxal_nested_thermal_reduced_basis_3d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_nested_thermal_reduced_basis_3d_benchmark)

    add_executable(toxal_scalar_diffusion_uq_2d_benchmark verification/scalar_diffusion_uq_2d/driver.cpp)
    target_link_libraries(toxal_scalar_diffusion_uq_2d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_diffusion_uq_2d_benchmark)
    toxal_assert_unique_target_sources(toxal_scalar_diffusion_uq_2d_benchmark)

    add_executable(toxal_electrothermal_reduced_basis_3d_benchmark verification/experiments/electrothermal_reduced_basis_3d/driver.cpp)
    target_link_libraries(toxal_electrothermal_reduced_basis_3d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_electrothermal_reduced_basis_3d_benchmark)
    toxal_assert_unique_target_sources(toxal_electrothermal_reduced_basis_3d_benchmark)

    add_executable(toxal_certified_planar_heat_3d_benchmark verification/experiments/certified_planar_heat_3d/benchmark.cpp)
    target_link_libraries(toxal_certified_planar_heat_3d_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_certified_planar_heat_3d_benchmark)
    toxal_assert_unique_target_sources(toxal_certified_planar_heat_3d_benchmark)

    add_executable(toxal_scalar_optical_cavity_2d_tests tests/test_scalar_optical_cavity_2d.cpp)
    target_link_libraries(toxal_scalar_optical_cavity_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_optical_cavity_2d_tests)
    toxal_assert_unique_target_sources(toxal_scalar_optical_cavity_2d_tests)
    add_test(NAME toxal_scalar_optical_cavity_2d_tests COMMAND toxal_scalar_optical_cavity_2d_tests)
    add_executable(toxal_scalar_cavity_sensitivity_2d_tests tests/test_scalar_cavity_sensitivity_2d.cpp)
    target_link_libraries(toxal_scalar_cavity_sensitivity_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_scalar_cavity_sensitivity_2d_tests)
    toxal_assert_unique_target_sources(toxal_scalar_cavity_sensitivity_2d_tests)
    add_test(NAME toxal_scalar_cavity_sensitivity_2d_tests COMMAND toxal_scalar_cavity_sensitivity_2d_tests)

    add_executable(toxal_optical_fdtd_1d_tests tests/test_optical_fdtd_1d.cpp)
    target_link_libraries(toxal_optical_fdtd_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_fdtd_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_fdtd_1d_tests)
    add_test(NAME toxal_optical_fdtd_1d_tests COMMAND toxal_optical_fdtd_1d_tests)

    add_executable(toxal_maxwell_order2_shifted_solver_3d_tests tests/test_maxwell_order2_shifted_solver_3d.cpp)
    target_link_libraries(toxal_maxwell_order2_shifted_solver_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_maxwell_order2_shifted_solver_3d_tests)
    toxal_assert_unique_target_sources(toxal_maxwell_order2_shifted_solver_3d_tests)
    add_test(NAME toxal_maxwell_order2_shifted_solver_3d_tests COMMAND toxal_maxwell_order2_shifted_solver_3d_tests)

    add_executable(toxal_driven_lorentz_energy_1d_tests tests/test_driven_lorentz_energy_1d.cpp)
    target_link_libraries(toxal_driven_lorentz_energy_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_driven_lorentz_energy_1d_tests)
    toxal_assert_unique_target_sources(toxal_driven_lorentz_energy_1d_tests)
    add_test(NAME toxal_driven_lorentz_energy_1d_tests COMMAND toxal_driven_lorentz_energy_1d_tests)
    add_executable(toxal_lorentz_local_exact_1d_tests tests/test_optical_lorentz_local_exact_1d.cpp)
    target_link_libraries(toxal_lorentz_local_exact_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_lorentz_local_exact_1d_tests)
    add_test(NAME toxal_lorentz_local_exact_1d_tests COMMAND toxal_lorentz_local_exact_1d_tests)

    add_executable(toxal_g4_lorentz_fit_to_drive_benchmark verification/experiments/g4_lorentz_fit_to_drive/driver.cpp)
    target_link_libraries(toxal_g4_lorentz_fit_to_drive_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_lorentz_fit_to_drive_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_lorentz_fit_to_drive_benchmark)

    add_executable(toxal_optical_lorentz_fdtd_1d_tests tests/test_optical_lorentz_fdtd_1d.cpp)
    target_link_libraries(toxal_optical_lorentz_fdtd_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_lorentz_fdtd_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_lorentz_fdtd_1d_tests)
    add_test(NAME toxal_optical_lorentz_fdtd_1d_tests COMMAND toxal_optical_lorentz_fdtd_1d_tests)

    add_executable(toxal_optical_fdtd_open_1d_tests tests/test_optical_fdtd_open_1d.cpp)
    target_link_libraries(toxal_optical_fdtd_open_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_fdtd_open_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_fdtd_open_1d_tests)
    add_test(NAME toxal_optical_fdtd_open_1d_tests COMMAND toxal_optical_fdtd_open_1d_tests)

    add_executable(toxal_optical_fdtd_3d_tests tests/test_optical_fdtd_3d.cpp)
    target_link_libraries(toxal_optical_fdtd_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_fdtd_3d_tests)
    toxal_assert_unique_target_sources(toxal_optical_fdtd_3d_tests)
    add_test(NAME toxal_optical_fdtd_3d_tests COMMAND toxal_optical_fdtd_3d_tests)

    add_executable(toxal_optical_cpml_shell_monitor_3d_tests tests/test_optical_cpml_shell_monitor_3d.cpp)
    target_link_libraries(toxal_optical_cpml_shell_monitor_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_cpml_shell_monitor_3d_tests)
    toxal_assert_unique_target_sources(toxal_optical_cpml_shell_monitor_3d_tests)
    add_test(NAME toxal_optical_cpml_shell_monitor_3d_tests COMMAND toxal_optical_cpml_shell_monitor_3d_tests)

    add_executable(toxal_robust_scalar_cavity_layout_2d_tests tests/test_robust_scalar_cavity_layout_2d.cpp)
    target_link_libraries(toxal_robust_scalar_cavity_layout_2d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_robust_scalar_cavity_layout_2d_tests)
    toxal_assert_unique_target_sources(toxal_robust_scalar_cavity_layout_2d_tests)
    add_test(NAME toxal_robust_scalar_cavity_layout_2d_tests COMMAND toxal_robust_scalar_cavity_layout_2d_tests)

    add_executable(toxal_g4_cpml_shell_benchmark verification/experiments/optical_cpml_shell_monitor_3d/driver.cpp)
    target_link_libraries(toxal_g4_cpml_shell_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_cpml_shell_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_cpml_shell_benchmark)

    add_executable(toxal_g4_adaptive_waveguide_benchmark verification/experiments/adaptive_waveguide_2d/benchmark.cpp)
    target_link_libraries(toxal_g4_adaptive_waveguide_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_adaptive_waveguide_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_adaptive_waveguide_benchmark)

    add_executable(toxal_g4_robust_cavity_layout_benchmark verification/robust_scalar_cavity_layout_2d/driver.cpp)
    target_link_libraries(toxal_g4_robust_cavity_layout_benchmark PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_g4_robust_cavity_layout_benchmark)
    toxal_assert_unique_target_sources(toxal_g4_robust_cavity_layout_benchmark)

    add_executable(toxal_optical_fdtd_cpml_3d_tests tests/test_main.cpp tests/test_optical_fdtd_cpml_3d.cpp)
    target_link_libraries(toxal_optical_fdtd_cpml_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_fdtd_cpml_3d_tests)
    toxal_assert_unique_target_sources(toxal_optical_fdtd_cpml_3d_tests)
    add_test(NAME toxal_optical_fdtd_cpml_3d_tests COMMAND toxal_optical_fdtd_cpml_3d_tests)

    add_executable(toxal_optical_fdtd_pml_3d_tests tests/test_optical_fdtd_pml_3d.cpp)
    target_link_libraries(toxal_optical_fdtd_pml_3d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_fdtd_pml_3d_tests)
    toxal_assert_unique_target_sources(toxal_optical_fdtd_pml_3d_tests)
    add_test(NAME toxal_optical_fdtd_pml_3d_tests COMMAND toxal_optical_fdtd_pml_3d_tests)

    add_executable(toxal_optical_bloch_1d_tests tests/test_optical_bloch_1d.cpp)
    target_link_libraries(toxal_optical_bloch_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_bloch_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_bloch_1d_tests)
    add_test(NAME toxal_optical_bloch_1d_tests COMMAND toxal_optical_bloch_1d_tests)

    add_executable(toxal_optical_bloch_slope_1d_tests tests/test_optical_bloch_slope_1d.cpp)
    target_link_libraries(toxal_optical_bloch_slope_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_bloch_slope_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_bloch_slope_1d_tests)
    add_test(NAME toxal_optical_bloch_slope_1d_tests COMMAND toxal_optical_bloch_slope_1d_tests)

    add_executable(toxal_optical_bloch_scan_1d_tests tests/test_optical_bloch_scan_1d.cpp)
    target_link_libraries(toxal_optical_bloch_scan_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_bloch_scan_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_bloch_scan_1d_tests)
    add_test(NAME toxal_optical_bloch_scan_1d_tests COMMAND toxal_optical_bloch_scan_1d_tests)

    add_executable(toxal_optical_oblique_helmholtz_1d_tests tests/test_optical_oblique_helmholtz_1d.cpp)
    target_link_libraries(toxal_optical_oblique_helmholtz_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_optical_oblique_helmholtz_1d_tests)
    toxal_assert_unique_target_sources(toxal_optical_oblique_helmholtz_1d_tests)
    add_test(NAME toxal_optical_oblique_helmholtz_1d_tests COMMAND toxal_optical_oblique_helmholtz_1d_tests)

    add_executable(toxal_coherent_two_port_tests tests/test_coherent_two_port.cpp)
    target_link_libraries(toxal_coherent_two_port_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_coherent_two_port_tests)
    toxal_assert_unique_target_sources(toxal_coherent_two_port_tests)
    add_test(NAME toxal_coherent_two_port_tests COMMAND toxal_coherent_two_port_tests)

    add_executable(toxal_photothermal_1d_tests tests/test_photothermal_1d.cpp)
    target_link_libraries(toxal_photothermal_1d_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_photothermal_1d_tests)
    toxal_assert_unique_target_sources(toxal_photothermal_1d_tests)
    add_test(NAME toxal_photothermal_1d_tests COMMAND toxal_photothermal_1d_tests)

    add_executable(toxal_helmholtz_power_audit_tests tests/test_helmholtz_power_audit.cpp)
    target_link_libraries(toxal_helmholtz_power_audit_tests PRIVATE TOXAL::Core)
    toxal_enable_warnings(toxal_helmholtz_power_audit_tests)
    toxal_assert_unique_target_sources(toxal_helmholtz_power_audit_tests)
    add_test(NAME toxal_helmholtz_power_audit_tests COMMAND toxal_helmholtz_power_audit_tests)

    # Positive and negative configure tests verify the source-duplication guard.
    add_test(NAME toxal_source_guard_accepts_unique COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/source_guard_fixture"
        -B "${CMAKE_CURRENT_BINARY_DIR}/source_guard_positive" -DGUARD_DUPLICATE=OFF)
    add_test(NAME toxal_source_guard_rejects_duplicate COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/source_guard_fixture"
        -B "${CMAKE_CURRENT_BINARY_DIR}/source_guard_negative" -DGUARD_DUPLICATE=ON)
    set_tests_properties(toxal_source_guard_rejects_duplicate PROPERTIES WILL_FAIL TRUE)
    if(TOXAL_BUILD_EXAMPLES)
        if(Python3_Interpreter_FOUND)
            add_test(NAME toxal_cartesian_photothermal_3d_example
                COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_cartesian_photothermal_3d_example.py"
                    "$<TARGET_FILE:toxal_cartesian_photothermal_3d>")
            add_test(NAME toxal_fvm_heat_pulses_3d_example
                COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_fvm_heat_pulses_3d_example.py"
                    "$<TARGET_FILE:toxal_fvm_heat_pulses_3d>")
        endif()
        add_test(NAME toxal_coherent_two_port_te_demo COMMAND toxal_coherent_two_port te)
        add_test(NAME toxal_coherent_two_port_tm_demo COMMAND toxal_coherent_two_port tm)
        add_test(NAME toxal_planar_photothermal_demo COMMAND toxal_planar_photothermal)
        add_test(NAME toxal_planar_photothermal_zero_irradiance COMMAND toxal_planar_photothermal 0)
        add_test(NAME toxal_diffusion_3d_smoke COMMAND toxal_diffusion_3d)
        add_test(NAME toxal_waveguide_modes_2d_smoke COMMAND toxal_waveguide_modes_2d)
        set_tests_properties(toxal_waveguide_modes_2d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "TOXAL 2D scalar waveguide eigenmode reference")
        add_test(NAME toxal_maxwell_cavity_sparse_3d_smoke COMMAND toxal_maxwell_cavity_sparse_3d)
        set_tests_properties(toxal_maxwell_cavity_sparse_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "TOXAL sparse PEC cavity shift-invert")
        add_test(NAME toxal_adaptive_diffusion_3d_smoke COMMAND toxal_adaptive_diffusion_3d)
        set_tests_properties(toxal_adaptive_diffusion_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "TOXAL adaptive 3D diffusion demonstration")
        add_test(NAME toxal_gmsh_diffusion_3d_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh" 7)
        add_test(NAME toxal_gmsh_named_groups_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material solid 1 --temperature fixed-temperature 0 --heat-source solid 20)
        add_test(NAME toxal_gmsh41_named_groups_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh"
            --material solid 1 --temperature fixed-temperature 0)
        add_test(NAME toxal_gmsh_named_tensor_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material-tensor solid 1 1 1 0 0 0 --temperature fixed-temperature 0)
        add_test(NAME toxal_tagged_wall_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --vtk "${CMAKE_CURRENT_BINARY_DIR}/two_layer_wall.vtk")
        add_test(NAME toxal_tagged_heating_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --heat-source 11 120 --heat-source 22 360)
        add_test(NAME toxal_tagged_flux_report_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --flux-report)
        set_tests_properties(toxal_tagged_flux_report_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Net outward conductive heat rate")
        add_test(NAME toxal_interior_jumps_3d_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --jump-report)
        set_tests_properties(toxal_interior_jumps_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Interior flux-jump indicator")
        add_test(NAME toxal_jump_report_rejects_mesh_only COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --check-mesh --jump-report)
        set_tests_properties(toxal_jump_report_rejects_mesh_only PROPERTIES WILL_FAIL TRUE)
        add_test(NAME toxal_energy_balance_3d_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --balance-report)
        set_tests_properties(toxal_energy_balance_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "FEM signed energy balance defect")
        add_test(NAME toxal_gmsh_mesh_quality_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh" --check-mesh)
        set_tests_properties(toxal_gmsh_mesh_quality_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Minimum mean ratio")
        add_test(NAME toxal_gmsh_mesh_quality_gate_reject COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --check-mesh --min-mean-ratio 0.9)
        set_tests_properties(toxal_gmsh_mesh_quality_gate_reject PROPERTIES WILL_FAIL TRUE)
        add_test(NAME toxal_gmsh_mesh_quality_msh41_smoke COMMAND toxal_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh" --check-mesh)
        set_tests_properties(toxal_gmsh_mesh_quality_msh41_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Minimum mean ratio")
        if(Python3_Interpreter_FOUND)
            add_test(NAME toxal_adaptive_diffusion_3d_vtk_verify
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_adaptive_diffusion_3d_vtk.py"
                "$<TARGET_FILE:toxal_adaptive_diffusion_3d>")
            add_test(NAME toxal_tagged_wall_verification COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_tagged_conduction_3d.py"
                "$<TARGET_FILE:toxal_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh")
            add_test(NAME toxal_gmsh_interior_interface_verification COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_interior_interfaces.py"
                "$<TARGET_FILE:toxal_gmsh_diffusion_3d>")
            add_test(NAME toxal_irregular_composite_wall COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_irregular_composite_wall.py"
                "$<TARGET_FILE:toxal_gmsh_diffusion_3d>")
            add_test(NAME toxal_gmsh_mesh_quality_analytical COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_quality_3d.py"
                "$<TARGET_FILE:toxal_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh")
            add_test(NAME toxal_gmsh_mesh_quality_analytical_msh41 COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_quality_3d.py"
                "$<TARGET_FILE:toxal_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh")
            add_test(NAME toxal_gmsh_transient_mesh_quality_analytical COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_quality_3d.py"
                "$<TARGET_FILE:toxal_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh")
            add_test(NAME toxal_thermal_m4_portable_result
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_thermal_m4_result.py"
                "$<TARGET_FILE:toxal_gmsh_transient_heat_3d>")
            set_tests_properties(toxal_thermal_m4_portable_result PROPERTIES LABELS thermal_m4 TIMEOUT 120)
            add_test(NAME toxal_gmsh_transient_mesh_quality_analytical_msh41 COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_quality_3d.py"
                "$<TARGET_FILE:toxal_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh")
        endif()
        add_test(NAME toxal_tabulated_thermal_material_3d_smoke
            COMMAND toxal_tabulated_thermal_material_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/tabulated_thermal_material_3d/synthetic.table" 300 3600 1)
        set_tests_properties(toxal_tabulated_thermal_material_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "final_temperature_K=320[.]000")
        add_test(NAME toxal_tabulated_thermal_material_3d_rejects_out_of_range
            COMMAND toxal_tabulated_thermal_material_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/tabulated_thermal_material_3d/synthetic.table" 299 3600 1)
        set_tests_properties(toxal_tabulated_thermal_material_3d_rejects_out_of_range PROPERTIES WILL_FAIL TRUE)

        add_test(NAME toxal_transient_heat_3d_smoke COMMAND toxal_transient_heat_3d)
        add_test(NAME toxal_electrostatics_3d_smoke COMMAND toxal_electrostatics_3d)
        add_test(NAME toxal_electrothermal_3d_smoke COMMAND toxal_electrothermal_3d)
        set_tests_properties(toxal_transient_heat_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "TOXAL 3D transient heat demonstration")
        if(Python3_Interpreter_FOUND)
            add_test(NAME toxal_transient_heat_3d_pvd_verify COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_transient_heat_3d_pvd.py"
                "$<TARGET_FILE:toxal_transient_heat_3d>")
            add_test(NAME toxal_gmsh_transient_heat_3d_verify
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_heat_3d.py"
                "$<TARGET_FILE:toxal_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh")
        endif()
        add_test(NAME toxal_gmsh_transient_heat_3d_smoke
            COMMAND toxal_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 1 --material 22 3 --capacity 11 2 --capacity 22 2
            --initial 300 --source 4 --dt 0.1 --steps 5 --scheme cn)
        add_test(NAME toxal_gmsh_transient_heat_3d_named_groups_smoke
            COMMAND toxal_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material solid 1 --capacity solid 1 --initial 300
            --temperature fixed-temperature 300 --dt 0.1 --steps 1)
        add_test(NAME toxal_gmsh_transient_heat_3d_msh41_smoke
            COMMAND toxal_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh"
            --material solid 1 --capacity solid 1 --initial 320
            --temperature fixed-temperature 320 --dt 0.1 --steps 1)
        set_tests_properties(toxal_gmsh_transient_heat_3d_msh41_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "min_temperature 320 max_temperature 320")
        add_test(NAME toxal_transient_heat_smoke COMMAND toxal_transient_heat_2d)
        add_test(NAME toxal_transient_flux_smoke COMMAND toxal_transient_flux_2d)
        add_test(NAME toxal_adaptive_heat_smoke COMMAND toxal_adaptive_heat_2d)
    endif()
endif()

# Fail configuration when a concurrent integration adds a source twice.
# A duplicate could otherwise hide changes in generated build files or CI.
toxal_assert_unique_target_sources(toxal_core)
if(TOXAL_BUILD_TESTS)
    toxal_assert_unique_target_sources(toxal_tests)
endif()
if(TOXAL_BUILD_EXAMPLES)
    foreach(example IN ITEMS
        toxal_poisson_1d toxal_diffusion_2d toxal_diffusion_3d
        toxal_adaptive_diffusion_3d toxal_gmsh_diffusion_3d toxal_transient_heat_3d
        toxal_gmsh_transient_heat_3d toxal_electrostatics_3d toxal_electrothermal_3d toxal_transient_heat_2d toxal_transient_flux_2d
        toxal_adaptive_heat_2d toxal_nonlinear_diffusion_1d toxal_waveguide_modes_2d
        toxal_maxwell_cavity_sparse_3d)
        toxal_assert_unique_target_sources(${example})
    endforeach()
endif()

# Install a relocatable CMake package for downstream C++20 applications.
# This packages the experimental SDK, not a commercial release or license grant.
set(TOXAL_INSTALL_CMAKE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/TOXAL")

install(TARGETS toxal-run EXPORT TOXALTargets RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
if(TOXAL_BUILD_EXAMPLES)
    install(TARGETS toxal_fvm_heat_pulses_3d toxal_cartesian_photothermal_3d RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
    install(TARGETS toxal_gmsh_diffusion_3d EXPORT TOXALTargets
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
endif()
install(FILES examples/projects/convecting_wall.toxal examples/projects/internally_heated_cube.toxal
    examples/projects/anisotropic_wall.toxal
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/projects")
install(FILES examples/laminate/two_phase.thermal-laminate
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/projects")
install(FILES schemas/laminate_sensitivity_v1.json
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/schemas")
install(FILES docs/CLI_LAMINATE_SENSITIVITY.md
    docs/anisotropic_laminate_static.md docs/anisotropic_laminate_energy_sensitivity.md
    docs/GMSH_INTERIOR_INTERFACES.md
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/docs")
install(FILES examples/gmsh_diffusion_3d/tagged_interface_wall.msh
    examples/gmsh_diffusion_3d/gmsh_interface_wall.geo
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/meshes")
install(FILES docs/verification/gmsh-interior-interfaces/layered-reference.csv
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/docs/verification/gmsh-interior-interfaces")
install(FILES verification/verify_gmsh_interior_interfaces.py
    verification/verify_tagged_conduction_3d.py
    verification/verify_installed_gmsh_sdk.py
    DESTINATION "${CMAKE_INSTALL_DATADIR}/toxal/verification")

install(TARGETS toxal_core EXPORT TOXALTargets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    INCLUDES DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
)
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/toxal"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING PATTERN "*.hpp"
)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/TOXALConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/TOXALConfig.cmake"
    INSTALL_DESTINATION "${TOXAL_INSTALL_CMAKE_DIR}"
    PATH_VARS CMAKE_INSTALL_DATADIR
)
# TOXAL is pre-1.0: do not promise compatibility across minor versions.
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/TOXALConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}"
    COMPATIBILITY SameMinorVersion
)
install(EXPORT TOXALTargets
    FILE TOXALTargets.cmake
    NAMESPACE TOXAL::
    DESTINATION "${TOXAL_INSTALL_CMAKE_DIR}"
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/TOXALConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/TOXALConfigVersion.cmake"
    DESTINATION "${TOXAL_INSTALL_CMAKE_DIR}"
)

if(TOXAL_BUILD_TESTS)
    add_executable(toxal_rt1_flux_3d_reference tests/test_main.cpp tests/test_rt1_flux_3d.cpp tests/test_equilibrated_flux_3d.cpp)
    target_link_libraries(toxal_rt1_flux_3d_reference PRIVATE toxal_core)
    add_test(NAME toxal_rt1_flux_3d_reference COMMAND toxal_rt1_flux_3d_reference)
endif()

if(TOXAL_BUILD_TESTS)
    add_executable(toxal_fvm_sdirk2_heat_3d_reference tests/test_main.cpp tests/test_fvm_sdirk2_heat_3d.cpp tests/test_fvm_transient_heat_3d.cpp)
    target_link_libraries(toxal_fvm_sdirk2_heat_3d_reference PRIVATE toxal_core)
    add_test(NAME toxal_fvm_sdirk2_heat_3d_reference COMMAND toxal_fvm_sdirk2_heat_3d_reference)
endif()
