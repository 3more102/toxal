cmake_minimum_required(VERSION 3.20)

project(NOVA_Multiphysics
    VERSION 0.8.0
    DESCRIPTION "Toxal independent multiphysics simulation platform"
    LANGUAGES CXX
)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(cmake/NovaSourceGuard.cmake)

option(NOVA_BUILD_TESTS "Build NOVA automated tests" ON)
option(NOVA_BUILD_EXAMPLES "Build NOVA examples" ON)
option(NOVA_ENABLE_X86_FMA_IC0 "Allow runtime-dispatched x86 FMA for internal IC(0)" ON)

function(nova_enable_warnings target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /permissive-)
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wpedantic -Wconversion -Wshadow
        )
    endif()
endfunction()

add_library(nova_core
    src/linalg/csr_matrix.cpp
    src/linalg/conjugate_gradient.cpp
    src/linalg/incomplete_cholesky.cpp
    src/linalg/ic0_apply_dispatch.cpp
    src/linalg/bicgstab.cpp
    src/linalg/gmres.cpp
    src/nonlinear/newton_solver.cpp
    src/fem/mesh2d.cpp
    src/fem/mesh3d.cpp
    src/fem/tetrahedron_h1.cpp
    src/fem/nedelec_tetrahedron_3d.cpp
    src/physics/maxwell_3d.cpp
    src/physics/photothermal_3d.cpp
    src/physics/planar_absorption_heat_3d.cpp
    src/physics/planar_photothermal_3d.cpp
    src/physics/cartesian_optical_heat_3d.cpp
    src/physics/thermo_optic_3d.cpp
    src/physics/maxwell_cavity_3d.cpp
    src/physics/maxwell_cavity_sparse_3d.cpp
    src/linalg/symmetric_eigen.cpp
    src/linalg/sparse_symmetric_eigen.cpp
    src/fem/h1_space_3d.cpp
    src/fem/conductivity_3d.cpp
    src/fem/constrained_diffusion.cpp
    src/fem/diffusion_nullspace.cpp
    src/fem/diffusion_3d.cpp
    src/fvm/steady_heat_2d.cpp
    src/fvm/steady_heat_3d.cpp
    src/fvm/conservative_cell_transfer_3d.cpp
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
    src/physics/optical_helmholtz_1d.cpp
    src/physics/waveguide_modes_2d.cpp
    src/physics/electrostatics_3d.cpp
    src/physics/electrothermal_3d.cpp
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
    src/fem/diffusion_2d.cpp
    src/fem/diffusion_h1_2d.cpp
    src/fem/transient_heat_2d.cpp
    src/fem/adaptive_heat_2d.cpp
    src/fem/error_norms_2d.cpp
    src/fem/error_norms_3d.cpp
    src/fem/nonlinear_diffusion_1d.cpp
    src/fem/h1_space_2d.cpp
)

add_library(NOVA::Core ALIAS nova_core)
if(NOT NOVA_ENABLE_X86_FMA_IC0)
    set_property(SOURCE src/linalg/ic0_apply_dispatch.cpp APPEND PROPERTY
        COMPILE_DEFINITIONS NOVA_DISABLE_X86_FMA_IC0)
endif()
target_compile_features(nova_core PUBLIC cxx_std_20)
target_include_directories(nova_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
set_target_properties(nova_core PROPERTIES
    CXX_EXTENSIONS OFF
    EXPORT_NAME Core
    POSITION_INDEPENDENT_CODE ON
)
nova_enable_warnings(nova_core)

add_executable(nova-run apps/nova-run/main.cpp)
set_target_properties(nova-run PROPERTIES EXPORT_NAME Runner)
if(BUILD_SHARED_LIBS)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        file(RELATIVE_PATH runner_to_library "${CMAKE_INSTALL_FULL_BINDIR}" "${CMAKE_INSTALL_FULL_LIBDIR}")
        set_property(TARGET nova-run APPEND PROPERTY INSTALL_RPATH "$ORIGIN/${runner_to_library}")
    elseif(WIN32)
        set_property(TARGET nova_core PROPERTY WINDOWS_EXPORT_ALL_SYMBOLS ON)
    endif()
endif()
if(MINGW)
    target_link_options(nova-run PRIVATE -municode)
endif()
target_link_libraries(nova-run PRIVATE NOVA::Core)
nova_enable_warnings(nova-run)
nova_assert_unique_target_sources(nova-run)

if(NOVA_BUILD_EXAMPLES)
    add_executable(nova_coherent_two_port examples/coherent_two_port/main.cpp)
    target_link_libraries(nova_coherent_two_port PRIVATE NOVA::Core)
    nova_enable_warnings(nova_coherent_two_port)
    nova_assert_unique_target_sources(nova_coherent_two_port)

    add_executable(nova_planar_photothermal examples/planar_photothermal/main.cpp)
    target_link_libraries(nova_planar_photothermal PRIVATE NOVA::Core)
    nova_enable_warnings(nova_planar_photothermal)
    nova_assert_unique_target_sources(nova_planar_photothermal)

    add_executable(nova_poisson_1d examples/poisson_1d/main.cpp)
    target_link_libraries(nova_poisson_1d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_poisson_1d)

    add_executable(nova_diffusion_2d examples/diffusion_2d/main.cpp)
    target_link_libraries(nova_diffusion_2d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_diffusion_2d)

    add_executable(nova_diffusion_3d examples/diffusion_3d/main.cpp)
    target_link_libraries(nova_diffusion_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_diffusion_3d)

    add_executable(nova_adaptive_diffusion_3d examples/adaptive_diffusion_3d/main.cpp)
    target_link_libraries(nova_adaptive_diffusion_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_diffusion_3d)

    add_executable(nova_gmsh_diffusion_3d examples/gmsh_diffusion_3d/main.cpp)
    target_link_libraries(nova_gmsh_diffusion_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_gmsh_diffusion_3d)

    add_executable(nova_transient_heat_3d examples/transient_heat_3d/main.cpp)
    target_link_libraries(nova_transient_heat_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_transient_heat_3d)

    add_executable(nova_fvm_heat_pulses_3d examples/fvm_heat_pulses_3d/main.cpp)
    target_link_libraries(nova_fvm_heat_pulses_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_heat_pulses_3d)
    nova_assert_unique_target_sources(nova_fvm_heat_pulses_3d)
    add_executable(nova_cartesian_photothermal_3d examples/cartesian_photothermal_3d/main.cpp)
    target_link_libraries(nova_cartesian_photothermal_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_cartesian_photothermal_3d)
    nova_assert_unique_target_sources(nova_cartesian_photothermal_3d)
    if(BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
        set_property(TARGET nova_fvm_heat_pulses_3d nova_cartesian_photothermal_3d APPEND PROPERTY
            INSTALL_RPATH "$ORIGIN/${runner_to_library}")
    endif()

    add_executable(nova_tabulated_thermal_material_3d examples/tabulated_thermal_material_3d/main.cpp)
    target_link_libraries(nova_tabulated_thermal_material_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_tabulated_thermal_material_3d)

    add_executable(nova_gmsh_transient_heat_3d examples/gmsh_transient_heat_3d/main.cpp)
    target_link_libraries(nova_gmsh_transient_heat_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_gmsh_transient_heat_3d)

    add_executable(nova_electrostatics_3d examples/electrostatics_3d/main.cpp)
    target_link_libraries(nova_electrostatics_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_electrostatics_3d)

    add_executable(nova_electrothermal_3d examples/electrothermal_3d/main.cpp)
    target_link_libraries(nova_electrothermal_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_electrothermal_3d)

    add_executable(nova_transient_heat_2d examples/transient_heat_2d/main.cpp)
    target_link_libraries(nova_transient_heat_2d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_transient_heat_2d)

    add_executable(nova_transient_flux_2d examples/transient_flux_2d/main.cpp)
    target_link_libraries(nova_transient_flux_2d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_transient_flux_2d)

    add_executable(nova_adaptive_heat_2d examples/adaptive_heat_2d/main.cpp)
    target_link_libraries(nova_adaptive_heat_2d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_heat_2d)

    add_executable(nova_nonlinear_diffusion_1d examples/nonlinear_diffusion_1d/main.cpp)
    target_link_libraries(nova_nonlinear_diffusion_1d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_nonlinear_diffusion_1d)

    add_executable(nova_waveguide_modes_2d examples/waveguide_modes_2d/main.cpp)
    target_link_libraries(nova_waveguide_modes_2d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_waveguide_modes_2d)

    add_executable(nova_maxwell_cavity_sparse_3d examples/maxwell_cavity_sparse_3d/main.cpp)
    target_link_libraries(nova_maxwell_cavity_sparse_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_maxwell_cavity_sparse_3d)
endif()

if(NOVA_BUILD_TESTS)
    enable_testing()
    add_executable(nova_tests
        tests/test_main.cpp
        tests/test_thermal_project.cpp
        tests/test_tabulated_thermal_material_3d.cpp
        tests/test_oriented_thermal_material_3d.cpp
        tests/test_csr_matrix.cpp
        tests/test_conjugate_gradient.cpp
        tests/test_incomplete_cholesky.cpp
        tests/test_bicgstab.cpp
        tests/test_gmres.cpp
        tests/test_sparse_symmetric_eigen.cpp
        tests/test_newton_solver.cpp
        tests/test_poisson_1d.cpp
        tests/test_diffusion_2d.cpp
        tests/test_fvm_steady_heat_2d.cpp
        tests/test_fvm_steady_heat_3d.cpp
        tests/test_fvm_conservative_transfer_3d.cpp
        tests/test_fvm_transient_heat_2d.cpp
        tests/test_fvm_transient_heat_3d.cpp
        tests/test_mesh_topology_3d.cpp
        tests/test_h1_space_3d.cpp
        tests/test_maxwell_3d.cpp
        tests/test_photothermal_3d.cpp
        tests/test_planar_absorption_heat_3d.cpp
        tests/test_planar_photothermal_3d.cpp
        tests/test_cartesian_optical_heat_3d.cpp
        tests/test_thermo_optic_3d.cpp
        tests/test_maxwell_power_audit_3d.cpp
        tests/test_maxwell_cavity_3d.cpp
        tests/test_maxwell_cavity_sparse_3d.cpp
        tests/test_waveguide_modes_2d.cpp
        tests/test_diffusion_3d.cpp
        tests/test_cell_conduction_3d.cpp
        tests/test_p1_flux_3d.cpp
        tests/test_interior_flux_jumps_3d.cpp
        tests/test_residual_error_estimator_3d.cpp
        tests/test_adaptive_diffusion_3d.cpp
        tests/test_tagged_boundary_flux_3d.cpp
        tests/test_energy_balance_3d.cpp
        tests/test_conservative_face_heat_3d.cpp
        tests/test_linear_elasticity_3d.cpp
        tests/test_electrostatics_3d.cpp
        tests/test_electrothermal_3d.cpp
        tests/test_electrical_terminal_power_3d.cpp
        tests/test_nonlinear_electrothermal_3d.cpp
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
        tests/test_adaptive_refinement_multicycle_3d.cpp
        tests/test_nonlinear_diffusion_1d.cpp
        tests/test_h1_space_2d.cpp
    )
    target_include_directories(nova_tests PRIVATE tests)
    target_link_libraries(nova_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_tests)
    add_test(NAME nova_unit_tests COMMAND nova_tests)

    add_executable(nova_bicgstab_advection_diffusion
        verification/experiments/verify_bicgstab_advection_diffusion.cpp)
    target_link_libraries(nova_bicgstab_advection_diffusion PRIVATE nova_core)
    add_test(NAME nova_bicgstab_advection_diffusion COMMAND nova_bicgstab_advection_diffusion)

    add_executable(nova_thermal_exponential_storage
        verification/experiments/verify_thermal_exponential_storage.cpp)
    target_link_libraries(nova_thermal_exponential_storage PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_exponential_storage)
    nova_assert_unique_target_sources(nova_thermal_exponential_storage)
    add_test(NAME nova_thermal_exponential_storage COMMAND nova_thermal_exponential_storage)
    add_test(NAME nova_thermal_exponential_storage_audit COMMAND nova_thermal_exponential_storage --audit)
    add_test(NAME nova_thermal_exponential_storage_integrated COMMAND nova_thermal_exponential_storage --integrated)
    set_tests_properties(nova_thermal_exponential_storage_audit
                         nova_thermal_exponential_storage_integrated PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_thermal_tabulated_storage
        verification/experiments/verify_thermal_tabulated_storage.cpp)
    target_link_libraries(nova_thermal_tabulated_storage PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_tabulated_storage)
    nova_assert_unique_target_sources(nova_thermal_tabulated_storage)
    add_test(NAME nova_thermal_tabulated_storage COMMAND nova_thermal_tabulated_storage)
    set_tests_properties(nova_thermal_tabulated_storage PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_profile COMMAND nova_thermal_tabulated_storage 4 --profile)
    set_tests_properties(nova_thermal_tabulated_storage_profile PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_oriented COMMAND nova_thermal_tabulated_storage 4 --oriented)
    set_tests_properties(nova_thermal_tabulated_storage_oriented PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_mixed_oriented COMMAND nova_thermal_tabulated_storage 4 --mixed-oriented)
    set_tests_properties(nova_thermal_tabulated_storage_mixed_oriented PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_varying_tensor COMMAND nova_thermal_tabulated_storage 4 --varying-tensor)
    set_tests_properties(nova_thermal_tabulated_storage_varying_tensor PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_curved_tensor COMMAND nova_thermal_tabulated_storage 4 --curved-tensor)
    set_tests_properties(nova_thermal_tabulated_storage_curved_tensor PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_hybrid_capacity COMMAND nova_thermal_tabulated_storage 4 --compare-capacity)
    set_tests_properties(nova_thermal_tabulated_storage_hybrid_capacity PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_tabulated_storage_dense_fallback
        COMMAND nova_thermal_tabulated_storage 8 --dense-compare-capacity)
    set_tests_properties(nova_thermal_tabulated_storage_dense_fallback PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_thermal_tabulated_intervals
        verification/experiments/verify_thermal_tabulated_intervals.cpp)
    target_link_libraries(nova_thermal_tabulated_intervals PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_tabulated_intervals)
    nova_assert_unique_target_sources(nova_thermal_tabulated_intervals)
    add_test(NAME nova_thermal_tabulated_intervals COMMAND nova_thermal_tabulated_intervals)
    add_test(NAME nova_thermal_tabulated_intervals_grouped
        COMMAND nova_thermal_tabulated_intervals 4096 --compare-grouped)
    set_tests_properties(nova_thermal_tabulated_intervals_grouped PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    set_tests_properties(nova_thermal_tabulated_intervals PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_thermal_grouped_nonmonotone
        verification/experiments/verify_thermal_grouped_nonmonotone.cpp)
    target_link_libraries(nova_thermal_grouped_nonmonotone PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_grouped_nonmonotone)
    nova_assert_unique_target_sources(nova_thermal_grouped_nonmonotone)
    add_test(NAME nova_thermal_grouped_nonmonotone COMMAND nova_thermal_grouped_nonmonotone)
    set_tests_properties(nova_thermal_grouped_nonmonotone PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_grouped_nonmonotone_affine
        COMMAND nova_thermal_grouped_nonmonotone 4 --affine)
    set_tests_properties(nova_thermal_grouped_nonmonotone_affine PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_grouped_nonmonotone_offgrid
        COMMAND nova_thermal_grouped_nonmonotone 3 --offgrid)
    set_tests_properties(nova_thermal_grouped_nonmonotone_offgrid PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_grouped_nonmonotone_split_aligned
        COMMAND nova_thermal_grouped_nonmonotone 4 --split-aligned)
    set_tests_properties(nova_thermal_grouped_nonmonotone_split_aligned PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_thermal_grouped_nonmonotone_cross_flux
        COMMAND nova_thermal_grouped_nonmonotone 4 --cross-flux-control)
    set_tests_properties(nova_thermal_grouped_nonmonotone_cross_flux PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_thermal_oriented_nonaffine
        verification/experiments/verify_thermal_oriented_nonaffine.cpp)
    target_link_libraries(nova_thermal_oriented_nonaffine PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_oriented_nonaffine)
    nova_assert_unique_target_sources(nova_thermal_oriented_nonaffine)
    add_test(NAME nova_thermal_oriented_nonaffine COMMAND nova_thermal_oriented_nonaffine)

    add_executable(nova_thermal_m2_enthalpy
        verification/experiments/verify_thermal_m2_enthalpy.cpp)
    target_link_libraries(nova_thermal_m2_enthalpy PRIVATE NOVA::Core)
    nova_enable_warnings(nova_thermal_m2_enthalpy)
    nova_assert_unique_target_sources(nova_thermal_m2_enthalpy)
    add_test(NAME nova_thermal_m2_enthalpy COMMAND nova_thermal_m2_enthalpy)
    set_tests_properties(nova_thermal_m2_enthalpy PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_adaptive_mixed_tensor_heat_3d
        verification/experiments/verify_adaptive_mixed_tensor_heat_3d.cpp)
    target_link_libraries(nova_adaptive_mixed_tensor_heat_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_mixed_tensor_heat_3d)
    nova_assert_unique_target_sources(nova_adaptive_mixed_tensor_heat_3d)
    add_test(NAME nova_adaptive_mixed_tensor_heat_3d COMMAND nova_adaptive_mixed_tensor_heat_3d)
    set_tests_properties(nova_adaptive_mixed_tensor_heat_3d PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_adaptive_space_time_tensor
        verification/experiments/verify_adaptive_space_time_tensor.cpp)
    target_link_libraries(nova_adaptive_space_time_tensor PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_space_time_tensor)
    nova_assert_unique_target_sources(nova_adaptive_space_time_tensor)
    foreach(mode IN ITEMS full frozen diagonal)
        add_test(NAME nova_adaptive_space_time_tensor_${mode}
            COMMAND nova_adaptive_space_time_tensor 8 ${mode})
        set_tests_properties(nova_adaptive_space_time_tensor_${mode}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME nova_transient_space_time_tensor_phase_profile
        COMMAND nova_adaptive_space_time_tensor 8 full fixed-profile)
    set_tests_properties(nova_transient_space_time_tensor_phase_profile
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    foreach(preconditioner IN ITEMS jacobi ic0)
        add_test(NAME nova_transient_space_time_tensor_cg_${preconditioner}
            COMMAND nova_adaptive_space_time_tensor 8 full fixed-profile ${preconditioner})
        set_tests_properties(nova_transient_space_time_tensor_cg_${preconditioner}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME nova_adaptive_space_time_tensor_cg_ic0
        COMMAND nova_adaptive_space_time_tensor 8 full adaptive-profile ic0)
    set_tests_properties(nova_adaptive_space_time_tensor_cg_ic0
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_test(NAME nova_adaptive_space_time_tensor_cache_release
        COMMAND nova_adaptive_space_time_tensor 8 full adaptive-profile ic0 release)
    set_tests_properties(nova_adaptive_space_time_tensor_cache_release
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_adaptive_space_time_convergence
        verification/experiments/verify_adaptive_space_time_convergence.cpp)
    target_link_libraries(nova_adaptive_space_time_convergence PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_space_time_convergence)
    nova_assert_unique_target_sources(nova_adaptive_space_time_convergence)
    add_test(NAME nova_adaptive_space_time_convergence
        COMMAND nova_adaptive_space_time_convergence convergence)
    set_tests_properties(nova_adaptive_space_time_convergence
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_ic0_deferred_overflow
        verification/experiments/verify_ic0_deferred_overflow.cpp)
    target_link_libraries(nova_ic0_deferred_overflow PRIVATE NOVA::Core)
    nova_enable_warnings(nova_ic0_deferred_overflow)
    nova_assert_unique_target_sources(nova_ic0_deferred_overflow)
    add_test(NAME nova_ic0_deferred_overflow COMMAND nova_ic0_deferred_overflow)
    set_tests_properties(nova_ic0_deferred_overflow PROPERTIES LABELS thermal_m2 TIMEOUT 30)

    add_executable(nova_tensor_spatial_convergence
        verification/experiments/verify_tensor_spatial_convergence.cpp)
    target_link_libraries(nova_tensor_spatial_convergence PRIVATE NOVA::Core)
    nova_enable_warnings(nova_tensor_spatial_convergence)
    nova_assert_unique_target_sources(nova_tensor_spatial_convergence)
    add_test(NAME nova_tensor_spatial_convergence COMMAND nova_tensor_spatial_convergence)
    set_tests_properties(nova_tensor_spatial_convergence PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_dynamic_capacity_quadrature
        verification/experiments/verify_dynamic_capacity_quadrature.cpp)
    target_link_libraries(nova_dynamic_capacity_quadrature PRIVATE NOVA::Core)
    nova_enable_warnings(nova_dynamic_capacity_quadrature)
    nova_assert_unique_target_sources(nova_dynamic_capacity_quadrature)
    add_test(NAME nova_dynamic_capacity_quadrature COMMAND nova_dynamic_capacity_quadrature)
    set_tests_properties(nova_dynamic_capacity_quadrature
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_spacetime_storage
        verification/experiments/verify_spacetime_storage.cpp)
    target_link_libraries(nova_spacetime_storage PRIVATE NOVA::Core)
    nova_enable_warnings(nova_spacetime_storage)
    nova_assert_unique_target_sources(nova_spacetime_storage)
    add_test(NAME nova_spacetime_storage COMMAND nova_spacetime_storage)
    set_tests_properties(nova_spacetime_storage
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_spacetime_storage_quadratic
        COMMAND nova_spacetime_storage quadratic compact)
    set_tests_properties(nova_spacetime_storage_quadratic
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_spacetime_storage_temporal
        COMMAND nova_spacetime_storage temporal compact)
    set_tests_properties(nova_spacetime_storage_temporal
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_spacetime_storage_temporal_adaptive
        COMMAND nova_spacetime_storage temporal-adaptive compact)
    set_tests_properties(nova_spacetime_storage_temporal_adaptive
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    add_test(NAME nova_spacetime_storage_temporal_rounded
        COMMAND nova_spacetime_storage temporal-rounded compact)
    set_tests_properties(nova_spacetime_storage_temporal_rounded
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_adaptive_cubic_time
        verification/experiments/verify_adaptive_cubic_time.cpp)
    target_link_libraries(nova_adaptive_cubic_time PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_cubic_time)
    nova_assert_unique_target_sources(nova_adaptive_cubic_time)
    foreach(scheme IN ITEMS cn be)
        add_test(NAME nova_adaptive_cubic_time_${scheme} COMMAND nova_adaptive_cubic_time ${scheme})
        set_tests_properties(nova_adaptive_cubic_time_${scheme}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    foreach(scheme IN ITEMS cn be)
        add_test(NAME nova_adaptive_cubic_time_${scheme}_ic0
            COMMAND nova_adaptive_cubic_time ${scheme} ic0)
        set_tests_properties(nova_adaptive_cubic_time_${scheme}_ic0
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_test(NAME nova_adaptive_cubic_time_be_cache_release
        COMMAND nova_adaptive_cubic_time be ic0 release)
    set_tests_properties(nova_adaptive_cubic_time_be_cache_release
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_test(NAME nova_adaptive_cubic_time_be_release_both
        COMMAND nova_adaptive_cubic_time be ic0 release-both)
    set_tests_properties(nova_adaptive_cubic_time_be_release_both
        PROPERTIES LABELS thermal_m2 TIMEOUT 120)

    add_executable(nova_adaptive_material_routes
        verification/experiments/profile_adaptive_material_routes.cpp)
    target_link_libraries(nova_adaptive_material_routes PRIVATE NOVA::Core)
    nova_enable_warnings(nova_adaptive_material_routes)
    nova_assert_unique_target_sources(nova_adaptive_material_routes)
    foreach(route IN ITEMS ss sd ds dd)
        add_test(NAME nova_adaptive_material_route_${route}
            COMMAND nova_adaptive_material_routes 8 ${route})
        set_tests_properties(nova_adaptive_material_route_${route}
            PROPERTIES LABELS thermal_m2 TIMEOUT 120)
    endforeach()

    add_executable(nova_fvm_layered_transient_3d
        verification/experiments/verify_fvm_layered_transient_3d.cpp)
    target_link_libraries(nova_fvm_layered_transient_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_layered_transient_3d)
    nova_assert_unique_target_sources(nova_fvm_layered_transient_3d)
    foreach(mode IN ITEMS cn be wrong-wall capped)
        add_test(NAME nova_fvm_layered_transient_3d_${mode}
            COMMAND nova_fvm_layered_transient_3d 8 ${mode})
        set_tests_properties(nova_fvm_layered_transient_3d_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()

    add_test(NAME nova_fvm_layered_transient_3d_cn_cache5
        COMMAND nova_fvm_layered_transient_3d 8 cn 5)
    set_tests_properties(nova_fvm_layered_transient_3d_cn_cache5
        PROPERTIES LABELS thermal_fvm TIMEOUT 120)

    add_executable(nova_fvm_layered_orthotropic_heat_3d
        verification/experiments/verify_fvm_layered_orthotropic_heat_3d.cpp)
    target_link_libraries(nova_fvm_layered_orthotropic_heat_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_layered_orthotropic_heat_3d)
    nova_assert_unique_target_sources(nova_fvm_layered_orthotropic_heat_3d)
    foreach(mode IN ITEMS mg ic0 capped)
        add_test(NAME nova_fvm_layered_orthotropic_heat_3d_${mode}
            COMMAND nova_fvm_layered_orthotropic_heat_3d 8 ${mode})
        set_tests_properties(nova_fvm_layered_orthotropic_heat_3d_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()
    foreach(mode IN ITEMS mg ic0 capped)
        add_test(NAME nova_fvm_layered_orthotropic_heat_3d_profile_${mode}
            COMMAND nova_fvm_layered_orthotropic_heat_3d 8 ${mode} --profile)
        set_tests_properties(nova_fvm_layered_orthotropic_heat_3d_profile_${mode}
            PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    endforeach()

    add_executable(nova_fvm_steady_warm_start_3d
        verification/experiments/verify_fvm_steady_warm_start_3d.cpp)
    target_link_libraries(nova_fvm_steady_warm_start_3d PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_steady_warm_start_3d)
    nova_assert_unique_target_sources(nova_fvm_steady_warm_start_3d)
    add_test(NAME nova_fvm_steady_warm_start_3d COMMAND nova_fvm_steady_warm_start_3d 12 cold-first)
    add_test(NAME nova_fvm_steady_warm_start_3d_profile
        COMMAND nova_fvm_steady_warm_start_3d 12 warm-first --profile)
    set_tests_properties(nova_fvm_steady_warm_start_3d_profile PROPERTIES LABELS thermal_fvm TIMEOUT 120)
    set_tests_properties(nova_fvm_steady_warm_start_3d PROPERTIES LABELS thermal_fvm TIMEOUT 120)

    add_executable(nova_fvm_wall_heat_3d_reference
        verification/experiments/verify_fvm_wall_heat_3d.cpp)
    target_link_libraries(nova_fvm_wall_heat_3d_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_wall_heat_3d_reference)
    nova_assert_unique_target_sources(nova_fvm_wall_heat_3d_reference)
    add_test(NAME nova_fvm_wall_heat_3d_reference COMMAND nova_fvm_wall_heat_3d_reference 16)
    add_test(NAME nova_fvm_wall_heat_3d_independent_reference
        COMMAND nova_fvm_wall_heat_3d_reference 16 --independent)

    add_executable(nova_fvm_adaptive_storage_3d_reference
        verification/experiments/verify_fvm_adaptive_storage_3d.cpp)
    target_link_libraries(nova_fvm_adaptive_storage_3d_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_adaptive_storage_3d_reference)
    nova_assert_unique_target_sources(nova_fvm_adaptive_storage_3d_reference)
    add_test(NAME nova_fvm_adaptive_storage_3d_reference COMMAND nova_fvm_adaptive_storage_3d_reference 12)

    add_executable(nova_fvm_cell_transfer_3d_reference
        verification/experiments/verify_fvm_cell_transfer_3d.cpp)
    target_link_libraries(nova_fvm_cell_transfer_3d_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_fvm_cell_transfer_3d_reference)
    nova_assert_unique_target_sources(nova_fvm_cell_transfer_3d_reference)
    add_test(NAME nova_fvm_cell_transfer_3d_reference COMMAND nova_fvm_cell_transfer_3d_reference)

    add_executable(nova_cartesian_optical_heat_3d_reference
        verification/experiments/verify_cartesian_optical_heat_3d.cpp)
    target_link_libraries(nova_cartesian_optical_heat_3d_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_cartesian_optical_heat_3d_reference)
    nova_assert_unique_target_sources(nova_cartesian_optical_heat_3d_reference)
    add_test(NAME nova_cartesian_optical_heat_3d_reference COMMAND nova_cartesian_optical_heat_3d_reference)

    add_executable(nova_csr_triplet_assembly_reference
        verification/experiments/verify_csr_triplet_assembly.cpp)
    target_link_libraries(nova_csr_triplet_assembly_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_csr_triplet_assembly_reference)
    nova_assert_unique_target_sources(nova_csr_triplet_assembly_reference)
    add_test(NAME nova_csr_triplet_assembly_ordered COMMAND nova_csr_triplet_assembly_reference ordered)
    add_test(NAME nova_csr_triplet_assembly_scrambled COMMAND nova_csr_triplet_assembly_reference scrambled)

    add_executable(nova_elastic_reactions_3d_reference
        verification/experiments/verify_elastic_reactions_3d.cpp)
    target_link_libraries(nova_elastic_reactions_3d_reference PRIVATE NOVA::Core)
    nova_enable_warnings(nova_elastic_reactions_3d_reference)
    nova_assert_unique_target_sources(nova_elastic_reactions_3d_reference)
    add_test(NAME nova_elastic_reactions_3d_reference COMMAND nova_elastic_reactions_3d_reference)
    add_test(NAME nova_elastic_sliding_3d_reference COMMAND nova_elastic_reactions_3d_reference --sliding)
    add_test(NAME nova_elastic_settlement_3d_reference COMMAND nova_elastic_reactions_3d_reference --sliding --settlement)

    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(Python3_Interpreter_FOUND)
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            add_test(NAME nova_thermal_m1_preflight_only
                COMMAND "${Python3_EXECUTABLE}" -B
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_thermal_m1_preflight.py")
            set_tests_properties(nova_thermal_m1_preflight_only PROPERTIES LABELS thermal_m1 TIMEOUT 30)
        endif()
        add_test(NAME nova_thermal_m2_analytical_oracle
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_thermal_m2_reference.py")
        set_tests_properties(nova_thermal_m2_analytical_oracle PROPERTIES LABELS thermal_m2 TIMEOUT 30)
        add_executable(nova_tensor_checkpoint_restart
            verification/experiments/verify_tensor_checkpoint_restart.cpp)
        target_link_libraries(nova_tensor_checkpoint_restart PRIVATE NOVA::Core)
        nova_enable_warnings(nova_tensor_checkpoint_restart)
        nova_assert_unique_target_sources(nova_tensor_checkpoint_restart)
        add_test(NAME nova_tensor_checkpoint_restart
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_tensor_checkpoint_restart.py"
                "$<TARGET_FILE:nova_tensor_checkpoint_restart>")
        set_tests_properties(nova_tensor_checkpoint_restart PROPERTIES LABELS thermal_m2 TIMEOUT 120)
        add_executable(nova_dynamic_capacity_checkpoint_restart
            verification/experiments/verify_tensor_checkpoint_restart.cpp)
        target_compile_definitions(nova_dynamic_capacity_checkpoint_restart
            PRIVATE NOVA_RESTART_CUBIC_CAPACITY)
        target_link_libraries(nova_dynamic_capacity_checkpoint_restart PRIVATE NOVA::Core)
        nova_enable_warnings(nova_dynamic_capacity_checkpoint_restart)
        nova_assert_unique_target_sources(nova_dynamic_capacity_checkpoint_restart)
        add_test(NAME nova_dynamic_capacity_checkpoint_restart
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_tensor_checkpoint_restart.py"
                "$<TARGET_FILE:nova_dynamic_capacity_checkpoint_restart>" 8
                "$<TARGET_FILE:nova_tensor_checkpoint_restart>")
        set_tests_properties(nova_dynamic_capacity_checkpoint_restart PROPERTIES LABELS thermal_m2 TIMEOUT 120)
        add_executable(nova_adaptive_nonlinear_restart_3d
            verification/experiments/verify_adaptive_nonlinear_restart_3d.cpp)
        target_link_libraries(nova_adaptive_nonlinear_restart_3d PRIVATE NOVA::Core)
        nova_enable_warnings(nova_adaptive_nonlinear_restart_3d)
        nova_assert_unique_target_sources(nova_adaptive_nonlinear_restart_3d)
        add_test(NAME nova_adaptive_nonlinear_restart_3d
            COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/check_adaptive_nonlinear_restart_3d.py"
                "$<TARGET_FILE:nova_adaptive_nonlinear_restart_3d>")
        foreach(suite wall generated persistence)
            add_test(NAME nova_thermal_project_${suite}
                COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
                "${suite}" "$<TARGET_FILE:nova-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/convecting_wall.nova")
        endforeach()
        add_test(NAME nova_thermal_project_cube
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            cube "$<TARGET_FILE:nova-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/internally_heated_cube.nova")
        add_test(NAME nova_thermal_project_anisotropic
            COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_thermal_project.py"
            anisotropic "$<TARGET_FILE:nova-run>" "${CMAKE_CURRENT_SOURCE_DIR}/examples/projects/anisotropic_wall.nova")
    endif()
    add_executable(nova_optics_reference_tests tests/test_optics_reference.cpp)
    target_link_libraries(nova_optics_reference_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_optics_reference_tests)
    nova_assert_unique_target_sources(nova_optics_reference_tests)
    add_test(NAME nova_optics_reference_tests COMMAND nova_optics_reference_tests)
    add_executable(nova_optical_helmholtz_1d_tests tests/test_optical_helmholtz_1d.cpp)
    target_link_libraries(nova_optical_helmholtz_1d_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_optical_helmholtz_1d_tests)
    nova_assert_unique_target_sources(nova_optical_helmholtz_1d_tests)
    add_test(NAME nova_optical_helmholtz_1d_tests COMMAND nova_optical_helmholtz_1d_tests)

    add_executable(nova_optical_oblique_helmholtz_1d_tests tests/test_optical_oblique_helmholtz_1d.cpp)
    target_link_libraries(nova_optical_oblique_helmholtz_1d_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_optical_oblique_helmholtz_1d_tests)
    nova_assert_unique_target_sources(nova_optical_oblique_helmholtz_1d_tests)
    add_test(NAME nova_optical_oblique_helmholtz_1d_tests COMMAND nova_optical_oblique_helmholtz_1d_tests)

    add_executable(nova_coherent_two_port_tests tests/test_coherent_two_port.cpp)
    target_link_libraries(nova_coherent_two_port_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_coherent_two_port_tests)
    nova_assert_unique_target_sources(nova_coherent_two_port_tests)
    add_test(NAME nova_coherent_two_port_tests COMMAND nova_coherent_two_port_tests)

    add_executable(nova_photothermal_1d_tests tests/test_photothermal_1d.cpp)
    target_link_libraries(nova_photothermal_1d_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_photothermal_1d_tests)
    nova_assert_unique_target_sources(nova_photothermal_1d_tests)
    add_test(NAME nova_photothermal_1d_tests COMMAND nova_photothermal_1d_tests)

    add_executable(nova_helmholtz_power_audit_tests tests/test_helmholtz_power_audit.cpp)
    target_link_libraries(nova_helmholtz_power_audit_tests PRIVATE NOVA::Core)
    nova_enable_warnings(nova_helmholtz_power_audit_tests)
    nova_assert_unique_target_sources(nova_helmholtz_power_audit_tests)
    add_test(NAME nova_helmholtz_power_audit_tests COMMAND nova_helmholtz_power_audit_tests)

    # Positive and negative configure tests verify the source-duplication guard.
    add_test(NAME nova_source_guard_accepts_unique COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/source_guard_fixture"
        -B "${CMAKE_CURRENT_BINARY_DIR}/source_guard_positive" -DGUARD_DUPLICATE=OFF)
    add_test(NAME nova_source_guard_rejects_duplicate COMMAND "${CMAKE_COMMAND}"
        -S "${CMAKE_CURRENT_SOURCE_DIR}/tests/cmake/source_guard_fixture"
        -B "${CMAKE_CURRENT_BINARY_DIR}/source_guard_negative" -DGUARD_DUPLICATE=ON)
    set_tests_properties(nova_source_guard_rejects_duplicate PROPERTIES WILL_FAIL TRUE)
    if(NOVA_BUILD_EXAMPLES)
        if(Python3_Interpreter_FOUND)
            add_test(NAME nova_cartesian_photothermal_3d_example
                COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_cartesian_photothermal_3d_example.py"
                    "$<TARGET_FILE:nova_cartesian_photothermal_3d>")
            add_test(NAME nova_fvm_heat_pulses_3d_example
                COMMAND "${Python3_EXECUTABLE}"
                    "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_fvm_heat_pulses_3d_example.py"
                    "$<TARGET_FILE:nova_fvm_heat_pulses_3d>")
        endif()
        add_test(NAME nova_coherent_two_port_te_demo COMMAND nova_coherent_two_port te)
        add_test(NAME nova_coherent_two_port_tm_demo COMMAND nova_coherent_two_port tm)
        add_test(NAME nova_planar_photothermal_demo COMMAND nova_planar_photothermal)
        add_test(NAME nova_planar_photothermal_zero_irradiance COMMAND nova_planar_photothermal 0)
        add_test(NAME nova_diffusion_3d_smoke COMMAND nova_diffusion_3d)
        add_test(NAME nova_waveguide_modes_2d_smoke COMMAND nova_waveguide_modes_2d)
        set_tests_properties(nova_waveguide_modes_2d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "NOVA 2D scalar waveguide eigenmode reference")
        add_test(NAME nova_maxwell_cavity_sparse_3d_smoke COMMAND nova_maxwell_cavity_sparse_3d)
        set_tests_properties(nova_maxwell_cavity_sparse_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "NOVA sparse PEC cavity shift-invert")
        add_test(NAME nova_adaptive_diffusion_3d_smoke COMMAND nova_adaptive_diffusion_3d)
        set_tests_properties(nova_adaptive_diffusion_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "NOVA adaptive 3D diffusion demonstration")
        add_test(NAME nova_gmsh_diffusion_3d_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh" 7)
        add_test(NAME nova_gmsh_named_groups_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material solid 1 --temperature fixed-temperature 0 --heat-source solid 20)
        add_test(NAME nova_gmsh41_named_groups_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh"
            --material solid 1 --temperature fixed-temperature 0)
        add_test(NAME nova_gmsh_named_tensor_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material-tensor solid 1 1 1 0 0 0 --temperature fixed-temperature 0)
        add_test(NAME nova_tagged_wall_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --vtk "${CMAKE_CURRENT_BINARY_DIR}/two_layer_wall.vtk")
        add_test(NAME nova_tagged_heating_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --heat-source 11 120 --heat-source 22 360)
        add_test(NAME nova_tagged_flux_report_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --flux-report)
        set_tests_properties(nova_tagged_flux_report_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Net outward conductive heat rate")
        add_test(NAME nova_interior_jumps_3d_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --jump-report)
        set_tests_properties(nova_interior_jumps_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Interior flux-jump indicator")
        add_test(NAME nova_jump_report_rejects_mesh_only COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --check-mesh --jump-report)
        set_tests_properties(nova_jump_report_rejects_mesh_only PROPERTIES WILL_FAIL TRUE)
        add_test(NAME nova_energy_balance_3d_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 2 --material 22 6 --temperature 101 400
            --convection 102 12 300 --balance-report)
        set_tests_properties(nova_energy_balance_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "FEM signed energy balance defect")
        add_test(NAME nova_gmsh_mesh_quality_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh" --check-mesh)
        set_tests_properties(nova_gmsh_mesh_quality_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Minimum mean ratio")
        add_test(NAME nova_gmsh_mesh_quality_gate_reject COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --check-mesh --min-mean-ratio 0.9)
        set_tests_properties(nova_gmsh_mesh_quality_gate_reject PROPERTIES WILL_FAIL TRUE)
        add_test(NAME nova_gmsh_mesh_quality_msh41_smoke COMMAND nova_gmsh_diffusion_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh" --check-mesh)
        set_tests_properties(nova_gmsh_mesh_quality_msh41_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "Minimum mean ratio")
        if(Python3_Interpreter_FOUND)
            add_test(NAME nova_adaptive_diffusion_3d_vtk_verify
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_adaptive_diffusion_3d_vtk.py"
                "$<TARGET_FILE:nova_adaptive_diffusion_3d>")
            add_test(NAME nova_tagged_wall_verification COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_tagged_conduction_3d.py"
                "$<TARGET_FILE:nova_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh")
            add_test(NAME nova_gmsh_mesh_quality_analytical COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_quality_3d.py"
                "$<TARGET_FILE:nova_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh")
            add_test(NAME nova_gmsh_mesh_quality_analytical_msh41 COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_quality_3d.py"
                "$<TARGET_FILE:nova_gmsh_diffusion_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh")
            add_test(NAME nova_gmsh_transient_mesh_quality_analytical COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_quality_3d.py"
                "$<TARGET_FILE:nova_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh")
            add_test(NAME nova_thermal_m4_portable_result
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/experiments/test_thermal_m4_result.py"
                "$<TARGET_FILE:nova_gmsh_transient_heat_3d>")
            set_tests_properties(nova_thermal_m4_portable_result PROPERTIES LABELS thermal_m4 TIMEOUT 120)
            add_test(NAME nova_gmsh_transient_mesh_quality_analytical_msh41 COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_quality_3d.py"
                "$<TARGET_FILE:nova_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh")
        endif()
        add_test(NAME nova_tabulated_thermal_material_3d_smoke
            COMMAND nova_tabulated_thermal_material_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/tabulated_thermal_material_3d/synthetic.table" 300 3600 1)
        set_tests_properties(nova_tabulated_thermal_material_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "final_temperature_K=320[.]000")
        add_test(NAME nova_tabulated_thermal_material_3d_rejects_out_of_range
            COMMAND nova_tabulated_thermal_material_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/tabulated_thermal_material_3d/synthetic.table" 299 3600 1)
        set_tests_properties(nova_tabulated_thermal_material_3d_rejects_out_of_range PROPERTIES WILL_FAIL TRUE)

        add_test(NAME nova_transient_heat_3d_smoke COMMAND nova_transient_heat_3d)
        add_test(NAME nova_electrostatics_3d_smoke COMMAND nova_electrostatics_3d)
        add_test(NAME nova_electrothermal_3d_smoke COMMAND nova_electrothermal_3d)
        set_tests_properties(nova_transient_heat_3d_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "NOVA 3D transient heat demonstration")
        if(Python3_Interpreter_FOUND)
            add_test(NAME nova_transient_heat_3d_pvd_verify COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_transient_heat_3d_pvd.py"
                "$<TARGET_FILE:nova_transient_heat_3d>")
            add_test(NAME nova_gmsh_transient_heat_3d_verify
                COMMAND "${Python3_EXECUTABLE}"
                "${CMAKE_CURRENT_SOURCE_DIR}/verification/verify_gmsh_transient_heat_3d.py"
                "$<TARGET_FILE:nova_gmsh_transient_heat_3d>"
                "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh")
        endif()
        add_test(NAME nova_gmsh_transient_heat_3d_smoke
            COMMAND nova_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/examples/gmsh_diffusion_3d/two_layer_wall.msh"
            --material 11 1 --material 22 3 --capacity 11 2 --capacity 22 2
            --initial 300 --source 4 --dt 0.1 --steps 5 --scheme cn)
        add_test(NAME nova_gmsh_transient_heat_3d_named_groups_smoke
            COMMAND nova_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron.msh"
            --material solid 1 --capacity solid 1 --initial 300
            --temperature fixed-temperature 300 --dt 0.1 --steps 1)
        add_test(NAME nova_gmsh_transient_heat_3d_msh41_smoke
            COMMAND nova_gmsh_transient_heat_3d
            "${CMAKE_CURRENT_SOURCE_DIR}/tests/data/unit_tetrahedron41.msh"
            --material solid 1 --capacity solid 1 --initial 320
            --temperature fixed-temperature 320 --dt 0.1 --steps 1)
        set_tests_properties(nova_gmsh_transient_heat_3d_msh41_smoke PROPERTIES
            PASS_REGULAR_EXPRESSION "min_temperature 320 max_temperature 320")
        add_test(NAME nova_transient_heat_smoke COMMAND nova_transient_heat_2d)
        add_test(NAME nova_transient_flux_smoke COMMAND nova_transient_flux_2d)
        add_test(NAME nova_adaptive_heat_smoke COMMAND nova_adaptive_heat_2d)
    endif()
endif()

# Fail configuration when a concurrent integration adds a source twice.
# A duplicate could otherwise hide changes in generated build files or CI.
nova_assert_unique_target_sources(nova_core)
if(NOVA_BUILD_TESTS)
    nova_assert_unique_target_sources(nova_tests)
endif()
if(NOVA_BUILD_EXAMPLES)
    foreach(example IN ITEMS
        nova_poisson_1d nova_diffusion_2d nova_diffusion_3d
        nova_adaptive_diffusion_3d nova_gmsh_diffusion_3d nova_transient_heat_3d
        nova_gmsh_transient_heat_3d nova_electrostatics_3d nova_electrothermal_3d nova_transient_heat_2d nova_transient_flux_2d
        nova_adaptive_heat_2d nova_nonlinear_diffusion_1d nova_waveguide_modes_2d
        nova_maxwell_cavity_sparse_3d)
        nova_assert_unique_target_sources(${example})
    endforeach()
endif()

# Install a relocatable CMake package for downstream C++20 applications.
# This packages the experimental SDK, not a commercial release or license grant.
set(NOVA_INSTALL_CMAKE_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/NOVA")

install(TARGETS nova-run EXPORT NOVATargets RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
if(NOVA_BUILD_EXAMPLES)
    install(TARGETS nova_fvm_heat_pulses_3d nova_cartesian_photothermal_3d RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
endif()
install(FILES examples/projects/convecting_wall.nova examples/projects/internally_heated_cube.nova
    examples/projects/anisotropic_wall.nova
    DESTINATION "${CMAKE_INSTALL_DATADIR}/nova/projects")

install(TARGETS nova_core EXPORT NOVATargets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    INCLUDES DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
)
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/nova"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    FILES_MATCHING PATTERN "*.hpp"
)
configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/NOVAConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/NOVAConfig.cmake"
    INSTALL_DESTINATION "${NOVA_INSTALL_CMAKE_DIR}"
    PATH_VARS CMAKE_INSTALL_DATADIR
)
# NOVA is pre-1.0: do not promise compatibility across minor versions.
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/NOVAConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}"
    COMPATIBILITY SameMinorVersion
)
install(EXPORT NOVATargets
    FILE NOVATargets.cmake
    NAMESPACE NOVA::
    DESTINATION "${NOVA_INSTALL_CMAKE_DIR}"
)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/NOVAConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/NOVAConfigVersion.cmake"
    DESTINATION "${NOVA_INSTALL_CMAKE_DIR}"
)
