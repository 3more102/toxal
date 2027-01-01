cmake_minimum_required(VERSION 3.20)
project(TOXAL_Package_Consumer LANGUAGES CXX)

find_package(TOXAL 0.8 CONFIG REQUIRED)

add_executable(toxal_package_consumer main.cpp)
target_link_libraries(toxal_package_consumer PRIVATE TOXAL::Core)

add_executable(toxal_adaptive_refinement_consumer adaptive_refinement_consumer.cpp)
target_link_libraries(toxal_adaptive_refinement_consumer PRIVATE TOXAL::Core)

add_executable(toxal_elasticity_consumer elasticity_consumer.cpp)
target_link_libraries(toxal_elasticity_consumer PRIVATE TOXAL::Core)

add_executable(toxal_gmsh_interface_consumer gmsh_interface_consumer.cpp)
target_link_libraries(toxal_gmsh_interface_consumer PRIVATE TOXAL::Core)

include(CTest)
if(BUILD_TESTING)
    add_test(NAME toxal_installed_thermal_project
        COMMAND TOXAL::Runner solve "${TOXAL_PROJECT_EXAMPLE_DIR}/convecting_wall.toxal")
    set_tests_properties(toxal_installed_thermal_project PROPERTIES PASS_REGULAR_EXPRESSION "TOXAL_RESULT 1")
    add_test(NAME toxal_installed_package_consumer COMMAND toxal_package_consumer)
    add_test(NAME toxal_installed_elasticity_consumer COMMAND toxal_elasticity_consumer)
    add_test(NAME toxal_installed_adaptive_refinement_consumer COMMAND toxal_adaptive_refinement_consumer)
    add_test(NAME toxal_installed_gmsh_interface_consumer COMMAND toxal_gmsh_interface_consumer
        "${TOXAL_MESH_EXAMPLE_DIR}/tagged_interface_wall.msh")
    if(TARGET TOXAL::GmshDiffusion3D)
        find_package(Python3 COMPONENTS Interpreter REQUIRED)
        add_test(NAME toxal_installed_gmsh_reference
            COMMAND "${Python3_EXECUTABLE}" -B "${TOXAL_VERIFICATION_DIR}/verify_installed_gmsh_sdk.py"
                "$<TARGET_FILE:TOXAL::GmshDiffusion3D>" "${TOXAL_MESH_EXAMPLE_DIR}"
                "${TOXAL_DOCUMENTATION_DIR}" "${TOXAL_VERIFICATION_DIR}")
        if(TOXAL_GMSH_EXECUTABLE)
            add_test(NAME toxal_installed_external_gmsh_reference
                COMMAND "${Python3_EXECUTABLE}" -B "${TOXAL_VERIFICATION_DIR}/verify_installed_gmsh_sdk.py"
                    "$<TARGET_FILE:TOXAL::GmshDiffusion3D>" "${TOXAL_MESH_EXAMPLE_DIR}"
                    "${TOXAL_DOCUMENTATION_DIR}" "${TOXAL_VERIFICATION_DIR}"
                    --gmsh "${TOXAL_GMSH_EXECUTABLE}")
        endif()
    endif()
endif()
