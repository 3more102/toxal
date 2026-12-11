#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <stdexcept>
#include <string_view>

namespace {
double parse_number(std::string_view text, const char* name) {
    double value = 0;
    const auto end = text.data() + text.size();
    const auto [position, error] = std::from_chars(text.data(), end, value);
    if (error != std::errc{} || position != end || !std::isfinite(value)) {
        throw std::invalid_argument(name);
    }
    return value;
}
}

int main(int argc, char** argv) {
    using namespace toxal::fem;
    if (argc != 5) {
        std::cerr << "Usage: toxal_tabulated_thermal_material_3d TABLE START_K SOURCE_W_PER_M3 STEP_S\n";
        return 2;
    }
    try {
        std::ifstream input(argv[1], std::ios::binary);
        if (!input) throw std::invalid_argument("Cannot open the thermal material table.");
        const auto material = toxal::model::read_tabulated_thermal_material_3d(input);
        const double start = parse_number(argv[2], "Invalid starting temperature in kelvins.");
        const double source = parse_number(argv[3], "Invalid volumetric source in W/m³.");
        const double seconds = parse_number(argv[4], "Invalid step duration in seconds.");
        if (seconds <= 0) throw std::invalid_argument("Step duration must be positive.");
        static_cast<void>(material.enthalpy_secant(start, start));

        TransientHeat3DProblem problem;
        problem.diffusion.mesh = make_box_mesh_3d(0, 1, 0, 1, 0, 1, 2, 2, 2).mesh;
        problem.diffusion.source = [source](double, double, double) { return source; };
        problem.initial_temperature.assign(problem.diffusion.mesh.nodes.size(), start);
        NonlinearHeatStep3DOptions options;
        options.time_step = seconds;
        options.relaxation = 0.7;
        options.max_iterations = 80;
        const auto result = solve_nonlinear_heat_step_3d(problem, material, options);
        if (!result.converged) throw std::runtime_error("The nonlinear heat step did not converge.");

        const double final = result.temperature.front();
        std::cout.imbue(std::locale::classic());
        std::cout << std::fixed << std::setprecision(9)
                  << "final_temperature_K=" << final << "\n"
                  << "time_s=" << result.time << "\n"
                  << "tetrahedra=" << problem.diffusion.mesh.elements.size() << "\n";
    } catch (const std::exception& error) {
        std::cerr << "Thermal table example failed: " << error.what() << "\n";
        return 1;
    }
}
