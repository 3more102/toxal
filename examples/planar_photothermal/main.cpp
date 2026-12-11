#include "toxal/physics/optical_helmholtz_power_audit.hpp"
#include "toxal/physics/photothermal_1d.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <locale>
#include <string_view>
#include <vector>

int main(int argc, char** argv) {
    using namespace toxal::optics;
    double irradiance = 1.0e6; // W/m^2, normal to the illuminated film.
    if (argc == 2) {
        const std::string_view value = argv[1];
        const auto parsed = std::from_chars(value.data(), value.data() + value.size(), irradiance);
        if (parsed.ec != std::errc{} || parsed.ptr != value.data() + value.size() ||
            !std::isfinite(irradiance) || irradiance < 0.0) {
            std::cerr << "Incident irradiance must be a finite nonnegative number (W/m^2).\n";
            return 2;
        }
    } else if (argc > 2) {
        std::cerr << "Usage: toxal_planar_photothermal [incident_W_m2]\n";
        return 2;
    }

    try {
        constexpr double lambda = 1.55e-6;
        constexpr double ambient = 300.0;
        constexpr std::size_t cells = 96;
        constexpr double width = 0.60e-6;
        std::vector<double> nodes(cells + 1);
        std::vector<Complex> epsilon(cells);
        std::vector<double> conductivity(cells);
        for (std::size_t i = 0; i <= cells; ++i) {
            nodes[i] = width * static_cast<double>(i) / static_cast<double>(cells);
            if (i < cells) {
                // A transparent layer followed by a lossy layer.
                epsilon[i] = i < cells / 3 ? Complex{2.25, 0.0} : Complex{3.8, 0.85};
                conductivity[i] = i < cells / 3 ? 1.2 : 0.18;
            }
        }
        const auto optical = solve_helmholtz_1d(lambda, 1.0, 1.0, nodes, epsilon);
        const auto audit = audit_helmholtz_cell_power(lambda, 1.0, nodes, epsilon, optical);
        const auto thermal = solve_photothermal_1d(nodes, conductivity, optical,
                                                    irradiance, ambient, ambient);
        const double imbalance = std::max({std::abs(audit.entrance_residual),
                                           std::abs(audit.exit_residual),
                                           audit.max_interface_jump});
        const double expected = irradiance * optical.absorptance;
        const double tolerance = 1e-8 * std::max(1.0, irradiance);
        if (!std::isfinite(imbalance) || !std::isfinite(expected) || imbalance > 1e-8 ||
            std::abs(thermal.absorbed_power_W_m2 - expected) > tolerance ||
            std::abs(thermal.energy_residual_W_m2) > tolerance) {
            std::cerr << "The optical or thermal power balance failed.\n";
            return 1;
        }
        std::cout.imbue(std::locale::classic());
        std::cout << std::setprecision(12) << "incident_W_m2=" << irradiance
                  << " absorbed_W_m2=" << thermal.absorbed_power_W_m2
                  << " peak_K=" << *std::max_element(thermal.temperature_K.begin(),
                                                      thermal.temperature_K.end())
                  << " energy_residual_W_m2=" << thermal.energy_residual_W_m2 << '\n';
        std::cout << "x_left_m,x_right_m,absorptance,source_W_m3,"
                     "temperature_left_K,temperature_right_K,flux_left_W_m2,flux_right_W_m2\n";
        for (std::size_t i = 0; i < cells; ++i) {
            std::cout << nodes[i] << ',' << nodes[i + 1] << ',' << optical.cell_absorptance[i]
                      << ',' << thermal.cell_heat_W_m3[i]
                      << ',' << thermal.temperature_K[i] << ',' << thermal.temperature_K[i + 1]
                      << ',' << thermal.face_flux_W_m2[i] << ',' << thermal.face_flux_W_m2[i + 1]
                      << '\n';
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
