#include "toxal/physics/coherent_two_port.hpp"

#include <array>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <locale>
#include <numbers>
#include <string_view>

int main(int argc, char** argv) {
    using namespace toxal::optics;
    const std::string_view mode = argc == 2 ? argv[1] : "te";
    if (argc > 2 || (mode != "te" && mode != "tm")) {
        std::cerr << "Usage: toxal_coherent_two_port [te|tm]\n";
        return 2;
    }

    try {
        constexpr double lambda = 1.55e-6;
        constexpr double angle_deg = 35.0;
        constexpr double radians = std::numbers::pi_v<double> / 180.0;
        const std::array<Layer, 1> layers{{{{2.0, 0.3}, lambda / 5.0}}};
        const auto polarization = mode == "te" ? Polarization::te : Polarization::tm;
        const auto s = coherent_two_port(lambda, 1.0, 1.0, angle_deg * radians,
                                         polarization, layers);
        const double amplitude = std::sqrt(0.5); // Each port supplies half a power unit.
        std::cout.imbue(std::locale::classic());
        std::cout << std::setprecision(12) << "polarization=" << mode
                  << " wavelength_m=" << lambda << " incidence_deg=" << angle_deg
                  << "\nS11=" << s.s11 << " S12=" << s.s12
                  << " S21=" << s.s21 << " S22=" << s.s22
                  << "\nabsorptance_min=" << s.minimum_absorptance
                  << " absorptance_max=" << s.maximum_absorptance
                  << "\nphase_deg,left_re,left_im,right_re,right_im,incident,outgoing,absorbed\n";
        double even{};
        double odd{};
        for (int phase : {0, 90, 180, 270}) {
            const auto p = coherent_power(s, amplitude, std::polar(amplitude, phase * radians));
            if (std::abs(p.incident_power - 1.0) > 1.0e-12 ||
                p.absorbed_power < s.minimum_absorptance - 1.0e-12 ||
                p.absorbed_power > s.maximum_absorptance + 1.0e-12) {
                std::cerr << "Phase sweep left the predicted power bounds.\n";
                return 1;
            }
            if (phase == 0) even = p.absorbed_power;
            if (phase == 180) odd = p.absorbed_power;
            std::cout << phase << ',' << p.outgoing_left.real() << ',' << p.outgoing_left.imag()
                      << ',' << p.outgoing_right.real() << ',' << p.outgoing_right.imag()
                      << ',' << p.incident_power << ',' << p.outgoing_power << ','
                      << p.absorbed_power << '\n';
        }
        if (std::abs(even - odd) < 0.01) {
            std::cerr << "Expected measurable contrast for the example film.\n";
            return 1;
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
