#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include "toxal/io/adaptive_nonlinear_heat_checkpoint_3d.hpp"

#include <fstream>
#include <iostream>
#include <locale>
#include <optional>
#include <stdexcept>
#include <string_view>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    constexpr std::uint64_t case_id = 1500;
    constexpr std::size_t split_after = 3;
    const std::string_view mode = argc >= 2 ? argv[1] : "";
    if (!((argc == 2 && mode == "whole") ||
          (argc == 3 && (mode == "save" || mode == "resume")))) {
        std::cerr << "Usage: toxal_adaptive_nonlinear_restart_3d whole | save FILE | resume FILE\n";
        return 2;
    }
    try {
        TransientHeat3DProblem p;
        p.diffusion.mesh = make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
        p.time_dependent_source = [](double,double,double,double t){ return 16*t; };
        const NonlinearHeatMaterial3D material{
             [](double){return SymmetricTensor3D{2,2,2,0,0,0};},
             [](double,double){ return 4.; }};
        NonlinearHeatControllerOptions3D opts;
        opts.tolerance_kelvin = 4e-5;
        NonlinearHeatControllerState3D state;
        state.next_step = 0.2;
        state.temperature.assign(p.diffusion.mesh.nodes.size(),300.0);
        if (mode == "resume") {
            std::ifstream input(argv[2], std::ios::binary);
            state = toxal::io::read_adaptive_nonlinear_heat_checkpoint_3d(input,p.diffusion.mesh,case_id);
        }
        std::cout.imbue(std::locale::classic());
        std::cout << std::hexfloat;
        while (const auto step = advance_adaptive_nonlinear_heat_3d(p,material,opts,state)) {
            for (const auto& a : step->attempts) {
                std::cout << "attempt," << a.width << ',' << static_cast<int>(a.status);
                if (a.estimated_error_kelvin) std::cout << ',' << *a.estimated_error_kelvin;
                std::cout << '\n';
            }
            for (const auto& b : step->accepted_half_budgets)
                std::cout << "ledger," << b.time << ',' << b.heat_content << ',' << b.source_energy << ','
                          << b.neumann_energy << ',' << b.robin_energy << ',' << b.dirichlet_energy << ','
                          << b.balance_residual << '\n';
            std::cout << "field," << state.time << ',' << state.next_step << ',' << state.accepted_steps
                      << ',' << state.rejected_steps;
            for (const auto t : state.temperature) std::cout << ',' << t;
            std::cout << '\n';
            if (mode == "save" && state.accepted_steps == split_after) {
                std::ofstream file(argv[2],std::ios::binary|std::ios::trunc);
                toxal::io::write_adaptive_nonlinear_heat_checkpoint_3d(file,p.diffusion.mesh,state,case_id);
                file.close();
                if (!file) throw std::runtime_error("Failed to close checkpoint.");
                return 0;
            }
        }
        if (mode == "save") throw std::runtime_error("Requested split not reached.");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
