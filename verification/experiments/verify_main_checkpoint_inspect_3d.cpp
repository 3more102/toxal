#include "toxal/io/thermal_checkpoint_3d.hpp"
#include "linux_process_peak.hpp"

#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>

int main(int argc, char** argv) {
    try {
        if (argc!=2 && !(argc==3 && std::string_view(argv[2])=="--wrong-mesh")) {
            throw std::invalid_argument("Usage: inspect CHECKPOINT [--wrong-mesh]");
        }
        auto box=toxal::fem::make_box_mesh_3d(0,1,0,.5,0,.25,128,128,128);
        if (argc==3) box.mesh.nodes.front().x=-1e-8;
        std::ifstream input(argv[1],std::ios::binary);
        if (!input) throw std::runtime_error("Cannot open checkpoint");
        const auto t0=std::chrono::steady_clock::now();
        const auto state=toxal::io::read_transient_heat_checkpoint_3d(input,box.mesh);
        const double read_seconds=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-t0).count();
        rusage mem{};
        if (getrusage(RUSAGE_SELF,&mem)!=0) throw std::runtime_error("Cannot measure RSS");
        std::cout << box.mesh.elements.size() << ',' << state.temperature.size() << ','
                  << std::hexfloat << state.time << ',' << state.temperature.back()
                  << std::defaultfloat << ',' << std::setprecision(17) << read_seconds << ','
                  << mem.ru_maxrss << ',' << thermal_witness::peak_virtual_kib() << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
