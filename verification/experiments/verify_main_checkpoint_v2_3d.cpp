#include "toxal/io/thermal_checkpoint_3d.hpp"
#include "linux_process_peak.hpp"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <sys/resource.h>

int main(int argc, char** argv) {
    try {
        const std::string_view command=argc>=3 ? argv[2] : "";
        if (!(argc==2 || (argc==3 && (command=="--wrong-mesh" || command=="--verified")) ||
              (argc==4 && (command=="--to-v2" || command=="--to-v1")))) {
            throw std::invalid_argument(
                "Usage: inspect CHECKPOINT [--wrong-mesh | --verified | --to-v1 FILE | --to-v2 FILE]");
        }
        const char* profile_arg=std::getenv("TOXAL_CHECKPOINT_PROFILE");
        const std::string_view profile=profile_arg ? profile_arg : "max";
        if (profile!="max" && profile!="stretch" && profile!="wide") {
            throw std::invalid_argument("Unsupported checkpoint mesh profile");
        }
        const auto width=profile=="wide" ? 64U : 128U;
        const auto depth=profile=="wide" ? 32U : profile=="stretch" ? 192U : 128U;
        auto box=toxal::fem::make_box_mesh_3d(0,1,0,.5,0,.25,width,width,depth);
        if (command=="--wrong-mesh") box.mesh.nodes.front().x=-1e-8;
        std::ifstream input(argv[1],std::ios::binary);
        if (!input) throw std::runtime_error("Cannot open checkpoint");
        const auto t0=std::chrono::steady_clock::now();
        const auto state=command=="--verified"
            ? toxal::io::read_verified_transient_heat_checkpoint_3d(input,box.mesh)
            : toxal::io::read_transient_heat_checkpoint_3d(input,box.mesh);
        const double read_seconds=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-t0).count();
        if (argc==4) {
            const std::filesystem::path destination(argv[3]);
            auto staging=destination;
            staging+=".partial";
            if (std::filesystem::exists(destination) || std::filesystem::exists(staging)) {
                throw std::runtime_error("Refusing to replace a file in a transcode witness");
            }
            std::ofstream output(staging,std::ios::binary);
            if (!output) throw std::runtime_error("Cannot open staging file");
            if (command=="--to-v2") {
                toxal::io::write_checksummed_transient_heat_checkpoint_3d(output,box.mesh,state.time,state.temperature);
            } else {
                toxal::io::write_transient_heat_checkpoint_3d(output,box.mesh,state.time,state.temperature);
            }
            output.close();
            if (!output) throw std::runtime_error("Could not close staged checkpoint");
            std::filesystem::rename(staging,destination);
        }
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
