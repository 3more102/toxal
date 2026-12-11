#include "toxal/fem/mesh3d.hpp"
#include "linux_process_peak.hpp"

#include <chrono>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <sys/resource.h>

int main(int argc,char** argv) {
    using Clock = std::chrono::steady_clock;
    try {
        const bool duplicate=argc==3 && std::string_view(argv[2])=="--duplicate";
        if (argc!=2 && !duplicate) {
            throw std::invalid_argument("Usage: verify BOUNDARY_TRACE [--duplicate]");
        }
        const auto begin=Clock::now();
        auto box=toxal::fem::make_box_mesh_3d(0,1,0,.5,0,.25,128,128,48);
        if (duplicate) {
            auto repeated=box.mesh.elements.front();
            std::swap(repeated[0],repeated[1]);
            box.mesh.elements.back()=repeated;
        }
        const double build=std::chrono::duration<double>(Clock::now()-begin).count();
        const auto check=Clock::now();
        box.mesh.validate();
        if (duplicate) throw std::runtime_error("A late duplicate was not rejected");
        const double validation=std::chrono::duration<double>(Clock::now()-check).count();
        if (box.mesh.elements.size()!=4718592 || box.mesh.nodes.size()!=815409 ||
            box.boundary_faces.size()!=114688) throw std::runtime_error("Wrong mesh shape");
        struct rusage usage{};
        if (getrusage(RUSAGE_SELF,&usage)!=0) throw std::runtime_error("Cannot measure RSS");
        const auto peak_vm=thermal_witness::peak_virtual_kib();
        std::ofstream trace(argv[1],std::ios::binary);
        if (!trace) throw std::runtime_error("Cannot open boundary trace");
        for (const auto& face : box.boundary_faces) {
            for (std::uint64_t vertex : face) {
                for (unsigned i=0;i<64;i+=8) trace.put(static_cast<char>((vertex>>i)&255U));
            }
        }
        trace.close();
        if (!trace) throw std::runtime_error("Cannot finish boundary trace");
        std::cout<<"cells,nodes,boundary_faces,build_s,validate_s,peak_RSS_KiB,peak_virtual_KiB\n"
                 <<std::setprecision(17)<<box.mesh.elements.size()<<','<<box.mesh.nodes.size()<<','
                 <<box.boundary_faces.size()<<','<<build<<','<<validation<<','
                 <<usage.ru_maxrss<<','<<peak_vm<<'\n';
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
