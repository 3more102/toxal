#include "toxal/physics/planar_absorption_heat_3d.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

int main() {
    using namespace toxal::physics;
    constexpr std::size_t n = 32;
    auto mesh = toxal::fem::make_box_mesh_3d(0,2,0,3,0,1,n,n,n).mesh;
    std::vector<double> aligned(n+1), offset(n+1), loss(n, 0.5/n);
    for (std::size_t i = 0; i <= n; ++i) {
        aligned[i] = static_cast<double>(i)/n;
        offset[i] = (i == 0 || i == n) ? aligned[i] : aligned[i] + 0.25/n;
    }
    const std::array names{"aligned_only", "nonmatching_aligned", "nonmatching_offset", "consistent_p1_offset"};
    const auto run = [&](std::size_t method) {
        if (method == 0)
            return project_planar_absorption_heat_3d(mesh,aligned,loss,4.0,6.0);
        if (method == 3)
            return project_planar_absorption_p1_heat_3d(mesh,offset,loss,4.0,6.0);
        return project_nonmatching_planar_absorption_heat_3d(
            mesh,method == 1 ? aligned : offset,loss,4.0,6.0);
    };
    const auto expected = run(0);
    if (expected.cell_density_W_m3 != run(1).cell_density_W_m3)
        throw std::runtime_error("aligned thermal sources changed");
    std::cout << "repetition,cells,mode,map_seconds,power_W\n" << std::setprecision(13);
    for (std::size_t repetition = 0; repetition < 8; ++repetition) {
        for (std::size_t order = 0; order < names.size(); ++order) {
            const auto mode = (order+repetition) % names.size();
            const auto start = std::chrono::steady_clock::now();
            const auto result = run(mode);
            const auto elapsed = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            // This uniform brick decomposition has equal tetrahedral volumes.
            const auto count = mesh.elements.size();
            const auto sum = std::accumulate(result.cell_density_W_m3.begin(),
                                            result.cell_density_W_m3.end(),0.0L);
            const auto power = sum * (6.0L / count);
            if (result.cell_density_W_m3.size() != count || std::abs(power-12.0L) > 1e-11L)
                throw std::runtime_error("mapped power differs from input");
            if (mode == 3) {
                const auto nodal = std::accumulate(result.nodal_load_W.begin(),
                                                   result.nodal_load_W.end(),0.0L);
                if (result.nodal_load_W.size() != mesh.nodes.size() || std::abs(nodal-12.0L) > 1e-11L)
                    throw std::runtime_error("P1 nodal source differs from input");
            }
            std::cout << repetition+1 << ',' << count << ',' << names[mode] << ','
                      << elapsed << ',' << power << '\n';
        }
    }
}
