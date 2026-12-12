#include "toxal/fem/tagged_boundary_flux_3d.hpp"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    using namespace toxal::fem;
    if (argc != 2) return 2;
    const auto side = std::stoul(argv[1]);
    if (side < 2 || side > 64) return 2;
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,side,side,side);
    const std::vector<P1TetrahedralFlux3D> flux(box.mesh.elements.size(), {{}, {-2,0,0}});
    std::vector<int> tags;
    for (const auto& f : box.boundary_faces) {
        const auto x = [&](std::size_t i) { return box.mesh.nodes[f[i]].x; };
        tags.push_back(x(0)==0 && x(1)==0 && x(2)==0 ? 1 :
                       x(0)==1 && x(1)==1 && x(2)==1 ? 2 : 0);
    }
    const auto start = std::chrono::steady_clock::now();
    const auto rows = evaluate_tagged_boundary_flux_3d(box.mesh, box.boundary_faces, tags, flux);
    std::cerr << std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count() << '\n';
    if (rows.size()!=3 || std::abs(rows[1].outward_heat_rate-2)>1e-12 ||
        std::abs(rows[2].outward_heat_rate+2)>1e-12 || rows[0].outward_heat_rate!=0) return 1;
    std::cout << box.mesh.elements.size() << ' ' << tags.size() << '\n';
    for (const auto& row : rows) {
        std::cout << row.physical_tag << ' ' << row.face_count << ' ' << std::hexfloat
                  << row.area << ' ' << row.outward_heat_rate << '\n';
    }
}
