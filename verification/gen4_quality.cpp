#include "toxal/fem/mesh3d.hpp"
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main() {
    using namespace toxal::fem;
    TetrahedralMesh3D mesh;
    mesh.nodes.resize(4);
    mesh.elements.push_back({0,1,2,3});
    std::cout << std::setprecision(17);
    while (std::cin >> std::ws && !std::cin.eof()) {
        for (auto& p : mesh.nodes)
            if (!(std::cin >> p.x >> p.y >> p.z)) return 2;
        try {
            const auto q = summarize_mesh_quality_3d(mesh);
            std::cout << q.total_volume << ' ' << q.minimum_mean_ratio << ' '
                      << q.minimum_dihedral_angle << '\n';
        } catch (const std::invalid_argument&) {
            std::cout << "rejected\n";
        }
    }
}
