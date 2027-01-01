#include "toxal/io/gmsh_tetrahedral.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    try {
        std::ifstream old(argv[1]);
        bool strict_rejected = false;
        try { static_cast<void>(toxal::io::read_gmsh_tetrahedra(old)); }
        catch (const std::invalid_argument&) { strict_rejected = true; }
        if (!strict_rejected) return 3;
        std::ifstream stream(argv[1]);
        std::vector<toxal::io::GmshInteriorInterface3D> interfaces;
        const auto imported = toxal::io::read_gmsh_tetrahedra(stream, interfaces);
        if (interfaces.size() != 2U || imported.mesh.nodes.size() != 12U ||
            imported.mesh.elements.size() != 12U) return 4;
        for (const auto& entry : interfaces) {
            if (entry.physical_tag != 77 || entry.cells[0] >= entry.cells[1]) return 5;
            const auto a = imported.volume_physical_tags.at(entry.cells[0]);
            const auto b = imported.volume_physical_tags.at(entry.cells[1]);
            if (std::min(a,b) != 11 || std::max(a,b) != 22) return 6;
            for (const auto vertex : entry.vertices) {
                if (imported.mesh.nodes.at(vertex).x != 0.5) return 7;
                for (const auto cell : entry.cells) {
                    const auto& tet = imported.mesh.elements.at(cell);
                    if (std::find(tet.begin(),tet.end(),vertex) == tet.end()) return 8;
                }
            }
        }
        if (std::count(imported.exterior_physical_tags.begin(),
                       imported.exterior_physical_tags.end(), 77)) return 9;
        std::cout << "Installed Gmsh SDK: strict path rejects, opt-in preserves two interfaces.\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
