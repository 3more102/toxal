// Mechanical stage of one-way thermoelasticity with a prescribed sheet field.
#include "toxal/physics/linear_elasticity_3d.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <string>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
using namespace toxal;

template<typename T>
T read(T lo, T hi) {
    std::string word;
    if (!(std::cin >> std::setw(65) >> word) || word.size() > 64)
        throw std::invalid_argument("missing or oversized token");
    T v{};
    const auto end = word.data() + word.size();
    const auto parsed = std::from_chars(word.data(), end, v);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(v) || v < lo || v > hi)
        throw std::invalid_argument("invalid material, mesh, geometry or temperature");
    return v;
}

std::size_t subdivisions(std::size_t limit) {
    return read<std::size_t>(1, limit);
}

void solve() {
    const auto nx = subdivisions(16), ny = subdivisions(16), nz = subdivisions(4);
    const double w = read(.0001, 2.), h = read(.0001, 2.), t = read(1.e-6, .05);
    const double young = read(1.e4, 1.e12), poisson = read(-.95, .49);
    const double alpha = read(-.001, .001), reference = read(-273.15, 300.);
    std::vector<double> delta(nx * ny);
    for (auto& v : delta) {
        v = read(-1.e-7, 300.) - reference;
        if (std::abs(alpha * v) > .01) throw std::invalid_argument("thermal strain above 1% screening limit");
    }
    std::cin >> std::ws;
    if (!std::cin.eof()) throw std::invalid_argument("unexpected trailing field");

    physics::LinearElasticity3DProblem p;
    p.mesh = fem::make_box_mesh_3d(0., w, 0., h, 0., t, nx, ny, nz).mesh;
    const auto cells = p.mesh.elements.size();
    p.cell_materials.assign(cells, {young, poisson});
    p.cell_thermal_expansion_per_kelvin.assign(cells, alpha);
    p.recover_nodal_force_residual = true;
    // Three non-collinear anchors remove only the six rigid modes.
    for (std::size_t i = 0; i < p.mesh.nodes.size(); ++i) {
        const auto& a = p.mesh.nodes[i];
        if (a.z != 0.) continue;
        if (a.x == 0. && a.y == 0.) p.prescribed_displacements.push_back({i, {}, {true,true,true}});
        if (a.x == w && a.y == 0.) p.prescribed_displacements.push_back({i, {}, {false,true,true}});
        if (a.x == 0. && a.y == h) p.prescribed_displacements.push_back({i, {}, {false,false,true}});
    }
    if (p.prescribed_displacements.size() != 3) throw std::runtime_error("anchor identification failed");
    for (const auto& tet : p.mesh.elements) {
        double x = 0., y = 0.;
        for (auto i : tet) {
            x += p.mesh.nodes[i].x / 4;
            y += p.mesh.nodes[i].y / 4;
        }
        // Each tetrahedron lies in one projected pixel. Its centroid
        // selects the parent independently of the box generator's ordering.
        const auto ix = static_cast<std::size_t>(x / w * static_cast<double>(nx));
        const auto iy = static_cast<std::size_t>(y / h * static_cast<double>(ny));
        if (ix >= nx || iy >= ny) throw std::runtime_error("element outside sheet");
        p.cell_temperature_change_kelvin.push_back(delta.at(iy * nx + ix));
    }
    const auto result = physics::solve_linear_elasticity_3d(
        p, {20000, 1.e-10, 0., linalg::PreconditionerType::Jacobi});
    const auto& cg = result.linear_solver;
    if (!cg.converged) throw std::runtime_error("elasticity solve failed: " + cg.message);

    double peak = 0., max_force = 0.;
    for (const auto& d : result.displacement) peak = std::max(peak, std::hypot(d[0], d[1], d[2]));
    for (const auto& r : result.nodal_force_residual_N)
        max_force = std::max(max_force, std::hypot(r[0], r[1], r[2]));
    std::ostringstream out;
    out << std::setprecision(17)
        << "{\"iterations\":" << cg.iterations << ",\"initial_residual_N\":" << cg.initial_residual_norm
        << ",\"final_residual_N\":" << cg.residual_norm << ",\"max_nodal_imbalance_N\":" << max_force
        << ",\"strain_energy_J\":" << result.strain_energy_joules << ",\"peak_displacement_m\":" << peak
        << ",\"nodes_m\":[";
    for (std::size_t i = 0; i < p.mesh.nodes.size(); ++i) {
        const auto& a = p.mesh.nodes[i];
        out << (i ? ",[" : "[") << a.x << ',' << a.y << ',' << a.z << ']';
    }
    out << "],\"displacement_m\":[";
    for (std::size_t i = 0; i < result.displacement.size(); ++i) {
        const auto& d = result.displacement[i];
        out << (i ? ",[" : "[") << d[0] << ',' << d[1] << ',' << d[2] << ']';
    }
    out << "],\"tetrahedra\":[";
    for (std::size_t i = 0; i < cells; ++i) {
        const auto& e = p.mesh.elements[i];
        out << (i ? ",[" : "[") << e[0] << ',' << e[1] << ',' << e[2] << ',' << e[3] << ']';
    }
    out << "],\"delta_K\":[";
    for (std::size_t i = 0; i < cells; ++i) out << (i ? "," : "") << p.cell_temperature_change_kelvin[i];
    out << "],\"von_mises_Pa\":[";
    for (std::size_t i = 0; i < cells; ++i) {
        const auto& s = result.cell_stress[i];
        const double normal = std::hypot(s[0]-s[1], s[1]-s[2], s[2]-s[0]) / std::sqrt(2.);
        const double shear = std::sqrt(3.) * std::hypot(s[3], s[4], s[5]);
        out << (i ? "," : "") << std::hypot(normal, shear);
    }
    std::cout << out.str() << "]}\n";
}
} // namespace

int main() try {
    solve();
    return std::cout ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "sheet expansion: " << e.what() << '\n';
    return 1;
}
