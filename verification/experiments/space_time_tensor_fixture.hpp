#pragma once

#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <stdexcept>
#include <string_view>
#include <utility>

// Shared manufactured physics, not a production solver dependency.
namespace thermal_tensor_witness {
using namespace toxal::fem;
inline void check(bool valid, const char* message) {
    if (!valid) throw std::runtime_error(message);
}
inline double temperature(double x, double y, double z, double t) {
    return 2. + x + 2. * y + 3. * z + t / 4.;
}
inline double storage(double t) { return (1. + t / 4.) * (5. + t / 4.); }

inline TransientHeat3DProblem make_problem(unsigned n, std::string_view mode) {
    auto box = make_box_mesh_3d(0., 1., 0., 1., 0., 1., n, n, n);
    TransientHeat3DProblem p;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](auto coordinate, double limit) {
            return std::all_of(face.begin(), face.end(), [&](auto node) {
                return coordinate(box.mesh.nodes[node]) == limit;
            });
        };
        const auto x = [](auto v) { return v.x; };
        const auto y = [](auto v) { return v.y; };
        const auto z = [](auto v) { return v.z; };
        if (on(x, 0.)) {
            p.time_dependent_dirichlet_faces.push_back({face, temperature});
        } else if (on(x, 1.)) {
            p.time_dependent_robin_faces.push_back({face,
                [](double, double, double, double t) { return 2. + t; },
                [](double x0, double y0, double z0, double t) {
                    return temperature(x0, y0, z0, t) + (5.75 + t / 4.) / (2. + t);
                }});
        } else if (on(y, 0.) || on(y, 1.)) {
            const double sign = on(y, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double x0, double, double, double) { return sign * (7.625 + x0 / 4.); }});
        } else {
            check(on(z, 0.) || on(z, 1.), "unclassified boundary face");
            const double sign = on(z, 0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double, double, double, double) { return sign * 6.5; }});
        }
    }
    check(p.time_dependent_dirichlet_faces.size() == 2ULL*n*n &&
          p.time_dependent_robin_faces.size() == 2ULL*n*n &&
          p.time_dependent_neumann_faces.size() == 8ULL*n*n, "wrong face counts");
    p.diffusion.mesh = std::move(box.mesh);
    const auto& nodes = p.diffusion.mesh.nodes;
    for (const auto& v : nodes) p.initial_temperature.push_back(temperature(v.x, v.y, v.z, 0.));
    p.time_dependent_diffusivity_tensor = [mode](double x, double, double, double t) {
        return SymmetricTensor3D{4. + x * (1. + (mode == "frozen" ? 0. : t/4.)), 3., 2.,
            mode == "diagonal" ? 0. : .5 + x/4.,
            mode == "diagonal" ? 0. : -.25, mode == "diagonal" ? 0. : .375};
    };
    p.time_dependent_volumetric_capacity = [](double, double, double, double t) { return 1. + t/4.; };
    p.time_dependent_source = [](double x, double y, double z, double t) {
        return -.75 + x/4. + y/2. + 3.*z/4. - t/8.;
    };
    return p;
}

} // namespace thermal_tensor_witness
