#pragma once

#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace thermal_capacity_witness {
using namespace toxal::fem;

inline void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

inline double temperature(double x, double t) { return 2. + x + t; }
inline double stored_energy(double t) { return 23./6. + t*(39./16. + .375*t); }
inline double conductivity(double t, bool dynamic) { return .125 + (dynamic ? t/16. : 0.); }

inline TransientHeat3DProblem make_problem(unsigned n, bool cubic, bool dynamic_k) {
    auto box = make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n);
    TransientHeat3DProblem p;
    std::size_t flux_faces = 0;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](double x) {
            return std::all_of(face.begin(),face.end(),[&](auto i){ return box.mesh.nodes[i].x == x; });
        };
        if (on(0.) || on(1.)) {
            const double sign = on(0.) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign,dynamic_k](double,double,double,double t) { return sign*conductivity(t,dynamic_k); }});
            ++flux_faces;
        }
    }
    require(flux_faces == 4ULL*n*n, "incorrect flux face count");
    // Perturb only interior nodes, preserving the box boundary and exact
    // manufactured solution but breaking regular-cell cancellation.
    const double h = 1./static_cast<double>(n);
    for (auto& v : box.mesh.nodes) {
        if (v.x>0. && v.x<1. && v.y>0. && v.y<1. && v.z>0. && v.z<1.) {
            const double x=v.x, y=v.y, z=v.z;
            v.x += .11*h*std::sin(11.*y+5.*z);
            v.y += .08*h*std::sin(7.*z-3.*x);
            v.z += .09*h*std::sin(13.*x+2.*y);
        }
        p.initial_temperature.push_back(temperature(v.x,0.));
    }
    p.diffusion.mesh = std::move(box.mesh);
    if (dynamic_k) {
        p.time_dependent_diffusivity = [](double,double,double,double t) { return conductivity(t,true); };
    } else {
        p.diffusion.cell_diffusivity.assign(p.diffusion.mesh.elements.size(),conductivity(0.,false));
    }
    p.time_dependent_volumetric_capacity = [](double x,double y,double,double t) {
        return 1. + x + t*(1.+y)/4.;
    };
    p.time_dependent_source = [](double x,double y,double,double t) {
        return 1. + x + (1.+y)*(2.+x+2.*t)/4.;
    };
    p.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree;
    p.capacity_quadrature = cubic ? TransientHeatCapacityQuadrature3D::DegreeThree :
                                    TransientHeatCapacityQuadrature3D::DegreeTwo;
    return p;
}

} // namespace thermal_capacity_witness
