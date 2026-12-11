#include "toxal/physics/electrical_terminal_power_3d.hpp"
#include "toxal/fem/p1_flux_3d.hpp"
#include "toxal/fem/tagged_boundary_flux_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace toxal::physics {
namespace {
bool close_voltage(double a, double b) {
    return std::isfinite(a) && std::isfinite(b) &&
           std::abs(a-b)<=64*std::numeric_limits<double>::epsilon()*std::max({1.,std::abs(a),std::abs(b)});
}
double finite_double(long double value) {
    if (!std::isfinite(value) || std::abs(value)>std::numeric_limits<double>::max())
        throw std::overflow_error("Electrical terminal audit exceeded the numeric range.");
    return static_cast<double>(value);
}
}

DCTerminalPowerAudit3D audit_dc_terminal_power_3d(
    const fem::ScalarDiffusion3DProblem& electrical,
    std::span<const int> terminal_tags,
    const DCJouleHeating3DResult& solved
) {
    if (electrical.source || !electrical.cell_source.empty() ||
        !electrical.neumann_faces.empty() || !electrical.robin_faces.empty() ||
        !electrical.dirichlet_constraints.empty() || electrical.dirichlet_faces.empty() ||
        terminal_tags.size()!=electrical.dirichlet_faces.size() ||
        !solved.electrical_solution.linear_solver.converged ||
        !std::isfinite(solved.total_joule_power_watts) || solved.total_joule_power_watts<0 ||
        solved.electrical_solution.values.size()!=electrical.mesh.nodes.size()) {
        throw std::invalid_argument("Terminal power audit requires a converged, source-free voltage-driven field.");
    }
    std::vector<fem::BoundaryFace3D> faces;
    faces.reserve(terminal_tags.size());
    std::map<int,double> voltage;
    for (std::size_t i=0;i<terminal_tags.size();++i) {
        const int tag=terminal_tags[i];
        const auto& condition=electrical.dirichlet_faces[i];
        if (tag<=0 || !condition.value) throw std::invalid_argument("Missing DC terminal tag or voltage.");
        for (const auto n:condition.face) {
            if (n>=electrical.mesh.nodes.size()) throw std::invalid_argument("Invalid DC terminal node.");
            const auto& p=electrical.mesh.nodes[n];
            const double v=condition.value(p.x,p.y,p.z);
            const auto [it,inserted]=voltage.try_emplace(tag,v);
            static_cast<void>(inserted);
            if (!close_voltage(v,it->second) || !close_voltage(v,solved.electrical_solution.values[n])) {
                throw std::invalid_argument("DC terminal voltage is inconsistent with an equipotential or solved field.");
            }
        }
        faces.push_back(condition.face);
    }
    const auto cell_flux=fem::evaluate_p1_tetrahedral_flux_3d(electrical,solved.electrical_solution.values);
    const auto face_flux=fem::evaluate_tagged_boundary_flux_3d(electrical.mesh,faces,terminal_tags,cell_flux);
    DCTerminalPowerAudit3D result;
    long double power=0,current=0;
    for (const auto& face:face_flux) {
        const double v=voltage.at(face.physical_tag);
        const long double p=-static_cast<long double>(v)*face.outward_heat_rate;
        power+=p;
        current+=face.outward_heat_rate;
        result.terminals.push_back({face.physical_tag,v,face.outward_heat_rate,finite_double(p)});
    }
    result.total_input_power_watts=finite_double(power);
    result.total_outward_current_amperes=finite_double(current);
    result.terminal_minus_joule_watts=finite_double(power-solved.total_joule_power_watts);
    return result;
}
} // namespace toxal::physics
