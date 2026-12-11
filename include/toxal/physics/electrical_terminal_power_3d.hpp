#pragma once

#include "toxal/physics/electrothermal_3d.hpp"

#include <span>
#include <vector>

namespace toxal::physics {

struct DCTerminalPower3D {
    int terminal_tag{};
    double voltage{};
    double outward_current_amperes{};
    double input_power_watts{};
};

struct DCTerminalPowerAudit3D {
    std::vector<DCTerminalPower3D> terminals;
    double total_input_power_watts{};
    double total_outward_current_amperes{};
    double terminal_minus_joule_watts{};
};

// A physical face-flux diagnostic for voltage-driven source-free DC
// conduction. terminal_tags follows electrical.dirichlet_faces in order;
// all terminal triangles need a positive tag and one shared voltage per
// tag. No nodal Dirichlet, current-source, Robin, or Neumann inputs.
// Uses owner-cell P1 fluxes (not weak Dirichlet reactions); mismatch is
// explicit and may be nonzero on coarse meshes. No solver is invoked.
[[nodiscard]] DCTerminalPowerAudit3D audit_dc_terminal_power_3d(
    const fem::ScalarDiffusion3DProblem& electrical,
    std::span<const int> terminal_tags,
    const DCJouleHeating3DResult& solved);

} // namespace toxal::physics
