#pragma once

#include "toxal/physics/optical_helmholtz_power_audit.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace toxal::physics::detail {

inline void require_planar_optical_power_balance(const optics::Helmholtz1DResult& optical,
    const optics::HelmholtzPowerAudit& audit) {
    // Fluxes are normalized to unit incident power. Reject unresolved optical
    // balance rather than carrying a dubious loss field into heat.
    constexpr double tolerance = 1e-8;
    const auto misses = [](double x) { return !std::isfinite(x) || std::abs(x) > tolerance; };
    if (misses(optical.power_balance_residual)
        || misses(audit.max_interface_jump) || misses(audit.entrance_residual)
        || misses(audit.exit_residual)
        || std::any_of(audit.cells.begin(),audit.cells.end(),[&](const auto& cell) {
            return misses(cell.absorption_residual);
        }))
        throw std::runtime_error("Planar photothermal optical power audit failed.");
}

} // namespace toxal::physics::detail
