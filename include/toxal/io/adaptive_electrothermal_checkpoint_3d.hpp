#pragma once

#include "toxal/fem/mesh3d.hpp"
#include "toxal/physics/adaptive_transient_electrothermal_3d.hpp"

#include <iosfwd>
#include <string>
#include <vector>

namespace toxal::io {

// Last committed adaptive two-half-step state only. The proposed timestep
// is retained so a restarted run uses the same controller proposal.
struct AdaptiveElectrothermalCheckpoint3D {
    double time{};
    std::vector<double> temperature;
    double next_time_step{};
    physics::AdaptiveTransientElectrothermal3DProgress progress{};
    // False only for a legacy v1 record: earlier attempt counts and energy
    // integrals cannot be reconstructed from temperature/time alone.
    bool progress_complete{true};
};

// Versioned v2 text record: validated mesh and temperatures, physical
// time, next timestep, caller-assigned model identity and all numerical
// settings that affect the adaptive controller and its nested solvers. v2
// additionally stores cumulative attempt counters and energy integrals;
// v1 input remains readable but marks progress_complete=false.
// Input model functions, source/BC callbacks and full attempt history are
// NOT serializable. model_id is an external identity token, not a computed
// physics checksum. The caller must recreate an equivalent physical model.
//
// The writer stages data before output, validates numerical state and does
// not change the caller's stream formatting. Application code is responsible
// for durable/atomic file replacement and checking stream closure.
void write_adaptive_electrothermal_checkpoint_3d(
    std::ostream& output,
    const fem::TetrahedralMesh3D& mesh,
    const std::string& model_id,
    const physics::AdaptiveTransientElectrothermal3DOptions& options,
    const AdaptiveElectrothermalCheckpoint3D& checkpoint
);

// Exact comparison against the caller's supplied numerical options,
// excluding the moving start time, initial dt and overwritten single-step
// working fields. Requires the same caller-provided model_id and mesh.
// Rejects format/version mismatch, truncated/extra data and nonfinite state.
[[nodiscard]] AdaptiveElectrothermalCheckpoint3D
read_adaptive_electrothermal_checkpoint_3d(
    std::istream& input,
    const fem::TetrahedralMesh3D& expected_mesh,
    const std::string& expected_model_id,
    const physics::AdaptiveTransientElectrothermal3DOptions& expected_options
);

} // namespace toxal::io
