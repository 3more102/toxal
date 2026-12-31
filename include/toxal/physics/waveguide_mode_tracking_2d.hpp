#pragma once
#include "toxal/physics/waveguide_modes_2d.hpp"

namespace toxal::physics {

struct WaveguideTrackingOptions2D {
    double minimum_squared_overlap{0.8}; // common P1 geometric mass metric
    double ambiguity_margin{0.05};       // absolute margin to runner-up
    double degeneracy_gap_tolerance{1e-8}; // squared index interval expansion
};
struct WaveguideTrackingGroup2D {
    std::vector<std::size_t> modes; // input-mode indices; unordered within group
};
struct WaveguideTrackingMatch2D {
    std::size_t previous_group{};
    std::size_t current_group{};
    // Conservative lower estimate of smallest squared principal cosine.
    // For singleton groups, exactly the squared normalized overlap (rounding aside).
    double squared_overlap_lower_estimate{};
};
struct WaveguideTrackingResult2D {
    bool inputs_resolved{}; // both solver runs converged with no light-line ambiguity
    std::vector<WaveguideTrackingGroup2D> previous_groups;
    std::vector<WaveguideTrackingGroup2D> current_groups;
    std::vector<WaveguideTrackingMatch2D> matches;
    std::vector<std::size_t> unmatched_previous;
    std::vector<std::size_t> unmatched_current;
};
// Experimental scalar modal continuation between converged results on exactly
// the same P1 mesh, polarization and Dirichlet plane set. Materials and
// wavelength may vary. Uses common geometric L2 mass, not physical power.
// At most 64 modes per snapshot. Residual intervals plus explicit gap
// tolerance determine degenerate groups. Equal-size reciprocal unique matches
// only; never identifies individual modes inside a matched degenerate space.
// Different mesh, invalid fields or linearly dependent mode groups throw;
// unresolved native inputs return inputs_resolved=false and no matches.
[[nodiscard]] WaveguideTrackingResult2D track_waveguide_modes_2d(
    const WaveguideModeProblem2D& previous_problem,
    const WaveguideModesResult2D& previous,
    const WaveguideModeProblem2D& current_problem,
    const WaveguideModesResult2D& current,
    const WaveguideTrackingOptions2D& options = {});
} // namespace toxal::physics
