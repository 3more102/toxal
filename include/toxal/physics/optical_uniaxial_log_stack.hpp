#pragma once
#include "toxal/physics/optical_oblique_log_stack.hpp"
namespace toxal::optics {
struct UniaxialDielectricLayer {
    Complex epsilon_t; // transverse relative permittivity
    Complex epsilon_z; // optic-axis relative permittivity (normal to layers)
    double thickness_m;
};
// Passive dielectric tensor diag(epsilon_t,epsilon_t,epsilon_z), both
// represented real parts strictly positive, imaginary parts nonnegative.
// Nonmagnetic, optic axis normal to interfaces; TE/TM decouple. Isotropic
// exterior indices real positive, normalized direct tangential coordinate
// s=k_parallel/k0. Hyperbolic/negative-real tensors, rotated optic axes,
// off-diagonal anisotropy and magnetism are outside this model.
// Finite log-power and tangential amplitude retained at optical opacity;
// critical/evanescent exit semantics match oblique_incidence_log_stack.
[[nodiscard]] ObliqueLogStackResult uniaxial_dielectric_log_stack(
    double wavelength_m,double incident_index,double exit_index,double tangential_index,
    Polarization polarization,std::span<const UniaxialDielectricLayer> layers);
}
