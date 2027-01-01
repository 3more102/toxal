#pragma once
#include "toxal/physics/optical_layer_absorption_log.hpp"
#include <variant>
namespace toxal::optics {
// Dimensionless surface admittance g=Z0*sigma for a zero-thickness sheet.
// Passive if Re(g)>=0; imaginary part may have either sign. The declared
// sheet is not represented by an artificial dielectric-film thickness.
struct ConductiveOpticalSheet {Complex normalized_admittance;};
using SheetStackElement=std::variant<Layer,ConductiveOpticalSheet>;
struct ConductiveSheetStackResult {
    LogStackResult response;
    std::vector<LayerAbsorptionLog> absorbed; // element order; dielectric or surface
    double summed_absorption;
    double power_balance_residual;
};
// Normal incidence, nonmagnetic passive scalar dielectric layers and
// passive conductive sheets, real positive exterior indices. E continuous,
// H_left-H_right=gE at each sheet. Positive volume/surface absorption
// integrated independently. Same scalar phase-resolution domain as log stack.
[[nodiscard]] ConductiveSheetStackResult normal_incidence_conductive_sheet_stack(
    double wavelength_m,double incident_index,double exit_index,
    std::span<const SheetStackElement> elements);
}
