#pragma once

namespace toxal::fvm {

enum class HeatTimeScheme { BackwardEuler, CrankNicolson };
enum class HeatRunState { Complete, LinearNonconvergence, EnergyLimit };

} // namespace toxal::fvm
