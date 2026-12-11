#pragma once

namespace nova::fvm {

enum class HeatTimeScheme { BackwardEuler, CrankNicolson };
enum class HeatRunState { Complete, LinearNonconvergence, EnergyLimit };

} // namespace nova::fvm
