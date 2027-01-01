#include "test_framework.hpp"
#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
#include "toxal/linalg/passive_graph_nonlinear_schedule.hpp"
#include "toxal/physics/optical_layer_absorption_log.hpp"
#include "toxal/physics/optical_log_sensitivity.hpp"
#include <array>
#include <cmath>
#include <numbers>

TOXAL_TEST(g6_wave3_capacity_remap_to_implicit_schedule){
 using namespace toxal::fvm;
 using namespace toxal::linalg;
 // Unit-volume finite model: remap preserves 1400 J modeled sensible energy
 // and produces C=5 J/K, T=280 K. On a 1 s source-only implicit interval with
 // 10 W input, the exact represented root is 282 K. A subsequent linear
 // grounded sink yields 235 K, below the optional activation threshold.
 const CartesianCellFaces3D s{{{0,0.5,1},{0,1},{0,1}}},d{{{0,1},{0,1},{0,1}}};
 const auto remap=transfer_capacity_weighted_temperature_3d(s,d,
    std::array<double,2>{1,9},std::array<double,2>{100,300});
 TOXAL_REQUIRE(remap.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(remap.temperature[0]==280&&remap.volumetric_capacity[0]==5);
 const NonlinearImplicitStep heat{remap.volumetric_capacity,{10},{{0,0,0}},{}};
 const NonlinearImplicitStep cool{remap.volumetric_capacity,{0},{{1,2,280}},{}};
 const auto r=propagate_nonlinear_implicit_schedule(std::array{heat,cool},remap.temperature);
 TOXAL_REQUIRE(r.status==NonlinearScheduleStatus::Certified&&r.completed_steps==2);
 TOXAL_REQUIRE(r.steps[0].lower[0]<=282&&r.steps[0].upper[0]>=282);
 TOXAL_REQUIRE(r.lower[0]<=235&&r.upper[0]>=235);
 TOXAL_REQUIRE(r.steps[0].representative[0]*5-remap.temperature[0]*5==10);
}
TOXAL_TEST(g6_wave3_optical_sensitivity_matches_absorption_power_balance){
 using namespace toxal::optics;
 // Independent centered difference of analytic per-layer absorption profile
 // versus sensitivity of R and log(T), for a resolvable passive normal stack.
 constexpr double wavelength=650e-9,du=0.0001;
 const std::array<Layer,2> layers{{{Complex{1.8,0.02},wavelength*0.37},{Complex{2.1,0.1},wavelength*0.22}}};
 const auto profile=normal_incidence_layer_absorption_log(wavelength,1.,1.3,layers);
 auto p=layers,m=layers;
 const double dd=du*wavelength/(2*std::numbers::pi);
 p[0].thickness_m+=dd;m[0].thickness_m-=dd;
 const auto plus=normal_incidence_layer_absorption_log(wavelength,1.,1.3,p);
 const auto minus=normal_incidence_layer_absorption_log(wavelength,1.,1.3,m);
 const auto sens=normal_log_thickness_sensitivity(wavelength,1.,1.3,layers,0);
 const double fd=(plus.summed_absorption-minus.summed_absorption)/(2*du);
 const double derivative=-sens.reflectance_derivative-profile.response.transmittance*sens.log_transmittance_derivative;
 TOXAL_REQUIRE(std::abs(fd-derivative)<1e-7);
 TOXAL_REQUIRE(std::abs(profile.power_balance_residual)<1e-12);
}
