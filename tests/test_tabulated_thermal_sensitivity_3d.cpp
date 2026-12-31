#include "test_framework.hpp"
#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <sstream>
#include <limits>
#include <cmath>
#include <stdexcept>

namespace {
constexpr auto header = "TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
auto read(const std::string& rows) {
    std::istringstream stream(std::string(header)+rows);
    return toxal::model::read_tabulated_thermal_material_3d_with_sensitivity(stream);
}
}
TOXAL_TEST(tabulated_material_sensitivity_one_sided_at_knots) {
    const auto a=read("300 100 2 3 4 0 0 0\n310 200 4 5 6 1 0 0\n330 240 6 7 8 0 1 0\n");
    const auto first=a.sensitivity(300);
    TOXAL_REQUIRE(!first.below && first.above);
    TOXAL_REQUIRE(first.above->capacity_per_kelvin==10);
    const auto knot=a.sensitivity(310);
    TOXAL_REQUIRE(knot.below && knot.above);
    TOXAL_REQUIRE(knot.below->capacity_per_kelvin==10 && knot.above->capacity_per_kelvin==2);
    TOXAL_REQUIRE(knot.below->conductivity_per_kelvin.xy==.1);
    TOXAL_REQUIRE(knot.above->conductivity_per_kelvin.xy==-.05);
    const auto inside=a.sensitivity(315);
    TOXAL_REQUIRE(inside.below && inside.above);
    TOXAL_REQUIRE(inside.below->capacity_per_kelvin==2 && inside.above->capacity_per_kelvin==2);
    TOXAL_REQUIRE(inside.capacity==210);
    TOXAL_REQUIRE(inside.conductivity.xx==a.material.conductivity(315).xx);
    TOXAL_REQUIRE(inside.capacity==a.material.enthalpy_secant(315,315));
    const auto last=a.sensitivity(330);
    TOXAL_REQUIRE(last.below && !last.above);
}
TOXAL_TEST(tabulated_material_sensitivity_handles_overflowing_cross_difference) {
    const auto a=read("1 1 1.7e308 1.7e308 1 -1e308 0 0\n1e308 2 1.7e308 1.7e308 1 1e308 0 0\n");
    const auto point=a.sensitivity(5e307);
    TOXAL_REQUIRE_NEAR(point.below->conductivity_per_kelvin.xy,2.,2e-15);
    TOXAL_REQUIRE_NEAR(point.above->conductivity_per_kelvin.xy,2.,2e-15);
    TOXAL_REQUIRE(std::isfinite(point.conductivity.xy));
}
TOXAL_TEST(tabulated_material_sensitivity_rejects_unrepresentable_or_unavailable_query) {
    const auto a=read("300 1 1 1 1 0 0 0\n300.00000000000006 1e308 1 1 1 0 0 0\n");
    bool overflow=false;
    try {(void)a.sensitivity(300);} catch(const std::overflow_error&) {overflow=true;}
    TOXAL_REQUIRE(overflow);
    TOXAL_REQUIRE(a.material.enthalpy_secant(300,300)==1);
    for(double t:{299.,301.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        bool invalid=false;
        try {(void)a.sensitivity(t);} catch(const std::invalid_argument&) {invalid=true;}
        TOXAL_REQUIRE(invalid);
    }
}

TOXAL_TEST(tabulated_material_sensitivity_grouped_reader_preserves_ordinary_law) {
    std::ostringstream text;
    text<<header;
    for(int i=0;i<64;++i)
        text<<300+i<<' '<<100+i<<" 2 3 4 0 0 0\n";
    std::istringstream first(text.str()),second(text.str()),third(text.str());
    auto ordinary=toxal::model::read_tabulated_thermal_material_3d(first);
    auto grouped=toxal::model::read_tabulated_thermal_material_3d_with_sensitivity(second,true);
    auto sequential=toxal::model::read_tabulated_thermal_material_3d_with_sensitivity(third,false);
    for(double t:{300.,301.5,320.,340.25,363.}){
        const auto g=grouped.sensitivity(t);
        TOXAL_REQUIRE(g.capacity==ordinary.enthalpy_secant(t,t));
        TOXAL_REQUIRE(g.capacity==sequential.sensitivity(t).capacity);
        if(g.below)TOXAL_REQUIRE(g.below->capacity_per_kelvin==1.);
        if(g.above)TOXAL_REQUIRE(g.above->capacity_per_kelvin==1.);
    }
    TOXAL_REQUIRE_NEAR(grouped.material.enthalpy_secant(300,363),131.5,1e-12);
    TOXAL_REQUIRE(grouped.material.enthalpy_secant(301,302)==ordinary.enthalpy_secant(301,302));
    bool rejected=false;
    try {(void)read("300 100 2 3 4 0 0 0\n299 100 2 3 4 0 0 0\n");}
    catch(const std::invalid_argument&) {rejected=true;}
    TOXAL_REQUIRE(rejected);
}
