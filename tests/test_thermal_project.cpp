#include "test_framework.hpp"
#include "toxal/io/thermal_project.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <string_view>

namespace {
using namespace toxal::model;

ThermalProject fixture() {
    ThermalProject p;
    p.geometry.lengths_m = {0.5, 0.25, 0.125};
    p.mesh.divisions = {6, 2, 1};
    p.material.conductivity_w_m_k = std::nextafter(2.0, 3.0);
    p.boundaries[BoxSide::XMin] = FixedTemperature{400};
    p.boundaries[BoxSide::XMax] = Convection{12, 300};
    p.solver = {1000, 1e-13, 1e-14, toxal::linalg::PreconditionerType::Jacobi};
    return p;
}

class CommaDecimal : public std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
};

template<class F> bool rejects(F operation) {
    try { operation(); }
    catch (const std::invalid_argument&) { return true; }
    return false;
}
} // namespace

TOXAL_TEST(thermal_project_serialization_round_trips_in_si_independent_of_stream_locale) {
    auto p = fixture();
    p.boundaries[BoxSide::ZMax] = OutwardHeatFlux{-4.25};
    std::ostringstream out;
    out.imbue(std::locale(std::locale::classic(), new CommaDecimal));
    out << std::fixed << std::setprecision(1) << std::setw(12);
    toxal::io::write_thermal_project(out, p);
    TOXAL_REQUIRE(out.precision() == 1);
    TOXAL_REQUIRE(out.width() == 12);
    std::istringstream input(out.str());
    input.imbue(out.getloc());
    const auto restored = toxal::io::read_thermal_project(input);
    TOXAL_REQUIRE(restored.material.conductivity_w_m_k == p.material.conductivity_w_m_k);
    TOXAL_REQUIRE(restored.mesh.divisions == p.mesh.divisions);
    TOXAL_REQUIRE(std::get<OutwardHeatFlux>(restored.boundaries.at(BoxSide::ZMax)).watts_per_m2 == -4.25);
    std::ostringstream second;
    toxal::io::write_thermal_project(second, restored);
    TOXAL_REQUIRE(second.str() == out.str());
}

TOXAL_TEST(thermal_project_imports_legacy_headers_and_writes_current_format) {
    auto project=fixture();
    for (bool tensor:{false,true}) {
        if (tensor) project.material.conductivity_tensor_w_m_k=toxal::fem::SymmetricTensor3D{
            .xx=2.,.yy=3.,.zz=4.,.xy=0.,.xz=0.,.yz=0.};
        std::ostringstream canonical;
        toxal::io::write_thermal_project(canonical,project);
        const auto current=canonical.str();
        const std::string_view expected=tensor ? "TOXAL_PROJECT 2\n" : "TOXAL_PROJECT 1\n";
        TOXAL_REQUIRE(current.starts_with(expected));
        std::istringstream old("\x4e\x4f\x56\x41"+current.substr(5));
        std::ostringstream upgraded;
        toxal::io::write_thermal_project(upgraded,toxal::io::read_thermal_project(old));
        TOXAL_REQUIRE(upgraded.str()==current);
        std::istringstream invalid("OTHER"+current.substr(5));
        TOXAL_REQUIRE(rejects([&]{(void)toxal::io::read_thermal_project(invalid);}));
    }
}

TOXAL_TEST(thermal_project_named_sides_keep_their_geometry_after_remeshing) {
    auto p = fixture();
    for (unsigned axis = 0; axis < 3; ++axis) {
        for (unsigned reverse = 0; reverse < 2; ++reverse) {
            p.boundaries.clear();
            p.boundaries[static_cast<BoxSide>(2 * axis + reverse)] = FixedTemperature{300};
            p.boundaries[static_cast<BoxSide>(2 * axis + 1 - reverse)] = OutwardHeatFlux{-20};
            for (const std::size_t divisions : {2U, 5U}) {
                p.mesh.divisions = {3, 2, 1};
                p.mesh.divisions[axis] = divisions;
                const auto result = solve_thermal_project(p);
                for (std::size_t node = 0; node < result.mesh.nodes.size(); ++node) {
                    const auto& point = result.mesh.nodes[node];
                    const double coordinate = std::array{point.x, point.y, point.z}[axis];
                    const double distance = reverse == 0 ? coordinate : p.geometry.lengths_m[axis] - coordinate;
                    TOXAL_REQUIRE_NEAR(result.temperature.values[node], 300.0 + 10.0 * distance, 2e-8);
                }
                TOXAL_REQUIRE_NEAR(result.balance.signed_balance_defect, 0, 2e-8);
            }
        }
    }
}

TOXAL_TEST(thermal_project_validates_conflicting_references_physical_data_and_resource_limits) {
    auto p = fixture();
    p.material.id = p.geometry.id;
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p = fixture();
    p.geometry.id = "../box";
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p = fixture();
    p.mesh.divisions = {std::numeric_limits<std::size_t>::max(), 2, 4};
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p = fixture();
    p.boundaries[BoxSide::ZMin] = FixedTemperature{399};
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p.boundaries = {{BoxSide::XMin, OutwardHeatFlux{0}}};
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p.boundaries = {{BoxSide::ZMax, Convection{1, -273}}};
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p = fixture();
    p.solver.relative_tolerance = 1.0;
    TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    p = fixture();
    p.generation_w_m3 = -1e8;
    TOXAL_REQUIRE(rejects([&] { (void)solve_thermal_project(p); }));
}

TOXAL_TEST(thermal_project_anchors_absolute_temperature_using_only_convection) {
    auto p = fixture();
    p.boundaries = {{BoxSide::YMax, Convection{10, 315}}};
    const auto result = solve_thermal_project(p);
    for (double value : result.temperature.values) TOXAL_REQUIRE_NEAR(value, 315, 1e-8);
    TOXAL_REQUIRE_NEAR(result.balance.robin_outward_heat, 0, 1e-9);
}



TOXAL_TEST(thermal_project_schema_two_accepts_isotropic_material_and_canonicalizes_to_schema_one) {
    const auto project = fixture();
    std::ostringstream original;
    toxal::io::write_thermal_project(original, project);
    auto schema_two = original.str();
    TOXAL_REQUIRE(schema_two.rfind("TOXAL_PROJECT 1\n", 0) == 0);
    schema_two.at(std::string_view("TOXAL_PROJECT ").size()) = '2';

    std::istringstream input(schema_two);
    const auto restored = toxal::io::read_thermal_project(input);
    TOXAL_REQUIRE(!restored.material.conductivity_tensor_w_m_k.has_value());
    TOXAL_REQUIRE(restored.material.conductivity_w_m_k == project.material.conductivity_w_m_k);

    std::ostringstream canonical;
    toxal::io::write_thermal_project(canonical, restored);
    TOXAL_REQUIRE(canonical.str() == original.str());
}

TOXAL_TEST(thermal_project_schema_two_round_trips_anisotropic_tensor_and_solves_exact_off_diagonal_case) {
    auto p = fixture();
    const toxal::fem::SymmetricTensor3D full_tensor{2.0, 3.0, 4.0, 0.25, -0.15, 0.10};
    p.material.conductivity_tensor_w_m_k = full_tensor;

    std::ostringstream out;
    toxal::io::write_thermal_project(out, p);
    TOXAL_REQUIRE(out.str().find("TOXAL_PROJECT 2\n") == 0);

    std::istringstream input(out.str());
    const auto restored = toxal::io::read_thermal_project(input);
    TOXAL_REQUIRE(restored.material.conductivity_tensor_w_m_k.has_value());
    const auto& round_trip = *restored.material.conductivity_tensor_w_m_k;
    TOXAL_REQUIRE(round_trip.xx == full_tensor.xx);
    TOXAL_REQUIRE(round_trip.yy == full_tensor.yy);
    TOXAL_REQUIRE(round_trip.zz == full_tensor.zz);
    TOXAL_REQUIRE(round_trip.xy == full_tensor.xy);
    TOXAL_REQUIRE(round_trip.xz == full_tensor.xz);
    TOXAL_REQUIRE(round_trip.yz == full_tensor.yz);
    std::ostringstream second;
    toxal::io::write_thermal_project(second, restored);
    TOXAL_REQUIRE(second.str() == out.str());

    // The full off-diagonal tensor has an exact linear field with prescribed
    // transverse Neumann fluxes and an analytical convective exit.
    auto anisotropic = restored;
    anisotropic.boundaries[BoxSide::YMin] = OutwardHeatFlux{-37.5};
    anisotropic.boundaries[BoxSide::YMax] = OutwardHeatFlux{37.5};
    anisotropic.boundaries[BoxSide::ZMin] = OutwardHeatFlux{22.5};
    anisotropic.boundaries[BoxSide::ZMax] = OutwardHeatFlux{-22.5};
    const auto result = solve_thermal_project(anisotropic);
    for (std::size_t node = 0; node < result.mesh.nodes.size(); ++node) {
        TOXAL_REQUIRE_NEAR(result.temperature.values[node], 400.0 - 150.0 * result.mesh.nodes[node].x, 2e-8);
    }
    for (const auto& flux : result.cell_fluxes) {
        TOXAL_REQUIRE_NEAR(flux.flux.x, 300.0, 2e-8);
        TOXAL_REQUIRE_NEAR(flux.flux.y, 37.5, 2e-8);
        TOXAL_REQUIRE_NEAR(flux.flux.z, -22.5, 2e-8);
    }
    TOXAL_REQUIRE_NEAR(result.balance.robin_outward_heat, 9.375, 2e-8);
    TOXAL_REQUIRE_NEAR(result.balance.neumann_outward_heat, 0.0, 2e-8);
    TOXAL_REQUIRE_NEAR(result.balance.signed_balance_defect, 0.0, 2e-8);
}

TOXAL_TEST(thermal_project_rejects_non_spd_anisotropic_tensors_and_schema_one_tensor_records) {
    auto p = fixture();
    for (const auto tensor : {
            toxal::fem::SymmetricTensor3D{1.0, 1.0, 1.0, 2.0, 0.0, 0.0},
            toxal::fem::SymmetricTensor3D{1.0, 1.0, 1.0, 1.0, 1.0, 1.0},
            toxal::fem::SymmetricTensor3D{1.0, 1.0, 1.0,
                std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0}}) {
        p.material.conductivity_tensor_w_m_k = tensor;
        TOXAL_REQUIRE(rejects([&] { validate_thermal_project(p); }));
    }

    const std::string legacy_tensor =
        "TOXAL_PROJECT 1\n"
        "project p\n"
        "geometry g box 1 1 1\n"
        "mesh m g structured_tet 1 1 1\n"
        "material s anisotropic 2 3 4 0 0 0\n"
        "study st steady_heat m s\n"
        "source st 0\n"
        "solver st cg jacobi 1000 1e-10 1e-14\n"
        "boundary st g xmin temperature 300\n"
        "end\n";
    std::istringstream legacy_input(legacy_tensor);
    TOXAL_REQUIRE(rejects([&] { (void)toxal::io::read_thermal_project(legacy_input); }));
}
