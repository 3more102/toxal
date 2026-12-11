#include "test_framework.hpp"
#include "toxal/io/vtk_series.hpp"

#include <cmath>
#include <iomanip>
#include <ios>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
template <typename Exception, typename Fn>
bool raises(Fn&& function) {
    try { function(); } catch (const Exception&) { return true; }
    return false;
}
} // namespace

TOXAL_TEST(pvd_collection_preserves_time_precision_and_stream_format) {
    std::ostringstream output;
    output << std::fixed << std::setprecision(3);
    const auto original_flags = output.flags();
    toxal::io::write_pvd_collection(output, {
        {0.0, "cooling_000000.vtk"},
        {0.12345678901234566, "cooling_000001.vtk"},
        {0.25, "cooling_000002.vtk"}
    });
    TOXAL_REQUIRE(output.flags() == original_flags);
    TOXAL_REQUIRE(output.precision() == 3);
    const auto text = output.str();
    TOXAL_REQUIRE(text.find("<?xml version=\"1.0\"?>\n") == 0U);
    TOXAL_REQUIRE(text.find("type=\"Collection\"") != std::string::npos);
    TOXAL_REQUIRE(text.find("timestep=\"0\"") != std::string::npos);
    TOXAL_REQUIRE(text.find("timestep=\"0.12345678901234566\"") != std::string::npos);
    TOXAL_REQUIRE(text.find("file=\"cooling_000002.vtk\"") != std::string::npos);
    TOXAL_REQUIRE(text.find("</Collection>\n</VTKFile>\n") != std::string::npos);
}

TOXAL_TEST(pvd_collection_rejects_invalid_timesteps_without_partial_output) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const std::vector<std::vector<toxal::io::VtkTimeSeriesEntry>> invalid{
        {},
        {{nan, "a.vtk"}},
        {{inf, "a.vtk"}},
        {{1.0, "a.vtk"}, {1.0, "b.vtk"}},
        {{2.0, "a.vtk"}, {1.0, "b.vtk"}}
    };
    for (const auto& entries : invalid) {
        std::ostringstream output;
        TOXAL_REQUIRE(raises<std::invalid_argument>([&] {
            toxal::io::write_pvd_collection(output, entries);
        }));
        TOXAL_REQUIRE(output.str().empty());
    }
}

TOXAL_TEST(pvd_collection_rejects_xml_injection_traversal_and_duplicates) {
    const std::vector<std::string> invalid{
        "../secret.vtk", "/tmp/a.vtk", "subdir/a.vtk",
        "evil&name.vtk", "bad\"quote.vtk", "<bad>.vtk",
        "bad\nname.vtk", ".hidden.vtk", "a..b.vtk",
        "a.vtu", "a.VTK", "a.vtk.pvd", ""
    };
    for (const auto& filename : invalid) {
        std::ostringstream output;
        TOXAL_REQUIRE(raises<std::invalid_argument>([&] {
            toxal::io::write_pvd_collection(output, {{0.0, filename}});
        }));
        TOXAL_REQUIRE(output.str().empty());
    }
    std::ostringstream output;
    TOXAL_REQUIRE(raises<std::invalid_argument>([&] {
        toxal::io::write_pvd_collection(output, {{0.0, "same.vtk"}, {1.0, "same.vtk"}});
    }));
    TOXAL_REQUIRE(output.str().empty());
}

TOXAL_TEST(pvd_collection_rejects_nonwritable_stream) {
    std::ostringstream output;
    output.setstate(std::ios::badbit);
    TOXAL_REQUIRE(raises<std::runtime_error>([&] {
        toxal::io::write_pvd_collection(output, {{0.0, "step_0.vtk"}});
    }));
}
