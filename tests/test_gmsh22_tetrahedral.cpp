#include "test_framework.hpp"

#include "toxal/io/gmsh22_tetrahedral.hpp"
#include "toxal/io/gmsh_tetrahedral.hpp"
#include "toxal/fem/diffusion_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <streambuf>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

[[nodiscard]] std::string sample_mesh() {
    return R"msh($MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 7 "wall"
3 42 "solid"
$EndPhysicalNames
$Nodes
4
90 0 0 1
10 0 0 0
30 1 0 0
50 0 1 0
$EndNodes
$Elements
4
101 2 2 7 1 10 30 50
200 4 2 42 1 10 30 50 90
103 1 2 19 1 10 30
104 15 2 99 1 10
$EndElements
)msh";
}

[[nodiscard]] toxal::io::GmshTetrahedralMesh3D parse(const std::string& content) {
    std::istringstream stream(content);
    return toxal::io::read_gmsh22_tetrahedra(stream);
}

void reject(const std::string& content) {
    bool rejected = false;
    try {
        static_cast<void>(parse(content));
    } catch (const std::invalid_argument&) {
        rejected = true;
    } catch (const std::out_of_range&) {
        rejected = true;
    }
    TOXAL_REQUIRE(rejected);
}

[[nodiscard]] std::string replaced(std::string source,
                                   const std::string& needle,
                                   const std::string& replacement) {
    const auto at = source.find(needle);
    TOXAL_REQUIRE(at != std::string::npos);
    source.replace(at, needle.size(), replacement);
    return source;
}

} // namespace

TOXAL_TEST(gmsh22_import_remaps_sparse_node_ids_and_preserves_physical_tags) {
    const auto imported = parse(sample_mesh());
    imported.mesh.validate();
    TOXAL_REQUIRE(imported.mesh.nodes.size() == 4U);
    TOXAL_REQUIRE(imported.mesh.elements.size() == 1U);
    TOXAL_REQUIRE(imported.mesh.elements[0] == (toxal::fem::Tetrahedron3D{1, 2, 3, 0}));
    TOXAL_REQUIRE(imported.volume_physical_tags == std::vector<int>{42});
    TOXAL_REQUIRE(imported.physical_names.size() == 2U);
    TOXAL_REQUIRE(imported.physical_names.at({2, 7}) == "wall");
    TOXAL_REQUIRE(imported.physical_names.at({3, 42}) == "solid");
    TOXAL_REQUIRE(imported.exterior_faces.size() == 4U);
    TOXAL_REQUIRE(imported.exterior_physical_tags.size() == 4U);
    TOXAL_REQUIRE(std::count(imported.exterior_physical_tags.begin(),
                            imported.exterior_physical_tags.end(), 7) == 1);
    TOXAL_REQUIRE(std::count(imported.exterior_physical_tags.begin(),
                            imported.exterior_physical_tags.end(), 0) == 3);
    for (std::size_t i = 0; i < imported.exterior_faces.size(); ++i) {
        const auto& face = imported.exterior_faces[i];
        const bool on_bottom = std::all_of(face.begin(), face.end(), [&](std::size_t node) {
            return imported.mesh.nodes[node].z == 0.0;
        });
        TOXAL_REQUIRE((imported.exterior_physical_tags[i] == 7) == on_bottom);
    }
}

TOXAL_TEST(gmsh22_import_untagged_boundary_faces_support_diffusion_solver) {
    std::string content = replaced(
        sample_mesh(), "$Elements\n4\n", "$Elements\n3\n"
    );
    content = replaced(content, "101 2 2 7 1 10 30 50\n", "");
    const auto imported = parse(content);
    TOXAL_REQUIRE(std::all_of(
        imported.exterior_physical_tags.begin(),
        imported.exterior_physical_tags.end(), [](int tag) { return tag == 0; }
    ));

    toxal::fem::ScalarDiffusion3DProblem problem;
    problem.mesh = imported.mesh;
    problem.diffusivity = [](double, double, double) { return 1.0; };
    problem.source = [](double, double, double) { return 0.0; };
    for (const auto& face : imported.exterior_faces) {
        problem.dirichlet_faces.push_back({
            face,
            [](double x, double y, double z) { return x + 2.0 * y - 3.0 * z; }
        });
    }
    const auto result = toxal::fem::solve_scalar_diffusion_3d(problem);
    TOXAL_REQUIRE(result.linear_solver.converged);
    for (std::size_t i = 0; i < problem.mesh.nodes.size(); ++i) {
        const auto& p = problem.mesh.nodes[i];
        TOXAL_REQUIRE_NEAR(result.values[i], p.x + 2.0 * p.y - 3.0 * p.z, 1.0e-12);
    }
}

TOXAL_TEST(gmsh22_import_rejects_unsupported_versions_types_and_bad_sections) {
    reject(replaced(sample_mesh(), "2.2 0 8", "4.1 0 8"));
    reject(replaced(sample_mesh(), "2.2 0 8", "2.2 1 8"));
    reject(replaced(sample_mesh(), "2.2 0 8", "2.2 0 4"));
    reject(replaced(sample_mesh(), "200 4 2", "200 11 2"));
    reject(replaced(sample_mesh(), "200 4 2 42 1", "200 4 2 42 broken"));
    reject(replaced(sample_mesh(), "$EndNodes", "$EndNodex"));
    reject(replaced(sample_mesh(), "$EndElements", "$EndElementx"));
    reject(sample_mesh() + "surprise\n");
}

TOXAL_TEST(gmsh22_import_rejects_corrupt_nodes_elements_and_faces) {
    reject(replaced(sample_mesh(), "50 0 1 0", "30 0 1 0")); // duplicate node ID
    reject(replaced(sample_mesh(), "200 4 2 42 1 10", "200 4 2 42 1 999"));
    reject(replaced(sample_mesh(), "200 4 2 42 1", "200 4 2 42 1 500"));
    reject(replaced(sample_mesh(), "101 2 2 7 1 10 30 50",
                   "200 2 2 7 1 10 30 50")); // repeated element ID
    reject(replaced(sample_mesh(), "101 2 2 7 1 10 30 50",
                   "101 2 2 7 1 10 10 50")); // invalid boundary triangle
    reject(replaced(sample_mesh(), "90 0 0 1", "90 0 0 nan"));
    reject(replaced(sample_mesh(), "90 0 0 1", "90 0 0 0")); // zero volume
    const auto repeated = replaced(
        replaced(sample_mesh(), "$Elements\n4\n", "$Elements\n5\n"),
        "$EndElements", "105 2 2 7 1 50 30 10\n$EndElements"
    );
    reject(repeated);
}

TOXAL_TEST(gmsh22_import_rejects_interior_surface_triangles) {
    const std::string file = R"msh($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
5
10 0 0 0
20 1 0 0
30 0 1 0
40 0 0 1
50 0 0 -1
$EndNodes
$Elements
3
1 4 0 10 20 30 40
2 4 0 10 30 20 50
3 2 1 7 10 20 30
$EndElements
)msh";
    reject(file);
}

TOXAL_TEST(gmsh22_import_rejects_unused_3d_vertices) {
    std::string file = replaced(
        sample_mesh(), "$Nodes\n4\n", "$Nodes\n5\n"
    );
    file = replaced(file, "$EndNodes", "100 0.5 0.5 0.5\n$EndNodes");
    reject(file);
}

TOXAL_TEST(gmsh22_import_preserves_named_groups_with_spaces_and_escaped_quotes) {
    auto content = replaced(sample_mesh(), "2 7 \"wall\"", "2 7 \"hot exterior surface\"");
    content = replaced(content, "3 42 \"solid\"", "3 42 \"solid \\\"core\\\" material\"");
    const auto imported = parse(content);
    TOXAL_REQUIRE(imported.physical_names.at({2, 7}) == "hot exterior surface");
    TOXAL_REQUIRE(imported.physical_names.at({3, 42}) == "solid \"core\" material");

    // Gmsh physical names are scoped by geometric dimension.
    const auto cross_dimension = replaced(
        sample_mesh(), "3 42 \"solid\"", "3 42 \"wall\"");
    TOXAL_REQUIRE(parse(cross_dimension).physical_names.size() == 2U);
}

TOXAL_TEST(gmsh22_import_rejects_ambiguous_or_corrupt_physical_names) {
    const auto with_extra_name = replaced(
        sample_mesh(), "$PhysicalNames\n2\n", "$PhysicalNames\n3\n");
    reject(replaced(with_extra_name, "$EndPhysicalNames",
                    "2 8 \"wall\"\n$EndPhysicalNames")); // same name and dimension
    reject(replaced(with_extra_name, "$EndPhysicalNames",
                    "2 7 \"another\"\n$EndPhysicalNames")); // duplicate dimension/tag
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "4 7 \"wall\""));
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "2 0 \"wall\""));
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "2 7 wall"));
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "2 7 \"wall"));
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "2 7 \"wall\" garbage"));
    reject(replaced(sample_mesh(), "2 7 \"wall\"", "2 nope \"wall\""));
}

TOXAL_TEST(gmsh22_streams_ascii_rows_without_changing_coordinate_semantics) {
    auto content = replaced(sample_mesh(), "90 0 0 1",
                            "90\t+0.0  \v-1e-999\f+1.");
    std::string crlf;
    for (const auto c : content) {
        if (c == '\n') crlf.push_back('\r');
        crlf.push_back(c);
    }
    const auto original = parse(crlf);
    struct NonseekableBuffer final : std::streambuf {
        explicit NonseekableBuffer(std::string& text) {
            setg(text.data(), text.data(), text.data() + text.size());
        }
    } buffer(crlf);
    std::istream pipe(&buffer);
    const auto wrapped = toxal::io::read_gmsh_tetrahedra(pipe);
    TOXAL_REQUIRE(wrapped.mesh.nodes[0].x == 0.);
    TOXAL_REQUIRE(wrapped.mesh.nodes[0].y == 0. && std::signbit(wrapped.mesh.nodes[0].y));
    TOXAL_REQUIRE(wrapped.mesh.nodes[0].z == 1.);
    TOXAL_REQUIRE(wrapped.mesh.elements == original.mesh.elements);
    TOXAL_REQUIRE(wrapped.exterior_faces == original.exterior_faces);
    TOXAL_REQUIRE(wrapped.exterior_physical_tags == original.exterior_physical_tags);
    TOXAL_REQUIRE(wrapped.volume_physical_tags == original.volume_physical_tags);
    TOXAL_REQUIRE(wrapped.physical_names == original.physical_names);
}

TOXAL_TEST(gmsh22_extreme_coordinate_ranges_round_underflow_and_reject_overflow) {
    const auto read_y = [](const std::string& token) {
        return parse(replaced(sample_mesh(), "90 0 0 1", "90 0 " + token + " 1"))
            .mesh.nodes[0].y;
    };

    const auto positive_zero = read_y("+1e-99999999999999999999999999");
    TOXAL_REQUIRE(positive_zero == 0. && !std::signbit(positive_zero));
    const auto negative_zero = read_y("-0." + std::string(400, '0') + "1e+2");
    TOXAL_REQUIRE(negative_zero == 0. && std::signbit(negative_zero));
    TOXAL_REQUIRE(read_y("4e-324") == std::numeric_limits<double>::denorm_min());
    TOXAL_REQUIRE(std::signbit(read_y("-2e-324")));
    TOXAL_REQUIRE(read_y("-2e-324") == 0.);

    reject(replaced(sample_mesh(), "90 0 0 1",
                    "90 0 " + std::string(400, '9') + "e-2 1"));
    reject(replaced(sample_mesh(), "90 0 0 1", "90 0 -0.1e99999999999999999999999 1"));
}

TOXAL_TEST(gmsh22_fast_rows_reject_partial_or_nonfinite_coordinate_tokens) {
    for (const auto* value : {"+-1", "++1", "0x1p0", "1e", "1.0oops",
                              "1e999", "-inf", "NaN", "0,5"}) {
        const auto content = replaced(sample_mesh(), "90 0 0 1",
                                      std::string("90 0 0 ") + value);
        reject(content);
        std::istringstream stream(content);
        bool failed = false;
        try {
            static_cast<void>(toxal::io::read_gmsh_tetrahedra(stream));
        } catch (const std::invalid_argument&) {
            failed = true;
        }
        TOXAL_REQUIRE(failed);
    }
    reject(replaced(sample_mesh(), "90 0 0 1", "90 0 0 1 extra"));
    reject(replaced(sample_mesh(), "200 4 2 42 1", "200 4 9999999999999999 42 1"));
}

namespace {
const std::string interface_fixture = R"msh($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
5
10 0 0 0
20 1 0 0
30 0 1 0
40 0 0 1
50 0 0 -1
$EndNodes
$Elements
4
1 4 1 11 10 20 30 40
2 4 1 22 10 30 20 50
3 2 1 77 30 10 20
4 2 1 101 10 20 40
$EndElements
)msh";
}

TOXAL_TEST(gmsh22_opt_in_preserves_interface_without_exposing_boundary_condition) {
    reject(interface_fixture);
    std::vector<toxal::io::GmshInteriorInterface3D> interfaces;
    std::istringstream in(interface_fixture);
    auto imported = toxal::io::read_gmsh22_tetrahedra(in, interfaces);
    TOXAL_REQUIRE(interfaces.size() == 1U);
    TOXAL_REQUIRE(interfaces[0].vertices == (toxal::fem::BoundaryFace3D{0,1,2}));
    TOXAL_REQUIRE(interfaces[0].cells == (std::array<std::size_t, 2>{0,1}));
    TOXAL_REQUIRE(interfaces[0].physical_tag == 77);
    TOXAL_REQUIRE(imported.volume_physical_tags == std::vector<int>({11,22}));
    TOXAL_REQUIRE(imported.exterior_faces.size() == 6U);
    TOXAL_REQUIRE(std::count(imported.exterior_physical_tags.begin(),
                            imported.exterior_physical_tags.end(), 77) == 0);
    TOXAL_REQUIRE(std::count(imported.exterior_physical_tags.begin(),
                            imported.exterior_physical_tags.end(), 101) == 1);
    auto reordered = replaced(interface_fixture, "30 10 20", "20 10 30");
    std::istringstream repeat(reordered);
    imported = toxal::io::read_gmsh_tetrahedra(repeat, interfaces);
    TOXAL_REQUIRE(interfaces.size() == 1U);
    TOXAL_REQUIRE(interfaces[0].vertices == (toxal::fem::BoundaryFace3D{0,1,2}));
    std::istringstream clear(sample_mesh());
    imported = toxal::io::read_gmsh_tetrahedra(clear, interfaces);
    TOXAL_REQUIRE(interfaces.empty());
}

TOXAL_TEST(gmsh_opt_in_rejects_orphan_duplicate_folded_negative_and_preserves_prior_metadata) {
    std::vector<toxal::io::GmshInteriorInterface3D> interfaces{{{7,8,9},{10,11},12}};
    const auto reject_opt = [&](const std::string& data) {
        bool rejected = false;
        try {
            std::istringstream in(data);
            static_cast<void>(toxal::io::read_gmsh_tetrahedra(in, interfaces));
        } catch (const std::invalid_argument&) { rejected = true; }
        TOXAL_REQUIRE(rejected);
        TOXAL_REQUIRE(interfaces.size() == 1U);
        TOXAL_REQUIRE(interfaces[0].vertices == (toxal::fem::BoundaryFace3D{7,8,9}));
        TOXAL_REQUIRE(interfaces[0].cells == (std::array<std::size_t,2>{10,11}));
        TOXAL_REQUIRE(interfaces[0].physical_tag == 12);
    };
    reject_opt(replaced(interface_fixture, "77 30 10 20", "77 10 40 50")); // orphan
    reject_opt(replaced(interface_fixture, "101 10 20 40", "101 10 20 30")); // duplicate
    reject_opt(replaced(interface_fixture, "50 0 0 -1", "50 0 0 2")); // folded
    reject_opt(replaced(interface_fixture, "77 30 10 20", "-77 30 10 20"));
    reject(replaced(sample_mesh(), "101 2 2 7", "101 2 2 -7"));
    reject(replaced(sample_mesh(), "200 4 2 42", "200 4 2 -42"));
}
