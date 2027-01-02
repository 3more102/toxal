#include "test_framework.hpp"

#include "toxal/io/gmsh_tetrahedral.hpp"
#include "toxal/fem/diffusion_3d.hpp"

#include <algorithm>
#include <sstream>
#include <locale>
#include <stdexcept>
#include <string>

namespace {
const std::string fixture = R"msh($MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
2
2 101 "fixed-temperature"
3 11 "solid"
$EndPhysicalNames
$Entities
0 0 1 1
7 0 0 0 1 1 0 1 101 0
9 0 0 0 1 1 1 1 11 0
$EndEntities
$Nodes
2 4 10 90
2 7 0 3
10
30
50
0 0 0
1 0 0
0 1 0
3 9 0 1
90
0 0 1
$EndNodes
$Elements
2 2 101 200
2 7 2 1
101 10 30 50
3 9 4 1
200 10 30 50 90
$EndElements
)msh";

toxal::io::GmshTetrahedralMesh3D parse(const std::string& input) {
    std::istringstream stream(input);
    return toxal::io::read_gmsh_tetrahedra(stream);
}

std::string replace(std::string input, const std::string& from, const std::string& to) {
    const auto at = input.find(from);
    TOXAL_REQUIRE(at != std::string::npos);
    input.replace(at, from.size(), to);
    return input;
}

void reject(const std::string& input) {
    bool rejected = false;
    try { static_cast<void>(parse(input)); }
    catch (const std::invalid_argument&) { rejected = true; }
    catch (const std::out_of_range&) { rejected = true; }
    TOXAL_REQUIRE(rejected);
}
} // namespace

TOXAL_TEST(gmsh41_preserves_sparse_nodes_entity_physical_tags_and_outward_faces) {
    const auto mesh = parse(fixture);
    mesh.mesh.validate();
    TOXAL_REQUIRE(mesh.mesh.nodes.size() == 4);
    TOXAL_REQUIRE(mesh.mesh.elements.size() == 1);
    TOXAL_REQUIRE(mesh.mesh.elements[0] == (toxal::fem::Tetrahedron3D{0,1,2,3}));
    TOXAL_REQUIRE(mesh.volume_physical_tags.size() == 1);
    TOXAL_REQUIRE(mesh.volume_physical_tags[0] == 11);
    TOXAL_REQUIRE(mesh.physical_names.at({2,101}) == "fixed-temperature");
    TOXAL_REQUIRE(mesh.physical_names.at({3,11}) == "solid");
    TOXAL_REQUIRE(mesh.exterior_physical_tags.size() == 4);
    TOXAL_REQUIRE(std::count(mesh.exterior_physical_tags.begin(),
                            mesh.exterior_physical_tags.end(), 101) == 1);
    for (std::size_t i = 0; i < mesh.exterior_faces.size(); ++i) {
        const auto face = mesh.exterior_faces[i];
        const bool bottom = std::all_of(face.begin(), face.end(), [&](std::size_t n) {
            return mesh.mesh.nodes[n].z == 0.0;
        });
        TOXAL_REQUIRE((mesh.exterior_physical_tags[i] == 101) == bottom);
    }
}

TOXAL_TEST(gmsh41_thermal_solve_with_named_boundary_and_material) {
    const auto imported = parse(fixture);
    toxal::fem::ScalarDiffusion3DProblem p;
    p.mesh = imported.mesh;
    p.cell_diffusivity = {2.0};
    p.source = [](double, double, double) { return 0.0; };
    for (std::size_t i = 0; i < imported.exterior_faces.size(); ++i) {
        if (imported.exterior_physical_tags[i] == 101) {
            p.dirichlet_faces.push_back({
                imported.exterior_faces[i],
                [](double, double, double) { return 320.0; }
            });
        }
    }
    const auto result = toxal::fem::solve_scalar_diffusion_3d(p);
    TOXAL_REQUIRE(result.linear_solver.converged);
    for (double temperature : result.values) {
        TOXAL_REQUIRE_NEAR(temperature, 320.0, 1e-9);
    }
}

TOXAL_TEST(gmsh41_missing_entities_and_parametric_nodes_are_supported) {
    std::string plain = replace(fixture,
        "$Entities\n0 0 1 1\n7 0 0 0 1 1 0 1 101 0\n9 0 0 0 1 1 1 1 11 0\n$EndEntities\n", "");
    const auto untagged = parse(plain);
    TOXAL_REQUIRE(untagged.volume_physical_tags[0] == 0);
    TOXAL_REQUIRE(std::all_of(untagged.exterior_physical_tags.begin(),
                             untagged.exterior_physical_tags.end(),
                             [](int tag) { return tag == 0; }));
    auto parametric = replace(fixture, "2 7 0 3\n", "2 7 1 3\n");
    parametric = replace(parametric, "0 0 0\n1 0 0\n0 1 0\n",
                        "0 0 0 0 0\n1 0 0 1 0\n0 1 0 0 1\n");
    const auto restored = parse(parametric);
    TOXAL_REQUIRE(restored.mesh.nodes.size() == 4);
}

TOXAL_TEST(gmsh41_rejects_invalid_counts_missing_nodes_and_unsupported_elements) {
    reject(replace(fixture, "2 4 10 90", "2 5 10 90"));
    reject(replace(fixture, "2 4 10 90", "2 4 10 91"));
    reject(replace(fixture, "200 10 30 50 90", "200 10 30 50 999"));
    reject(replace(fixture, "3 9 4 1", "3 9 11 1"));
    reject(replace(fixture, "4.1 0 8", "4.1 1 8"));
    reject(replace(fixture, "9 0 0 0 1 1 1 1 11 0",
                            "9 0 0 0 1 1 1 2 11 12 0"));
    reject(replace(fixture, "2 7 2 1", "3 7 2 1"));
    reject(replace(fixture, "$EndElements\n", "$EndElements\n$Periodic\n"));
    reject(replace(fixture, "3 9 0 1", "3 100 0 1"));
}

TOXAL_TEST(gmsh41_rejects_duplicate_sparse_identifiers) {
    reject(replace(fixture, "30\n50", "10\n50"));
    reject(replace(fixture, "200 10 30 50 90", "101 10 30 50 90"));
}

TOXAL_TEST(gmsh41_generic_import_does_not_regress_msh22) {
    const std::string msh22 = R"msh($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
90 0 0 1
10 0 0 0
30 1 0 0
50 0 1 0
$EndNodes
$Elements
1
200 4 2 11 9 10 30 50 90
$EndElements
)msh";
    const auto mesh = parse(msh22);
    TOXAL_REQUIRE(mesh.mesh.nodes.size() == 4);
    TOXAL_REQUIRE(mesh.mesh.elements.size() == 1);
    TOXAL_REQUIRE(mesh.volume_physical_tags[0] == 11);
}

TOXAL_TEST(gmsh41_opt_in_interface_has_two_incident_cells_and_never_boundary_tag) {
    const std::string file = R"msh($MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
3
2 77 "interface"
3 11 "lower"
3 22 "upper"
$EndPhysicalNames
$Entities
0 0 1 2
7 0 0 0 1 1 0 1 77 0
9 0 0 -1 1 1 0 1 11 0
10 0 0 0 1 1 1 1 22 0
$EndEntities
$Nodes
3 5 10 90
2 7 0 3
10 30 50
0 0 0 1 0 0 0 1 0
3 9 0 1
70
0 0 -1
3 10 0 1
90
0 0 1
$EndNodes
$Elements
3 3 100 300
3 9 4 1
100 10 50 30 70
2 7 2 1
200 50 30 10
3 10 4 1
300 10 30 50 90
$EndElements
)msh";
    reject(file);
    std::vector<toxal::io::GmshInteriorInterface3D> interfaces;
    std::istringstream input(file);
    const auto imported = toxal::io::read_gmsh_tetrahedra(input, interfaces);
    TOXAL_REQUIRE(interfaces.size() == 1U);
    TOXAL_REQUIRE(interfaces[0].vertices == (toxal::fem::BoundaryFace3D{0,1,2}));
    TOXAL_REQUIRE(interfaces[0].cells == (std::array<std::size_t,2>{0,1}));
    TOXAL_REQUIRE(interfaces[0].physical_tag == 77);
    TOXAL_REQUIRE(imported.volume_physical_tags == std::vector<int>({11,22}));
    TOXAL_REQUIRE(imported.exterior_faces.size() == 6U);
    TOXAL_REQUIRE(std::count(imported.exterior_physical_tags.begin(),
                            imported.exterior_physical_tags.end(), 77) == 0);
    TOXAL_REQUIRE(imported.physical_names.at({2,77}) == "interface");
}

namespace {
class GroupedPunctuation : public std::numpunct<char> {
    char sep_;
public:
    explicit GroupedPunctuation(char sep): sep_(sep) {}
private:
    char do_decimal_point() const override { return ','; }
    char do_thousands_sep() const override { return sep_; }
    std::string do_grouping() const override { return "\3"; }
};
class NewlineFacet : public std::ctype<char> {
protected:
    char do_widen(char c) const override { return c=='\n'?'~':c; }
    const char* do_widen(const char* a,const char* b,char* out) const override {
        while (a!=b) *out++=do_widen(*a++);
        return b;
    }
};
struct LocaleRestore {
    std::locale old=std::locale();
    ~LocaleRestore(){ std::locale::global(old); }
};
const std::string sparse41=R"msh($MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 4 1010 4090
3 9 0 4
1010 2030 3050 4090
0 0 0 1.25 0 0 0 1 0 0 0 1
$EndNodes
$Elements
1 1 1200 1200
3 9 4 1
1200 1010 2030 3050 4090
$EndElements
)msh";
const std::string sparse22=R"msh($MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1010 0 0 0
2030 1.25 0 0
3050 0 1 0
4090 0 0 1
$EndNodes
$Elements
1
1200 4 2 0 9 1010 2030 3050 4090
$EndElements
)msh";
void same_mesh(const toxal::io::GmshTetrahedralMesh3D& a,
               const toxal::io::GmshTetrahedralMesh3D& b) {
    TOXAL_REQUIRE(a.mesh.nodes.size()==b.mesh.nodes.size());
    TOXAL_REQUIRE(a.mesh.elements==b.mesh.elements);
    TOXAL_REQUIRE(a.exterior_faces==b.exterior_faces);
    TOXAL_REQUIRE(a.exterior_physical_tags==b.exterior_physical_tags);
    TOXAL_REQUIRE(a.volume_physical_tags==b.volume_physical_tags);
    for (std::size_t i=0;i<a.mesh.nodes.size();++i)
        { TOXAL_REQUIRE(a.mesh.nodes[i].x==b.mesh.nodes[i].x); TOXAL_REQUIRE(a.mesh.nodes[i].y==b.mesh.nodes[i].y); TOXAL_REQUIRE(a.mesh.nodes[i].z==b.mesh.nodes[i].z); }
}
}
TOXAL_TEST(gmsh_locale_stable_sparse_identifiers) {
    LocaleRestore restore;
    std::locale::global(std::locale::classic());
    const auto a=parse(sparse41), b=parse(sparse22);
    for (char sep : {'.',' ','\''}) {
        const auto locale=std::locale(std::locale::classic(),new GroupedPunctuation(sep));
        std::locale::global(locale);
        same_mesh(a,parse(sparse41));
        same_mesh(b,parse(sparse22));
        reject(replace(sparse41,"1010 2030 3050 4090","1,010 2030 3050 4090"));
        reject(replace(sparse41,"1.25 0 0","1,25 0 0"));
        TOXAL_REQUIRE(std::locale()==locale);
    }
}
TOXAL_TEST(gmsh_caller_newline_facet_is_not_file_format) {
    const auto locale=std::locale(std::locale::classic(),new NewlineFacet);
    for(const auto& text : {sparse22,sparse41}) {
        const auto baseline=parse(text);
        std::istringstream in(text);
        in.imbue(locale);
        same_mesh(baseline,toxal::io::read_gmsh_tetrahedra(in));
        TOXAL_REQUIRE(in.getloc()==locale);
    }
}
