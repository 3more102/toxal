#include "atomic_file.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/fem/tagged_boundary_flux_3d.hpp"
#include "toxal/io/gmsh_tetrahedral.hpp"
#include "toxal/io/thermal_project.hpp"
#include "toxal/io/vtk_legacy_3d.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <numbers>
#include <optional>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {
namespace fs = std::filesystem;

constexpr std::string_view usage =
    "Usage: toxal-run --version\n"
    "       toxal-run check PROJECT\n"
    "       toxal-run show PROJECT\n"
    "       toxal-run save-as PROJECT OUTPUT.toxal\n"
    "       toxal-run solve PROJECT [--vtk OUTPUT.vtk]\n"
    "       toxal-run inspect-mesh MESH [--min-mean-ratio VALUE]\n"
    "       toxal-run solve-mesh MESH (--conductivity K | --conductivity-tensor XX YY ZZ XY XZ YZ)\n"
    "          --temperature TAG_OR_NAME T --temperature TAG_OR_NAME T [--temperature TAG_OR_NAME T ...]\n"
    "          --vtk OUTPUT.vtk [--min-mean-ratio VALUE] [--report-surface-flux]\n";

// Bound memory read from the selected regular file even if it grows after stat.
constexpr std::uintmax_t mesh_byte_limit = 16U * 1024U * 1024U;

bool has_extension(const fs::path& path, std::u8string_view expected) {
    auto extension = path.extension().u8string();
    for (auto& ch : extension) {
        if (u8'A' <= ch && ch <= u8'Z') {
            ch = static_cast<char8_t>(ch - u8'A' + u8'a');
        }
    }
    return extension == expected;
}

double positive_number(const fs::path& argument, std::string_view name) {
    const auto text = argument.generic_string();
    double value{};
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size() ||
        !std::isfinite(value) || !(value > 0.)) {
        throw std::invalid_argument(std::string(name) + " must be finite and positive.");
    }
    return value;
}

double tensor_component(const fs::path& argument) {
    const auto text = argument.generic_string();
    double value{};
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size() ||
        !std::isfinite(value)) {
        throw std::invalid_argument("Conductivity tensor components must be finite numbers.");
    }
    return value;
}

double mesh_threshold(const fs::path& argument) {
    const auto value = positive_number(argument, "Minimum mean ratio");
    if (value > 1.) throw std::invalid_argument("Minimum mean ratio must be in (0, 1].");
    return value;
}

toxal::io::GmshTetrahedralMesh3D load_bounded_mesh(const fs::path& path) {
    if (!fs::is_regular_file(path)) {
        throw std::invalid_argument("Mesh input must be a regular file.");
    }
    const auto size = fs::file_size(path);
    if (size > mesh_byte_limit) {
        throw std::invalid_argument("Mesh input exceeds the 16 MiB limit.");
    }
    std::ifstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("Could not open mesh file.");
    std::string bytes(static_cast<std::size_t>(size), '\0');
    if (!file.read(bytes.data(), static_cast<std::streamsize>(size)) ||
        file.peek() != std::char_traits<char>::eof() || file.bad()) {
        throw std::runtime_error("Mesh file changed size or could not be read.");
    }
    std::istringstream stream(std::move(bytes));
    return toxal::io::read_gmsh_tetrahedra(stream);
}

std::size_t enforce_mesh_quality(const toxal::fem::MeshQualitySummary3D& quality,
                                 std::optional<double> threshold) {
    const auto worst_index = quality.worst_element_index;
    if (threshold && quality.minimum_mean_ratio < *threshold) {
        throw std::invalid_argument("Mesh mean-ratio quality gate failed at tetrahedron " +
            std::to_string(worst_index) + ".");
    }
    return worst_index;
}

int inspect_mesh(const fs::path& path, std::optional<double> threshold) {
    const auto imported = load_bounded_mesh(path);
    const auto quality = toxal::fem::summarize_mesh_quality_3d(imported.mesh);
    const auto worst_index = enforce_mesh_quality(quality, threshold);
    auto low = imported.mesh.nodes.front();
    auto high = low;
    for (const auto& node : imported.mesh.nodes) {
        low.x = std::min(low.x, node.x);
        low.y = std::min(low.y, node.y);
        low.z = std::min(low.z, node.z);
        high.x = std::max(high.x, node.x);
        high.y = std::max(high.y, node.y);
        high.z = std::max(high.z, node.z);
    }
    std::map<std::pair<int, int>, std::size_t> groups;
    for (const auto tag : imported.exterior_physical_tags) ++groups[{2, tag}];
    for (const auto tag : imported.volume_physical_tags) ++groups[{3, tag}];

    std::cout.imbue(std::locale::classic());
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "TOXAL_MESH 1\nnodes " << imported.mesh.nodes.size()
              << "\ntetrahedra " << imported.mesh.elements.size()
              << "\nexterior_faces " << imported.exterior_faces.size()
              << "\nbounds_min " << low.x << ' ' << low.y << ' ' << low.z
              << "\nbounds_max " << high.x << ' ' << high.y << ' ' << high.z
              << "\nvolume " << quality.total_volume
              << "\nminimum_mean_ratio " << quality.minimum_mean_ratio
              << "\nminimum_dihedral_degrees "
              << quality.minimum_dihedral_angle * (180. / std::numbers::pi)
              << "\nworst_tetrahedron " << worst_index << '\n';
    constexpr std::string_view hex = "0123456789abcdef";
    for (const auto& [key, count] : groups) {
        std::cout << "group " << key.first << ' ' << key.second << ' ' << count << ' ';
        const auto name = imported.physical_names.find(key);
        if (name == imported.physical_names.end()) std::cout << '-';
        else for (const auto raw : name->second) {
            const auto byte = static_cast<unsigned char>(raw);
            std::cout << hex[byte >> 4U] << hex[byte & 15U];
        }
        std::cout << '\n';
    }
    return 0;
}

int temperature_surface_tag(const fs::path& argument,
                            const toxal::io::GmshTetrahedralMesh3D& mesh) {
    // Preserve embedded spaces and UTF-8 names on the Windows wide-argv path.
    const auto utf8 = argument.u8string();
    const std::string_view text(reinterpret_cast<const char*>(utf8.data()), utf8.size());
    int tag{};
    const auto end = text.data() + text.size();
    const auto parsed = std::from_chars(text.data(), end, tag);
    if (!text.empty() && parsed.ptr == end) {
        if (parsed.ec != std::errc{} || tag <= 0) {
            throw std::invalid_argument("Temperature boundary tag must be a positive integer.");
        }
        return tag;
    }

    std::optional<int> match;
    for (const auto& [key, name] : mesh.physical_names) {
        if (key.first != 2 || name != text || text.empty()) continue;
        if (match) {
            throw std::invalid_argument("Ambiguous Gmsh temperature surface name; use a numeric tag.");
        }
        match = key.second;
    }
    if (!match || *match <= 0) {
        throw std::invalid_argument("Unknown Gmsh temperature surface name; use an exact surface name or numeric tag.");
    }
    return *match;
}

struct TaggedTemperature {
    const fs::path* selector;
    double kelvin;
};

int solve_mesh(std::span<const fs::path> args) {
    if (args.size() < 13U)
        throw std::invalid_argument("Provide conductivity, at least two temperature boundaries and a VTK destination.");
    std::optional<toxal::fem::SymmetricTensor3D> tensor;
    double conductivity{};
    std::size_t next;
    if (args[3] == "--conductivity") {
        conductivity = positive_number(args[4], "Conductivity");
        next = 5U;
    } else if (args[3] == "--conductivity-tensor") {
        tensor = toxal::fem::SymmetricTensor3D{
            tensor_component(args[4]), tensor_component(args[5]), tensor_component(args[6]),
            tensor_component(args[7]), tensor_component(args[8]), tensor_component(args[9])
        };
        toxal::fem::validate_symmetric_tensor_3d(*tensor);
        next = 10U;
    } else {
        throw std::invalid_argument("Select --conductivity or --conductivity-tensor before temperatures.");
    }
    std::vector<TaggedTemperature> temperatures;
    while (args.size() - next >= 3U && args[next] == "--temperature") {
        temperatures.push_back({&args[next+1U], positive_number(args[next+2U], "Temperature")});
        next += 3U;
    }
    if (temperatures.size() < 2U || args.size() - next < 2U || args[next] != "--vtk")
        throw std::invalid_argument("Expected at least two complete --temperature entries followed by --vtk.");
    const auto& output = args[next+1U];
    if (output.extension() != ".vtk" || (fs::exists(output) && fs::equivalent(args[2], output))) {
        throw std::invalid_argument("VTK destination must be a .vtk file distinct from the input mesh.");
    }
    std::optional<double> threshold;
    bool report_surface_flux = false;
    for (next += 2U; next < args.size(); ++next) {
        if (args[next] == "--min-mean-ratio" && !threshold && args.size()-next > 1U) {
            threshold = mesh_threshold(args[++next]);
        } else if (args[next] == "--report-surface-flux" && !report_surface_flux) {
            report_surface_flux = true;
        } else {
            throw std::invalid_argument("Unknown, repeated or incomplete mesh diagnostic option.");
        }
    }
    auto imported = load_bounded_mesh(args[2]);
    // Resolve first, so aliases for the same physical tag cannot overwrite a
    // previous prescription even if both temperatures happen to agree.
    struct Prescription { double kelvin; std::size_t faces{}; };
    std::map<int, Prescription> prescriptions;
    for (const auto& entry : temperatures) {
        const auto tag = temperature_surface_tag(*entry.selector, imported);
        if (!prescriptions.emplace(tag, Prescription{entry.kelvin}).second)
            throw std::invalid_argument("Choose distinct temperature boundary tags.");
    }
    constexpr std::size_t max_tetrahedra = 196608U;
    if (imported.mesh.elements.size() > max_tetrahedra) {
        throw std::invalid_argument("Mesh solve exceeds the 196608 tetrahedra limit.");
    }
    if (threshold) {
        const auto quality = toxal::fem::summarize_mesh_quality_3d(imported.mesh);
        enforce_mesh_quality(quality, threshold);
    }

    toxal::fem::ScalarDiffusion3DProblem problem;
    problem.mesh = std::move(imported.mesh);
    if (tensor) {
        problem.diffusivity_tensor = [material = *tensor](double, double, double) { return material; };
    } else {
        problem.diffusivity = [conductivity](double, double, double) { return conductivity; };
    }
    problem.require_anchored_components = true;
    for (std::size_t i = 0U; i < imported.exterior_faces.size(); ++i) {
        const auto assigned = prescriptions.find(imported.exterior_physical_tags[i]);
        if (assigned == prescriptions.end()) continue;
        const auto temperature = assigned->second.kelvin;
        ++assigned->second.faces;
        problem.dirichlet_faces.push_back({
            imported.exterior_faces[i], [temperature](double, double, double) { return temperature; }
        });
    }
    for (const auto& [tag, prescription] : prescriptions) {
        if (prescription.faces == 0U)
            throw std::invalid_argument("Temperature tag " + std::to_string(tag) + " must select exterior mesh faces.");
    }
    toxal::linalg::SolverOptions options;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    options.relative_tolerance = 1e-12;
    options.absolute_tolerance = 0.0;
    options.max_iterations = 10000U;
    const auto result = toxal::fem::solve_scalar_diffusion_3d(problem, options);
    if (!result.linear_solver.converged) throw std::runtime_error(result.linear_solver.message);
    if (!std::isfinite(result.linear_solver.residual_norm) ||
        !std::all_of(result.values.begin(), result.values.end(),
            [](double value) { return std::isfinite(value); })) {
        throw std::overflow_error("Mesh solve produced a non-finite residual or temperature.");
    }
    const auto balance = toxal::fem::evaluate_diffusion_energy_balance_3d(problem, result.values);
    const auto fluxes = toxal::fem::evaluate_p1_tetrahedral_flux_3d(problem, result.values);
    if (!std::isfinite(balance.signed_balance_defect) ||
        !std::isfinite(balance.max_free_equation_residual) ||
        !std::all_of(fluxes.begin(), fluxes.end(), [](const auto& field) {
            return std::isfinite(field.flux.x) && std::isfinite(field.flux.y) &&
                   std::isfinite(field.flux.z);
        })) {
        throw std::overflow_error("Mesh solve produced a non-finite energy or heat flux.");
    }
    std::vector<toxal::fem::TaggedBoundaryFlux3D> surface_powers;
    if (report_surface_flux) {
        surface_powers = toxal::fem::evaluate_tagged_boundary_flux_3d(
            problem.mesh, imported.exterior_faces, imported.exterior_physical_tags, fluxes);
    }
    toxal::io::detail::write_atomic_file(output, [&](std::ostream& stream) {
        toxal::io::write_legacy_vtk_conduction_3d(
            stream, problem.mesh, result.values, imported.volume_physical_tags, fluxes);
    });
    const auto [cold, hot] = std::minmax_element(result.values.begin(), result.values.end());
    std::cout.imbue(std::locale::classic());
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "TOXAL_MESH_RESULT 1\nnodes " << problem.mesh.nodes.size()
              << "\ntetrahedra " << problem.mesh.elements.size()
              << "\niterations " << result.linear_solver.iterations
              << "\nresidual " << result.linear_solver.residual_norm
              << "\nmin_K " << *cold << "\nmax_K " << *hot
              << "\nbalance_defect_W " << balance.signed_balance_defect
              << "\nmax_free_residual_W " << balance.max_free_equation_residual << '\n';
    for (const auto& group : surface_powers) {
        std::cout << "raw_p1_surface_flux " << group.physical_tag << ' ' << group.face_count
                  << ' ' << group.area << ' ' << group.outward_heat_rate << '\n';
    }
    return 0;
}

int run(std::span<const fs::path> args) {
    const auto argc = args.size();
    if (argc == 2 && args[1] == "--help") {
        std::cout << usage;
        return 0;
    }
    if (argc == 2 && args[1] == "--version") {
        std::cout << "toxal-run " TOXAL_RUN_VERSION "\n";
        return 0;
    }
    if (argc < 3) {
        std::cerr << usage;
        return 2;
    }
    const auto& command = args[1];
    if (command == "inspect-mesh" && (argc == 3 || (argc == 5 && args[3] == "--min-mean-ratio"))) {
        return inspect_mesh(args[2], argc == 5 ? std::optional(mesh_threshold(args[4])) : std::nullopt);
    }
    if (command == "solve-mesh") return solve_mesh(args);
    const bool check = command == "check" && argc == 3;
    const bool show = command == "show" && argc == 3;
    const bool save = command == "save-as" && argc == 4;
    const bool export_vtk = command == "solve" && argc == 5 && args[3] == "--vtk";
    if (!check && !show && !save && !export_vtk && !(command == "solve" && argc == 3)) {
        std::cerr << usage;
        return 2;
    }
    const auto& input = args[2];
    const auto project = toxal::io::load_thermal_project(input);
    if (show) {
        toxal::io::write_thermal_project(std::cout, project);
        return 0;
    }
    if (save) {
        const auto& output = args[3];
        if (!has_extension(output, u8".toxal")) throw std::invalid_argument("Save destination requires .toxal.");
        toxal::io::save_thermal_project(output, project);
        return 0;
    }
    if (check) {
        const auto problem = toxal::model::prepare_thermal_project(project);
        std::cout << "TOXAL_CHECK 1\nproject " << project.id << "\nnodes " << problem.mesh.nodes.size()
                  << "\ntetrahedra " << problem.mesh.elements.size() << '\n';
        return 0;
    }
    fs::path output;
    if (export_vtk) {
        output = args[4];
        if (!has_extension(output, u8".vtk") || (fs::exists(output) && fs::equivalent(input, output))) {
            throw std::invalid_argument("VTK destination must be a .vtk file distinct from the input project.");
        }
    }
    const auto result = toxal::model::solve_thermal_project(project);
    if (export_vtk) toxal::io::save_thermal_result_vtk(output, result);
    const auto [cold, hot] = std::minmax_element(result.temperature.values.begin(), result.temperature.values.end());
    const auto& cg = result.temperature.linear_solver;
    const auto& balance = result.balance;
    std::cout.imbue(std::locale::classic());
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10)
              << "TOXAL_RESULT 1\nproject " << project.id << "\nstudy " << project.study_id
              << "\nnodes " << result.mesh.nodes.size() << "\ntetrahedra " << result.mesh.elements.size()
              << "\niterations " << cg.iterations << "\ninitial_residual " << cg.initial_residual_norm
              << "\nresidual " << cg.residual_norm << "\nmin_K " << *cold << "\nmax_K " << *hot
              << "\ngenerated_W " << balance.generated_heat << "\nneumann_out_W " << balance.neumann_outward_heat
              << "\nconvection_out_W " << balance.robin_outward_heat
              << "\nfixed_out_W " << balance.constraint_outward_heat << "\nbalance_defect_W " << balance.signed_balance_defect
              << "\nmax_free_residual_W " << balance.max_free_equation_residual << '\n';
    return 0;
}
} // namespace

#ifdef _WIN32
int wmain(int argc, wchar_t** argv) {
#else
int main(int argc, char** argv) {
#endif
    try {
        const std::vector<std::filesystem::path> args(argv, argv + argc);
        const int status = run(args);
        std::cout.flush();
        if (!std::cout) throw std::runtime_error("Failed to write solver response.");
        return status;
    } catch (const std::exception& error) {
        std::cerr << "toxal-run: " << error.what() << '\n';
        return 1;
    }
}
