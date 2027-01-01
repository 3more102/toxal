#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include "toxal/fem/interior_flux_jumps_3d.hpp"
#include "toxal/fem/p1_flux_3d.hpp"
#include "toxal/fem/tagged_boundary_flux_3d.hpp"
#include "toxal/io/gmsh_tetrahedral.hpp"
#include "toxal/io/vtk_legacy_3d.hpp"

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace {

namespace fs = std::filesystem;
using namespace toxal::fem;

constexpr const char* usage =
    "Usage: toxal_gmsh_diffusion_3d mesh.msh <dirichlet-tag-or-name>\n"
    "   or: toxal_gmsh_diffusion_3d mesh.msh --material volume-tag-or-name k ...\n"
    "       [--temperature face-tag-or-name T] [--flux face-tag-or-name q_out]\n"
    "       [--material-tensor volume-tag-or-name xx yy zz xy xz yz]\n"
    "       [--convection face-tag-or-name h T_ambient] [--source Q]\n"
    "       [--heat-source volume-tag-or-name Q] ... [--vtk result.vtk]\n"
    "       [--flux-report] [--balance-report] [--jump-report] [--quality-report]\n"
    "       [--min-mean-ratio q] [--phase-timings]\n"
    "   or: toxal_gmsh_diffusion_3d mesh.msh --check-mesh [--min-mean-ratio q]\n"
    "       [--include-interior-interfaces must appear immediately after mesh.msh]";

template<class T>
T number(std::string_view token) {
    T value{};
    const auto end = token.data() + token.size();
    const auto parsed = std::from_chars(token.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end || !std::isfinite(value)) {
        throw std::invalid_argument("Invalid finite number: " + std::string(token));
    }
    return value;
}

int physical_tag(std::string_view token, int dimension,
                 const toxal::io::GmshTetrahedralMesh3D& mesh) {
    int numeric{};
    const auto parsed = std::from_chars(token.data(), token.data() + token.size(), numeric);
    if (parsed.ec == std::errc{} && parsed.ptr == token.data() + token.size()) {
        if (numeric < 0) throw std::invalid_argument("Physical tags must be nonnegative.");
        return numeric;
    }
    for (const auto& [key, name] : mesh.physical_names) {
        if (key.first == dimension && name == token) return key.second;
    }
    throw std::invalid_argument("Unknown Gmsh physical group: " + std::string(token));
}

ScalarField3D constant(double value) {
    return [value](double, double, double) { return value; };
}

enum class BoundaryKind { temperature, flux, convection };
struct Boundary {
    BoundaryKind kind;
    double value;
    double ambient{};
};

struct Settings {
    std::map<int, double> materials;
    std::map<int, SymmetricTensor3D> tensor_materials;
    std::map<int, double> heat_sources;
    std::map<int, Boundary> surfaces;
    std::optional<double> source;
    std::optional<fs::path> vtk;
    bool unit_example{};
    bool flux_report{};
    bool phase_timings{};
    bool balance_report{};
    bool jump_report{};
    bool quality_report{};
    bool check_mesh_only{};
    std::optional<double> minimum_mean_ratio;
};

Settings read_settings(int argc, char** argv, int first,
                       const toxal::io::GmshTetrahedralMesh3D& mesh) {
    if (first >= argc) throw std::invalid_argument(usage);
    Settings settings;
    if (argc == first + 1 && !std::string_view(argv[first]).starts_with("--")) {
        const int tag = physical_tag(argv[first], 2, mesh);
        if (tag == 0) throw std::invalid_argument("The example needs a positive Dirichlet tag.");
        settings.unit_example = true;
        settings.source = 1.0;
        settings.surfaces.emplace(tag, Boundary{BoundaryKind::temperature, 0.0});
        return settings;
    }

    int index = first;
    auto next = [&]() -> std::string_view {
        if (index == argc) throw std::invalid_argument(usage);
        return argv[index++];
    };
    while (index < argc) {
        const auto option = next();
        if (option == "--material") {
            const int tag = physical_tag(next(), 3, mesh);
            const double k = number<double>(next());
            if (!(k > 0.0)) throw std::invalid_argument("Material conductivity must be positive.");
            if (settings.tensor_materials.contains(tag) || !settings.materials.emplace(tag, k).second) {
                throw std::invalid_argument("Duplicate material tag " + std::to_string(tag));
            }
        } else if (option == "--material-tensor") {
            const int tag = physical_tag(next(), 3, mesh);
            // Components: xx yy zz xy xz yz, global Cartesian axes.
            const SymmetricTensor3D tensor{number<double>(next()), number<double>(next()),
                                           number<double>(next()), number<double>(next()),
                                           number<double>(next()), number<double>(next())};
            if (settings.materials.contains(tag) ||
                !settings.tensor_materials.emplace(tag, tensor).second) {
                throw std::invalid_argument("Duplicate material tag " + std::to_string(tag));
            }
        } else if (option == "--heat-source") {
            const int tag = physical_tag(next(), 3, mesh);
            const double heat = number<double>(next());
            if (!settings.heat_sources.emplace(tag, heat).second) {
                throw std::invalid_argument("Duplicate heat source for volume tag " + std::to_string(tag));
            }
        } else if (option == "--source") {
            if (settings.source) throw std::invalid_argument("Duplicate --source.");
            settings.source = number<double>(next());
        } else if (option == "--vtk") {
            if (settings.vtk) throw std::invalid_argument("Duplicate --vtk.");
            settings.vtk = fs::path(next());
        } else if (option == "--flux-report") {
            if (settings.flux_report) throw std::invalid_argument("Duplicate --flux-report.");
            settings.flux_report = true;
        } else if (option == "--jump-report") {
            if (settings.jump_report) throw std::invalid_argument("Duplicate --jump-report.");
            settings.jump_report = true;
        } else if (option == "--phase-timings") {
            if (settings.phase_timings) throw std::invalid_argument("Duplicate --phase-timings.");
            settings.phase_timings = true;
        } else if (option == "--balance-report") {
            if (settings.balance_report) throw std::invalid_argument("Duplicate --balance-report.");
            settings.balance_report = true;
        } else if (option == "--quality-report") {
            if (settings.quality_report) throw std::invalid_argument("Duplicate --quality-report.");
            settings.quality_report = true;
        } else if (option == "--check-mesh") {
            if (settings.check_mesh_only) throw std::invalid_argument("Duplicate --check-mesh.");
            settings.check_mesh_only = true;
            settings.quality_report = true;
        } else if (option == "--min-mean-ratio") {
            if (settings.minimum_mean_ratio) throw std::invalid_argument("Duplicate --min-mean-ratio.");
            const double threshold = number<double>(next());
            if (!(threshold > 0.0 && threshold <= 1.0)) {
                throw std::invalid_argument("Minimum mean ratio must be in (0, 1].");
            }
            settings.minimum_mean_ratio = threshold;
        } else if (option == "--temperature" || option == "--flux" || option == "--convection") {
            const int tag = physical_tag(next(), 2, mesh);
            Boundary condition{BoundaryKind::temperature, number<double>(next())};
            if (option == "--flux") condition.kind = BoundaryKind::flux;
            if (option == "--convection") {
                condition.kind = BoundaryKind::convection;
                if (condition.value < 0.0) throw std::invalid_argument("Convection h must be nonnegative.");
                condition.ambient = number<double>(next());
            }
            if (!settings.surfaces.emplace(tag, condition).second) {
                throw std::invalid_argument("Duplicate surface condition on tag " + std::to_string(tag));
            }
        } else {
            throw std::invalid_argument("Unknown option " + std::string(option) + "\n" + usage);
        }
    }
    if (settings.minimum_mean_ratio) settings.quality_report = true;
    if (settings.check_mesh_only) {
        if (!settings.materials.empty() || !settings.tensor_materials.empty() ||
            !settings.heat_sources.empty() || !settings.surfaces.empty() ||
            settings.source || settings.vtk || settings.flux_report || settings.balance_report ||
            settings.jump_report) {
            throw std::invalid_argument("--check-mesh cannot be combined with simulation options.");
        }
    } else if (settings.materials.empty() && settings.tensor_materials.empty()) {
        throw std::invalid_argument("Supply at least one --material or --material-tensor.");
    }
    return settings;
}

template<class Value>
void check_selected_tags(const std::map<int, Value>& selected, const std::vector<int>& mesh_tags,
                         std::string_view entity) {
    const std::set<int> present(mesh_tags.begin(), mesh_tags.end());
    for (const auto& entry : selected) {
        if (!present.contains(entry.first)) {
            throw std::invalid_argument("No " + std::string(entity) + " with physical tag " +
                                        std::to_string(entry.first));
        }
    }
}

ScalarDiffusion3DProblem bind_problem(toxal::io::GmshTetrahedralMesh3D& imported,
                                      const Settings& settings) {
    ScalarDiffusion3DProblem problem;
    problem.mesh = std::move(imported.mesh);
    problem.source = constant(settings.source.value_or(0.0));
    if (settings.unit_example) {
        problem.diffusivity = constant(1.0);
    } else {
        check_selected_tags(settings.materials, imported.volume_physical_tags, "volume");
        check_selected_tags(settings.tensor_materials, imported.volume_physical_tags, "volume");
        const bool any_tensor = !settings.tensor_materials.empty();
        if (any_tensor) {
            problem.cell_diffusivity_tensors.reserve(imported.volume_physical_tags.size());
        } else {
            problem.cell_diffusivity.reserve(imported.volume_physical_tags.size());
        }
        for (int tag : imported.volume_physical_tags) {
            const auto scalar = settings.materials.find(tag);
            const auto tensor = settings.tensor_materials.find(tag);
            if (scalar == settings.materials.end() &&
                tensor == settings.tensor_materials.end()) {
                throw std::invalid_argument("Missing conductivity for volume tag " + std::to_string(tag));
            }
            if (any_tensor) {
                // Promote isotropic regions to diagonal tensors for mixed media.
                const SymmetricTensor3D k = tensor == settings.tensor_materials.end()
                    ? SymmetricTensor3D{scalar->second, scalar->second, scalar->second}
                    : tensor->second;
                problem.cell_diffusivity_tensors.push_back(k);
            } else {
                problem.cell_diffusivity.push_back(scalar->second);
            }
        }
    }
    check_selected_tags(settings.heat_sources, imported.volume_physical_tags, "volume");
    if (!settings.heat_sources.empty()) {
        problem.cell_source.reserve(imported.volume_physical_tags.size());
        for (const int tag : imported.volume_physical_tags) {
            const auto found = settings.heat_sources.find(tag);
            problem.cell_source.push_back(
                found == settings.heat_sources.end() ? 0.0 : found->second);
        }
    }
    check_selected_tags(settings.surfaces, imported.exterior_physical_tags, "exterior face");
    for (std::size_t i = 0; i < imported.exterior_faces.size(); ++i) {
        const auto found = settings.surfaces.find(imported.exterior_physical_tags[i]);
        if (found == settings.surfaces.end()) continue;
        const auto& [kind, value, ambient] = found->second;
        const auto& face = imported.exterior_faces[i];
        switch (kind) {
        case BoundaryKind::temperature: problem.dirichlet_faces.push_back({face, constant(value)}); break;
        case BoundaryKind::flux: problem.neumann_faces.push_back({face, constant(value)}); break;
        case BoundaryKind::convection:
            problem.robin_faces.push_back({face, constant(value), constant(ambient)}); break;
        }
    }
    return problem;
}

// Publish only a completely written frame. An exclusively created sibling
// directory also separates simultaneous writers and keeps rename on one volume.
void export_result(const fs::path& target, const ScalarDiffusion3DProblem& problem,
                   const std::vector<double>& temperature, const std::vector<int>& tags,
                   double uniform_source) {
    const auto fields = evaluate_p1_tetrahedral_flux_3d(problem, temperature);
    std::vector<double> effective_generation = problem.cell_source;
    for (double& value : effective_generation) {
        value += uniform_source;
        if (!std::isfinite(value)) {
            throw std::overflow_error("Effective cell heat generation is non-finite.");
        }
    }
    fs::path temporary;
    for (std::size_t attempt = 0; ; ++attempt) {
        temporary = target;
        temporary += ".tmp." + std::to_string(attempt);
        if (fs::create_directory(temporary)) break;
    }
    const auto frame = temporary / "frame.vtk";
    struct Cleanup {
        const fs::path& frame;
        const fs::path& directory;
        ~Cleanup() {
            std::error_code ignored;
            fs::remove(frame, ignored);
            fs::remove(directory, ignored);
        }
    } cleanup{frame, temporary};
    std::ofstream output(frame);
    if (!output) throw std::runtime_error("Cannot open VTK output: " + frame.string());
    toxal::io::write_legacy_vtk_conduction_3d(
        output, problem.mesh, temperature, tags, fields, effective_generation);
    output.close();
    if (!output) throw std::runtime_error("Could not finish writing VTK output.");
    fs::rename(frame, target);
}

void report_interfaces(const std::vector<toxal::io::GmshInteriorInterface3D>& interfaces,
                       const std::vector<int>& volume_tags) {
    std::map<std::array<int, 3>, std::size_t> counts;
    for (const auto& entry : interfaces) {
        const auto a = volume_tags.at(entry.cells[0]);
        const auto b = volume_tags.at(entry.cells[1]);
        ++counts[{entry.physical_tag, std::min(a,b), std::max(a,b)}];
    }
    std::cout << "Explicit interior triangles (metadata only): " << interfaces.size() << '\n';
    for (const auto& [key, n] : counts) {
        std::cout << "  interface tag " << key[0] << ": volume_tags=" << key[1] << ','
                  << key[2] << " faces=" << n << '\n';
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 3) throw std::invalid_argument(usage);
        using Clock = std::chrono::steady_clock;
        const auto phase_start = Clock::now();
        std::ifstream input(argv[1]);
        if (!input) throw std::runtime_error("Cannot open Gmsh input: " + std::string(argv[1]));
        const bool include_interfaces =
            std::string_view(argv[2]) == "--include-interior-interfaces";
        std::vector<toxal::io::GmshInteriorInterface3D> interfaces;
        auto imported = include_interfaces
            ? toxal::io::read_gmsh_tetrahedra(input, interfaces)
            : toxal::io::read_gmsh_tetrahedra(input);
        const auto mesh_ready = Clock::now();
        const auto settings = read_settings(argc, argv, include_interfaces ? 3 : 2, imported);
        // Never silently interpret a shared interior/exterior group as an
        // exterior-only prescription. Internal interface data is metadata.
        for (const auto& entry : interfaces) {
            if (settings.surfaces.contains(entry.physical_tag)) {
                throw std::invalid_argument(
                    "Temperature, flux or convection tag also contains an interior triangle; use an exterior-only group.");
            }
        }
        if (settings.vtk && fs::exists(*settings.vtk) && fs::equivalent(*settings.vtk, argv[1])) {
            throw std::invalid_argument("VTK output would overwrite the input mesh.");
        }
        if (settings.quality_report) {
            const auto quality = summarize_mesh_quality_3d(imported.mesh);
            const auto worst_index = quality.worst_element_index;
            std::cout << std::setprecision(17)
                      << "TOXAL Gmsh tetrahedral mesh quality\n"
                      << "Mesh nodes: " << imported.mesh.nodes.size() << '\n'
                      << "Mesh tetrahedra: " << imported.mesh.elements.size() << '\n'
                      << "Total tetrahedral volume [m^3]: " << quality.total_volume << '\n'
                      << "Minimum mean ratio: " << quality.minimum_mean_ratio << '\n'
                      << "Worst tetrahedron index (zero-based): " << worst_index << '\n'
                      << "Minimum dihedral angle [degrees]: "
                      << quality.minimum_dihedral_angle * (180.0 / std::acos(-1.0)) << '\n';
            if (settings.minimum_mean_ratio &&
                quality.minimum_mean_ratio < *settings.minimum_mean_ratio) {
                throw std::runtime_error(
                    "Mesh mean-ratio quality gate failed at tetrahedron " +
                    std::to_string(worst_index) + ". Required " +
                    std::to_string(*settings.minimum_mean_ratio) +
                    ", observed " + std::to_string(quality.minimum_mean_ratio) + ".");
            }
        }
        if (settings.check_mesh_only) {
            if (include_interfaces) report_interfaces(interfaces, imported.volume_physical_tags);
            return 0;
        }
        auto problem = bind_problem(imported, settings);

        toxal::linalg::SolverOptions options;
        options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
        options.relative_tolerance = settings.unit_example ? 1e-11 : 1e-12;
        if (!settings.unit_example) options.absolute_tolerance = 0.0;
        const auto solve_start = Clock::now();
        const auto result = solve_scalar_diffusion_3d(problem, options);
        const auto solve_end = Clock::now();
        if (!result.linear_solver.converged) throw std::runtime_error(result.linear_solver.message);
        if (settings.vtk) export_result(
            *settings.vtk, problem, result.values, imported.volume_physical_tags,
            settings.source.value_or(0.0));
        if (settings.flux_report) {
            const auto fields = evaluate_p1_tetrahedral_flux_3d(problem, result.values);
            const auto report = evaluate_tagged_boundary_flux_3d(
                problem.mesh, imported.exterior_faces, imported.exterior_physical_tags, fields);
            long double net_rate = 0;
            std::cout << std::setprecision(17)
                      << "Boundary conductive flux (raw P1, non-equilibrated):\n";
            for (const auto& group : report) {
                std::cout << "  physical tag " << group.physical_tag
                          << ": faces=" << group.face_count
                          << " area_m2=" << group.area
                          << " outward_W=" << group.outward_heat_rate << '\n';
                net_rate += group.outward_heat_rate;
            }
            if (!std::isfinite(net_rate) ||
                std::abs(net_rate) > static_cast<long double>(std::numeric_limits<double>::max())) {
                throw std::overflow_error("Net outward heat rate is not finite.");
            }
            std::cout << "Net outward conductive heat rate [W]: "
                      << static_cast<double>(net_rate) << '\n';
        }
        if (settings.jump_report) {
            const auto fields = evaluate_p1_tetrahedral_flux_3d(problem, result.values);
            const auto jumps = evaluate_interior_flux_jumps_3d(problem.mesh, fields);
            std::cout << std::setprecision(17)
                      << "Interior flux-jump indicator (raw P1; no source/boundary residual): "
                      << jumps.global_indicator << '\n'
                      << "Interior faces checked: " << jumps.faces.size() << '\n'
                      << "Maximum interior normal heat-flux jump [W/m^2]: "
                      << jumps.maximum_absolute_normal_jump << '\n';
        }
        if (settings.balance_report) {
            const auto balance = evaluate_diffusion_energy_balance_3d(problem, result.values);
            std::cout << std::setprecision(17)
                      << "FEM generated heat [W]: " << balance.generated_heat << '\n'
                      << "FEM Neumann outward heat [W]: " << balance.neumann_outward_heat << '\n'
                      << "FEM Robin outward heat [W]: " << balance.robin_outward_heat << '\n'
                      << "FEM constrained-node outward reaction [W]: "
                      << balance.constraint_outward_heat << '\n'
                      << "FEM signed energy balance defect [W]: "
                      << balance.signed_balance_defect << '\n'
                      << "FEM maximum free-equation residual [W]: "
                      << balance.max_free_equation_residual << '\n'
                      << "FEM constrained nodes: " << balance.constrained_nodes << '\n'
                      << "FEM free nodes: " << balance.free_nodes << '\n';
        }
        const auto [lo, hi] = std::minmax_element(result.values.begin(), result.values.end());
        std::cout << std::setprecision(17)
                  << "TOXAL imported Gmsh P1 tetrahedral diffusion\n"
                  << "Nodes: " << problem.mesh.nodes.size() << '\n'
                  << "Tetrahedra: " << problem.mesh.elements.size() << '\n'
                  << "Dirichlet faces: " << problem.dirichlet_faces.size() << '\n'
                  << "CG iterations: " << result.linear_solver.iterations << '\n'
                  << "True residual: " << result.linear_solver.residual_norm << '\n'
                  << "Scalar range: " << *lo << " to " << *hi << '\n';
        if (include_interfaces) report_interfaces(interfaces, imported.volume_physical_tags);
        if (settings.phase_timings) {
            const auto elapsed = [](auto first, auto last) {
                return std::chrono::duration<double>(last - first).count();
            };
            std::cout << "Timing mesh import [s]: " << elapsed(phase_start, mesh_ready) << '\n'
                      << "Timing problem binding [s]: " << elapsed(mesh_ready, solve_start) << '\n'
                      << "Timing assembly and solve [s]: " << elapsed(solve_start, solve_end) << '\n'
                      << "Timing diagnostics [s]: " << elapsed(solve_end, Clock::now()) << '\n';
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
