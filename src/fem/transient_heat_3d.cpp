#include "toxal/fem/transient_heat_3d.hpp"

#include "toxal/fem/simplex_quadrature.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include "p1_integration_3d.hpp"
#include "positive_affine_source_3d.hpp"
#include "enthalpy_quadrature_3d.hpp"
#include "transient_heat_3d_internal.hpp"
#include "../linalg/streaming_csr_builder.hpp"
#include "../linalg/csr_dirichlet_projection.hpp"
#include "../linalg/streaming_csr_combination.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace toxal::fem {
namespace detail {

using toxal::linalg::CsrMatrix;
using toxal::linalg::Triplet;

static double positive(double value, const char* what) {
    if (!std::isfinite(value) || !(value > 0.0)) {
        throw std::invalid_argument(std::string(what) + " must be finite and positive.");
    }
    return value;
}

static void impose(std::vector<std::optional<double>>& constraints,
            std::size_t node, double value) {
    if (!std::isfinite(value)) {
        throw std::invalid_argument("Transient 3D Dirichlet values must be finite.");
    }
    if (constraints[node]) {
        const double former = *constraints[node];
        const double scale = std::max({1.0, std::abs(former), std::abs(value)});
        if (std::abs(former - value) >
            64.0 * std::numeric_limits<double>::epsilon() * scale) {
            throw std::invalid_argument("Conflicting transient 3D Dirichlet values.");
        }
    } else {
        constraints[node] = value;
    }
}

static std::vector<std::optional<double>> evaluate_prescribed_values(
    const PreparedTransientHeat3D& prepared,
    double time
) {
    if (!std::isfinite(time) || prepared.mesh == nullptr ||
        prepared.mesh->nodes.size() != prepared.prescribed.size()) {
        throw std::logic_error(
            "Transient 3D time-dependent Dirichlet preparation is inconsistent.");
    }
    auto values = prepared.prescribed;
    for (const auto& [node, field] : prepared.time_dependent_prescribed) {
        if (node >= values.size() || !field) {
            throw std::logic_error(
                "Transient 3D time-dependent Dirichlet callback is invalid.");
        }
        const auto& point = prepared.mesh->nodes[node];
        impose(values, node, field(point.x, point.y, point.z, time));
    }
    return values;
}

static double checked_energy_sum(long double total) {
    if (!std::isfinite(total) ||
        std::abs(total) > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error("Transient 3D energy sum is outside the finite range.");
    }
    return static_cast<double>(total);
}

static long double sum_load(const std::vector<double>& values) {
    long double total = 0.0L;
    for (double value : values) total += value;
    return total;
}

static double sum(const std::vector<double>& values) {
    return checked_energy_sum(sum_load(values));
}

static double weighted_endpoint_load(
    std::size_t row, double theta, const std::vector<double>& next,
    const std::vector<double>& previous
) {
    double value = theta * next[row];
    if (theta < 1.0) {
        value += (1.0 - theta) * previous[row];
    }
    return value;
}

static long double validate_and_sum_weighted_load(
    double theta, const std::vector<double>& next, const std::vector<double>& previous,
    const char* overflow_message
) {
    long double total = 0.0L;
    for (std::size_t row = 0; row < next.size(); ++row) {
        const double value = weighted_endpoint_load(row, theta, next, previous);
        if (!std::isfinite(value)) {
            throw std::overflow_error(overflow_message);
        }
        // Delay the bound/check of the aggregate until the energy diagnostic,
        // as before. Only individual weighted entries are checked here.
        total += value;
    }
    return total;
}

static double dot(const std::vector<double>& a, const std::vector<double>& b) {
    long double total = 0.0L;
    for (std::size_t i = 0; i < a.size(); ++i) {
        total += static_cast<long double>(a[i]) * b[i];
    }
    if (!std::isfinite(total) ||
        std::abs(total) > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error("Transient 3D heat content is outside the finite range.");
    }
    return static_cast<double>(total);
}

static void validate_time_grid(const TransientHeat3DOptions& options) {
    if (!std::isfinite(options.time_step) || !(options.time_step > 0.0) ||
        !std::isfinite(options.start_time) || options.steps == 0U) {
        throw std::invalid_argument("Transient 3D time step, start and step count are invalid.");
    }
    const double final_time = options.start_time +
        options.time_step * static_cast<double>(options.steps);
    if (!std::isfinite(final_time) || !(final_time > options.start_time)) {
        throw std::invalid_argument("Transient 3D final time must advance and be finite.");
    }
    double previous_time = options.start_time;
    for (std::size_t completed = 0; completed < options.steps; ++completed) {
        const double step_time = options.start_time +
            options.time_step * static_cast<double>(completed + 1U);
        if (!std::isfinite(step_time) || !(step_time > previous_time)) {
            throw std::invalid_argument(
                "Transient 3D time step is too small to advance representable physical time.");
        }
        previous_time = step_time;
    }
    if (options.scheme != TransientHeat3DScheme::BackwardEuler &&
        options.scheme != TransientHeat3DScheme::CrankNicolson) {
        throw std::invalid_argument("Unknown transient 3D time scheme.");
    }
}

static void mirror_tetrahedral_mass(std::array<std::array<double, 4>, 4>& mass) {
    // The two product orderings can round differently. Mirror the lower
    // triangle before emitting any triplets, including earlier upper rows.
    for (std::size_t i = 0; i < mass.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            mass[j][i] = mass[i][j];
        }
    }
}

// Degree-three barycentric moments: integral(lambda_i lambda_j lambda_k)
// is V/120 when distinct, V/60 for exactly two equal, V/20 when all equal.
template<class NodalCapacity>
static auto exact_nodal_capacity_mass(NodalCapacity capacity, const double determinant) {
    const long double volume = std::abs(static_cast<long double>(determinant))/6.0L;
    if (!(volume>0) || !std::isfinite(volume))
        throw std::overflow_error("Transient 3D element volume is not representable.");
    std::array<std::array<double,4>,4> mass{};
    for (std::size_t i=0;i<4;++i) {
        for (std::size_t j=i;j<4;++j) {
            long double weighted=0.0L;
            for (std::size_t k=0;k<4;++k) {
                const auto multiplicity = i==j && j==k ? 6 :
                    (i==j || i==k || j==k ? 2 : 1);
                weighted+=(static_cast<long double>(multiplicity)/120.0L)*capacity(k);
            }
            const long double value=volume*weighted;
            if (!std::isfinite(value) ||
                value>static_cast<long double>(std::numeric_limits<double>::max())) {
                throw std::overflow_error("Transient 3D nodal-capacity mass matrix overflowed.");
            }
            mass[i][j]=mass[j][i]=static_cast<double>(value);
        }
    }
    return mass;
}

static auto sampled_capacity_mass(
    std::size_t element, const SampledCapacity3D& capacity, double determinant
) {
    const auto jac=std::abs(static_cast<long double>(determinant));
    if (!(jac>0.) || !std::isfinite(jac))
        throw std::overflow_error("Transient 3D element volume is not representable.");
    std::array<std::array<long double,4>,4> integral{};
    for (const auto& q:enthalpy_quadrature_3d) {
        const auto weight=q.weight*positive(capacity(element,q.basis),"Sampled thermal capacity");
        for (std::size_t i=0;i<4;++i) {
            const auto row=weight*q.basis[i];
            for (std::size_t j=0;j<=i;++j) integral[i][j]+=row*q.basis[j];
        }
    }
    std::array<std::array<double,4>,4> mass{};
    for (std::size_t i=0;i<4;++i) for (std::size_t j=0;j<=i;++j) {
        const auto value=jac*integral[i][j];
        if (!(value>0.) || !std::isfinite(value) || value>std::numeric_limits<double>::max())
            throw std::overflow_error("Transient 3D sampled capacity matrix is out of range.");
        mass[i][j]=static_cast<double>(value);
        if (!(mass[i][j]>0.))
            throw std::underflow_error("Transient 3D sampled capacity matrix underflowed.");
    }
    return mass;
}

PreparedTransientHeat3D prepare_transient_heat_3d(
    const TransientHeat3DProblem& problem,
    double start_time,
    const SampledCapacity3D& sampled_capacity,
    TransientHeatPreparationTimings3D* timings,
    const AffineCapacity3D& affine_capacity
) {
    using Clock = std::chrono::steady_clock;
    const auto now = [timings] { return timings ? Clock::now() : Clock::time_point{}; };
    const auto elapsed = [](Clock::time_point a, Clock::time_point b) {
        return std::chrono::duration<double>(b - a).count();
    };
    const auto begin = now();
    double sampled_seconds = 0.;
    if (!std::isfinite(start_time)) {
        throw std::invalid_argument("Transient 3D start time must be finite.");
    }
    const auto& diffusion = problem.diffusion;
    const auto& mesh = diffusion.mesh;
    // Validates geometry, connectivity, and exterior boundary assignments.
    ExteriorFaceAssignments3D exterior(mesh);
    const std::size_t n = mesh.nodes.size();
    const bool spatial_capacity = static_cast<bool>(problem.volumetric_capacity);
    const bool cell_capacity = !problem.cell_volumetric_capacity.empty();
    const bool nodal_capacity = !problem.nodal_volumetric_capacity.empty();
    const bool cell_affine_capacity = !problem.cell_affine_volumetric_capacity.empty();
    const bool interior_capacity = static_cast<bool>(sampled_capacity);
    if (affine_capacity && !interior_capacity)
        throw std::invalid_argument("Certified affine capacity requires an interior fallback.");
    const bool time_dependent_capacity =
        static_cast<bool>(problem.time_dependent_volumetric_capacity);
    if (time_dependent_capacity) {
        if (spatial_capacity || cell_capacity || nodal_capacity || cell_affine_capacity || interior_capacity) {
            throw std::invalid_argument(
                "Time-dependent capacity cannot be combined with static capacity.");
        }
    } else if (static_cast<int>(spatial_capacity) + static_cast<int>(cell_capacity) +
                   static_cast<int>(nodal_capacity) + static_cast<int>(cell_affine_capacity) +
                   static_cast<int>(interior_capacity) != 1) {
        throw std::invalid_argument("Choose exactly one transient 3D capacity representation.");
    }
    if (cell_capacity && problem.cell_volumetric_capacity.size() != mesh.elements.size()) {
        throw std::invalid_argument("Transient 3D cell capacity length mismatch.");
    }
    if (nodal_capacity && problem.nodal_volumetric_capacity.size() != n) {
        throw std::invalid_argument("Transient 3D nodal capacity length mismatch.");
    }
    if (cell_affine_capacity && problem.cell_affine_volumetric_capacity.size()!=mesh.elements.size()) {
        throw std::invalid_argument("Transient 3D cell-affine capacity length mismatch.");
    }
    const bool time_dependent_scalar_conductivity =
        static_cast<bool>(problem.time_dependent_diffusivity);
    const bool time_dependent_tensor_conductivity =
        static_cast<bool>(problem.time_dependent_diffusivity_tensor);
    if (time_dependent_scalar_conductivity && time_dependent_tensor_conductivity) {
        throw std::invalid_argument(
            "Select time-dependent scalar or tensor conductivity, not both.");
    }
    const bool time_dependent_conductivity =
        time_dependent_scalar_conductivity || time_dependent_tensor_conductivity;
    const bool static_conductivity =
        static_cast<bool>(diffusion.diffusivity) ||
        static_cast<bool>(diffusion.diffusivity_tensor) ||
        !diffusion.cell_diffusivity.empty() ||
        !diffusion.cell_diffusivity_tensors.empty();
    if (time_dependent_conductivity && static_conductivity) {
        throw std::invalid_argument(
            "Time-dependent conductivity cannot be combined with static conductivity.");
    }
    if (diffusion.cell_source.size() != 0U &&
        diffusion.cell_source.size() != mesh.elements.size()) {
        throw std::invalid_argument("Transient 3D cell heat-source length mismatch.");
    }
    const bool nodal_positive_source = !problem.nodal_positive_affine_source.empty();
    const bool cell_positive_source = !problem.cell_positive_affine_source.empty();
    if (nodal_positive_source && cell_positive_source) {
        throw std::invalid_argument("Choose one transient 3D positive affine source representation.");
    }
    if (nodal_positive_source && problem.nodal_positive_affine_source.size() != n) {
        throw std::invalid_argument("Transient 3D nodal positive affine source length mismatch.");
    }
    for (const double value : problem.nodal_positive_affine_source) {
        if (!std::isfinite(value))
            throw std::invalid_argument("Transient 3D positive affine source must be finite.");
    }
    const bool positive_affine_source = nodal_positive_source || cell_positive_source;
    if (cell_positive_source &&
        problem.cell_positive_affine_source.size() != mesh.elements.size()) {
        throw std::invalid_argument("Transient 3D positive affine source length mismatch.");
    }
    for (const auto& source : problem.cell_positive_affine_source) {
        for (double value : source) {
            if (!std::isfinite(value))
                throw std::invalid_argument("Transient 3D positive affine source must be finite.");
        }
    }
    for (const double capacity : problem.cell_volumetric_capacity) {
        (void)positive(capacity, "Volumetric heat capacity");
    }
    for (const double capacity : problem.nodal_volumetric_capacity) {
        (void)positive(capacity, "Nodal volumetric heat capacity");
    }
    for (const auto& values : problem.cell_affine_volumetric_capacity) {
        for(double capacity:values)(void)positive(capacity,"Cell-affine volumetric heat capacity");
    }
    for (const double source : diffusion.cell_source) {
        if (!std::isfinite(source)) {
            throw std::invalid_argument("Transient 3D cell source must be finite.");
        }
    }
    if (problem.initial_temperature.size() != n) {
        throw std::invalid_argument("Transient 3D initial temperature length mismatch.");
    }

    std::optional<DiffusionMaterials3D> static_materials;
    if (!time_dependent_conductivity) {
        static_materials.emplace(diffusion);
    }
    PreparedTransientHeat3D prepared;
    prepared.mesh = &mesh;
    prepared.time_dependent_source = problem.time_dependent_source;
    switch (problem.source_quadrature) {
    case TransientHeatSourceQuadrature3D::DegreeTwo: break;
    case TransientHeatSourceQuadrature3D::DegreeThree:
        prepared.cubic_source_quadrature = true;
        break;
    default: throw std::invalid_argument("Unknown transient 3D source quadrature.");
    }
    switch (problem.capacity_quadrature) {
    case TransientHeatCapacityQuadrature3D::DegreeTwo: break;
    case TransientHeatCapacityQuadrature3D::DegreeThree:
        if (!time_dependent_capacity) {
            throw std::invalid_argument(
                "Degree-three transient 3D capacity quadrature requires a time-dependent capacity.");
        }
        prepared.cubic_capacity_quadrature = true;
        break;
    default: throw std::invalid_argument("Unknown transient 3D capacity quadrature.");
    }
    const bool cubic_static_source = prepared.cubic_source_quadrature && diffusion.source;
    prepared.time_dependent_diffusivity = problem.time_dependent_diffusivity;
    prepared.time_dependent_diffusivity_tensor =
        problem.time_dependent_diffusivity_tensor;
    prepared.time_dependent_volumetric_capacity =
        problem.time_dependent_volumetric_capacity;
    if (prepared.time_dependent_source) {
        prepared.element_jacobians=ElementJacobianSequence(mesh.elements.size());
    }
    prepared.prescribed.resize(n);
    prepared.constrained.assign(n, false);
    std::set<std::size_t> explicit_nodes;
    for (const auto& boundary : diffusion.dirichlet_constraints) {
        if (boundary.node >= n) {
            throw std::out_of_range("Transient 3D Dirichlet node is missing.");
        }
        if (!explicit_nodes.insert(boundary.node).second) {
            throw std::invalid_argument("Duplicate transient 3D Dirichlet vertex constraint.");
        }
        impose(prepared.prescribed, boundary.node, boundary.value);
    }
    for (const auto& boundary : diffusion.dirichlet_faces) {
        exterior.claim(boundary.face);
        if (!boundary.value) {
            throw std::invalid_argument("Transient 3D Dirichlet face needs a value.");
        }
        for (const auto node : boundary.face) {
            const auto& point = mesh.nodes[node];
            impose(prepared.prescribed, node,
                   boundary.value(point.x, point.y, point.z));
        }
    }
    for (const auto& boundary : problem.time_dependent_dirichlet_constraints) {
        if (boundary.node >= n) {
            throw std::out_of_range(
                "Transient 3D time-dependent Dirichlet node is missing.");
        }
        if (!boundary.value) {
            throw std::invalid_argument(
                "Transient 3D time-dependent Dirichlet constraint needs a value.");
        }
        prepared.time_dependent_prescribed.push_back({boundary.node, boundary.value});
    }
    for (const auto& boundary : problem.time_dependent_dirichlet_faces) {
        exterior.claim(boundary.face);
        if (!boundary.value) {
            throw std::invalid_argument(
                "Transient 3D time-dependent Dirichlet face needs a value.");
        }
        for (const auto node : boundary.face) {
            prepared.time_dependent_prescribed.push_back({node, boundary.value});
        }
    }
    for (const auto& boundary : diffusion.neumann_faces) {
        exterior.claim(boundary.face);
        if (!boundary.outward_flux) {
            throw std::invalid_argument("Transient 3D Neumann face needs a flux.");
        }
    }
    for (const auto& boundary : diffusion.robin_faces) {
        exterior.claim(boundary.face);
        if (!boundary.transfer_coefficient || !boundary.ambient_value) {
            throw std::invalid_argument(
                "Transient 3D Robin face needs transfer and ambient fields.");
        }
    }

    for (const auto& boundary : problem.time_dependent_neumann_faces) {
        exterior.claim(boundary.face);
        if (!boundary.outward_flux) {
            throw std::invalid_argument(
                "Transient 3D time-dependent Neumann face needs a flux.");
        }
        const double area_scale = face_jacobian(mesh, boundary.face);
        prepared.time_dependent_neumann_faces.push_back({
            boundary.face, boundary.outward_flux, area_scale
        });
    }
    for (const auto& boundary : problem.time_dependent_robin_faces) {
        exterior.claim(boundary.face);
        if (!boundary.transfer_coefficient || !boundary.ambient_value) {
            throw std::invalid_argument(
                "Transient 3D time-dependent Robin face needs transfer and ambient fields.");
        }
        const double area_scale = face_jacobian(mesh, boundary.face);
        prepared.time_dependent_robin_faces.push_back({
            boundary.face, boundary.transfer_coefficient,
            boundary.ambient_value, area_scale
        });
    }

    std::stable_sort(prepared.time_dependent_prescribed.begin(),
                     prepared.time_dependent_prescribed.end(),
        [](const auto& a, const auto& b) { return a.node < b.node; });
    for (std::size_t node = 0; node < n; ++node) {
        prepared.constrained[node] = prepared.prescribed[node].has_value();
    }
    for (const auto& callback : prepared.time_dependent_prescribed) {
        prepared.constrained[callback.node] = true;
    }

    prepared.initial_state = problem.initial_temperature;
    for (const double value : prepared.initial_state) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument(
                "Transient 3D initial temperatures must be finite.");
        }
    }
    {
        const auto initial_prescribed = evaluate_prescribed_values(prepared, start_time);
        for (std::size_t node = 0; node < n; ++node) {
            if (initial_prescribed[node]) {
                prepared.initial_state[node] = *initial_prescribed[node];
            }
        }
    }

    std::optional<linalg::detail::StreamingCsrBuilder> mass_builder, stiffness_builder;
    // Only the static operators accumulate volume terms during preparation.
    // Defer a duplicate-sum overflow until callbacks have finished, just as
    // the previous triplet reduction did.
    if (!time_dependent_capacity) mass_builder.emplace(n, n, true);
    if (!time_dependent_conductivity) stiffness_builder.emplace(n, n, true);
    std::vector<Triplet> robin_entries;
    if (diffusion.robin_faces.size() > robin_entries.max_size() / 27U) {
        throw std::length_error("Transient 3D Robin matrix exceeds storage limits.");
    }
    robin_entries.reserve(diffusion.robin_faces.size() * 27U);

    std::vector<double> volume_load, neumann_load, ambient_load;
    if (diffusion.source || !diffusion.cell_source.empty() || positive_affine_source)
        volume_load.assign(n, 0.0);
    if (!diffusion.neumann_faces.empty()) neumann_load.assign(n, 0.0);
    if (!diffusion.robin_faces.empty()) ambient_load.assign(n, 0.0);
    const auto volume_begin = now();
    for (std::size_t element = 0; element < mesh.elements.size(); ++element) {
        const auto& cell = mesh.elements[element];
        const auto basis = evaluate_tetrahedron_p1_physical_gradients_3d(mesh, element);
        if (prepared.time_dependent_source) {
            const double jacobian = std::abs(basis.signed_jacobian_determinant);
            if (!std::isfinite(jacobian) || !(jacobian > 0.0)) {
                throw std::overflow_error("Transient 3D element volume is not representable.");
            }
            prepared.element_jacobians.append(jacobian);
        }
        std::array<std::array<double, 4>, 4> local_mass{};
        if (nodal_capacity || cell_affine_capacity) {
            local_mass=exact_nodal_capacity_mass(
                [&](std::size_t i) { return cell_affine_capacity ?
                    problem.cell_affine_volumetric_capacity[element][i] :
                    problem.nodal_volumetric_capacity[cell[i]]; },
                basis.signed_jacobian_determinant);
            if(cell_affine_capacity){
                for(const auto& row:local_mass)for(double value:row)
                    if(!(value>0.0))
                        throw std::underflow_error("Cell-affine thermal mass entry underflowed.");
            }
        } else if (interior_capacity) {
            const auto sample_begin = now();
            const auto affine=affine_capacity ? affine_capacity(element) : std::nullopt;
            if (affine) {
                for (double value : *affine) (void)positive(value,"Certified affine thermal capacity");
                local_mass=exact_nodal_capacity_mass(
                    [&](std::size_t i) { return (*affine)[i]; },basis.signed_jacobian_determinant);
                for (const auto& row : local_mass)
                    for (const double value : row)
                        if (!(value>0.))
                            throw std::underflow_error("Certified affine thermal mass matrix underflowed.");
                if (timings) ++timings->affine_capacity_cells;
            } else {
                local_mass=sampled_capacity_mass(element,sampled_capacity,basis.signed_jacobian_determinant);
                if (timings) ++timings->interior_capacity_cells;
            }
            if (timings) sampled_seconds += elapsed(sample_begin, now());
        }
        std::array<double, 4> local_source{};
        const double extra_source =
            diffusion.cell_source.empty() ? 0.0 : diffusion.cell_source[element];
        const auto add_source = [&](const Point3D& point,
                                    const std::array<double, 4>& shape, double weight) {
            const double spatial_source = diffusion.source
                ? diffusion.source(point.x, point.y, point.z) : 0.0;
            if (!std::isfinite(spatial_source)) {
                throw std::invalid_argument("Transient 3D source must be finite.");
            }
            const double source = spatial_source + extra_source;
            if (!std::isfinite(source)) {
                throw std::overflow_error("Transient 3D combined source overflowed.");
            }
            for (std::size_t i = 0; i < 4; ++i) {
                local_source[i] += source * shape[i] * weight;
            }
        };
        const auto add_cubic_source = [&] {
            if (!cubic_static_source) return;
            const double jacobian = std::abs(basis.signed_jacobian_determinant);
            for (const auto& quadrature : tetrahedron_degree_three_quadrature) {
                add_source(simplex_point(mesh, cell, quadrature.shape),
                           quadrature.shape, jacobian * quadrature.weight);
            }
        };
        const auto add_positive_affine_source = [&] {
            if (!positive_affine_source) return;
            const auto jacobian=basis.signed_jacobian_determinant;
            const auto active_load=[&] {
                if (cell_positive_source)
                    return integrate_positive_affine_source_3d(
                        problem.cell_positive_affine_source[element],jacobian);
                const auto& q=problem.nodal_positive_affine_source;
                return integrate_positive_affine_source_3d(
                    {q[cell[0]],q[cell[1]],q[cell[2]],q[cell[3]]},jacobian);
            }();
            for (std::size_t i=0; i<4; ++i) local_source[i]+=active_load[i];
        };
        if (!time_dependent_conductivity) {
            // Keep the established static-material integration path unchanged.
            const auto local_stiffness = integrate_p1_volume_3d(
                mesh, cell, basis, static_materials->on_cell(element),
                [&](const Point3D& point, const auto& shape, double weight) {
                    if (!time_dependent_capacity && !nodal_capacity && !cell_affine_capacity && !interior_capacity) {
                        const double capacity = cell_capacity
                            ? problem.cell_volumetric_capacity[element]
                            : positive(problem.volumetric_capacity(
                                           point.x, point.y, point.z),
                                       "Volumetric heat capacity");
                        for (std::size_t i = 0; i < 4; ++i) {
                            for (std::size_t j = 0; j < 4; ++j) {
                                local_mass[i][j] += capacity * shape[i] * shape[j] * weight;
                            }
                        }
                    }
                    if (!cubic_static_source) add_source(point, shape, weight);
                });
            add_cubic_source();
            add_positive_affine_source();
            if (!time_dependent_capacity) {
                mirror_tetrahedral_mass(local_mass);
            }
            for (std::size_t i = 0; i < 4; ++i) {
                if (!volume_load.empty()) {
                    volume_load[cell[i]] += local_source[i];
                    if (!std::isfinite(volume_load[cell[i]])) {
                        throw std::overflow_error("Transient 3D source load overflowed.");
                    }
                }
                for (std::size_t j = 0; j < 4; ++j) {
                    if (!std::isfinite(local_stiffness[i][j])) {
                        throw std::overflow_error("Transient 3D stiffness matrix overflowed.");
                    }
                    stiffness_builder->add(cell[i], cell[j], local_stiffness[i][j]);
                    if (!time_dependent_capacity) {
                        if (!std::isfinite(local_mass[i][j])) {
                            throw std::overflow_error("Transient 3D mass matrix overflowed.");
                        }
                        mass_builder->add(cell[i], cell[j], local_mass[i][j]);
                    }
                }
            }
        } else {
            // With dynamic conductivity only the static mass/source terms are
            // prepared here; K(x,y,z,t) is assembled at each time level below.
            const double jacobian = std::abs(basis.signed_jacobian_determinant);
            if (!std::isfinite(jacobian) || !(jacobian > 0.0)) {
                throw std::overflow_error("Transient 3D element volume is not representable.");
            }
            for (const auto& quadrature : tetrahedron_degree_two_quadrature) {
                const auto point = simplex_point(mesh, cell, quadrature.shape);
                const double weight = jacobian * quadrature.weight;
                if (!time_dependent_capacity && !nodal_capacity && !cell_affine_capacity && !interior_capacity) {
                    const double capacity = cell_capacity
                        ? problem.cell_volumetric_capacity[element]
                        : positive(problem.volumetric_capacity(
                                       point.x, point.y, point.z),
                                   "Volumetric heat capacity");
                    for (std::size_t i = 0; i < 4; ++i) {
                        for (std::size_t j = 0; j < 4; ++j) {
                            local_mass[i][j] +=
                                capacity * quadrature.shape[i] * quadrature.shape[j] * weight;
                        }
                    }
                }
                if (!cubic_static_source) add_source(point, quadrature.shape, weight);
            }
            add_cubic_source();
            add_positive_affine_source();
            if (!time_dependent_capacity) {
                mirror_tetrahedral_mass(local_mass);
            }
            for (std::size_t i = 0; i < 4; ++i) {
                if (!volume_load.empty()) {
                    volume_load[cell[i]] += local_source[i];
                    if (!std::isfinite(volume_load[cell[i]])) {
                        throw std::overflow_error("Transient 3D source load overflowed.");
                    }
                }
                if (!time_dependent_capacity) {
                    for (std::size_t j = 0; j < 4; ++j) {
                        if (!std::isfinite(local_mass[i][j])) {
                            throw std::overflow_error("Transient 3D mass matrix overflowed.");
                        }
                        mass_builder->add(cell[i], cell[j], local_mass[i][j]);
                    }
                }
            }
        }
    }

    const auto volume_end = now();
    for (const auto& boundary : diffusion.neumann_faces) {
        const double area_scale = face_jacobian(mesh, boundary.face);
        for (const auto& quadrature : triangle_face_degree_two_quadrature) {
            const auto point = simplex_point(mesh, boundary.face, quadrature.shape);
            const double flux = boundary.outward_flux(point.x, point.y, point.z);
            if (!std::isfinite(flux)) {
                throw std::invalid_argument("Transient 3D Neumann flux must be finite.");
            }
            for (std::size_t i = 0; i < 3; ++i) {
                neumann_load[boundary.face[i]] -=
                    flux * quadrature.shape[i] * area_scale * quadrature.weight;
                if (!std::isfinite(neumann_load[boundary.face[i]])) {
                    throw std::overflow_error("Transient 3D Neumann load overflowed.");
                }
            }
        }
    }
    for (const auto& boundary : diffusion.robin_faces) {
        const double area_scale = face_jacobian(mesh, boundary.face);
        for (const auto& quadrature : triangle_face_degree_two_quadrature) {
            const auto point = simplex_point(mesh, boundary.face, quadrature.shape);
            const double transfer =
                boundary.transfer_coefficient(point.x, point.y, point.z);
            const double ambient = boundary.ambient_value(point.x, point.y, point.z);
            if (!std::isfinite(transfer) || transfer < 0.0 ||
                !std::isfinite(ambient)) {
                throw std::invalid_argument(
                    "Transient 3D Robin data must be finite with h >= 0.");
            }
            const double weight = area_scale * quadrature.weight;
            for (std::size_t i = 0; i < 3; ++i) {
                ambient_load[boundary.face[i]] +=
                    transfer * ambient * quadrature.shape[i] * weight;
                if (!std::isfinite(ambient_load[boundary.face[i]])) {
                    throw std::overflow_error("Transient 3D Robin load overflowed.");
                }
                for (std::size_t j = 0; j < 3; ++j) {
                    const double value =
                        transfer * quadrature.shape[i] * quadrature.shape[j] * weight;
                    if (!std::isfinite(value)) {
                        throw std::overflow_error("Transient 3D Robin matrix overflowed.");
                    }
                    robin_entries.push_back(
                        {boundary.face[i], boundary.face[j], value});
                    // Append film terms after all volume terms to preserve
                    // the original per-entry floating-point reduction order.
                    if (stiffness_builder) {
                        stiffness_builder->add(boundary.face[i], boundary.face[j], value);
                    }
                }
            }
        }
    }

    if (!volume_load.empty() || !neumann_load.empty() || !ambient_load.empty()) {
        const auto value = [](const auto& load, std::size_t i) {
            return load.empty() ? 0.0 : load[i];
        };
        prepared.total_load.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
            prepared.total_load[i] = value(volume_load, i) + value(neumann_load, i) +
                                     value(ambient_load, i);
            if (!std::isfinite(prepared.total_load[i])) {
                throw std::overflow_error("Transient 3D total load overflowed.");
            }
        }
    }
    // Accumulate in the original node order and retain the wide value.
    // Check representability at the step's normal diagnostic boundary.
    prepared.volume_load_total = sum_load(volume_load);
    prepared.neumann_load_total = sum_load(neumann_load);
    prepared.ambient_load_total = sum_load(ambient_load);
    std::vector<double>{}.swap(volume_load);
    std::vector<double>{}.swap(neumann_load);
    std::vector<double>{}.swap(ambient_load);

    const auto csr_begin = now();
    prepared.mass = std::make_shared<const CsrMatrix>(mass_builder
        ? std::move(*mass_builder).finish()
        : CsrMatrix::from_triplets(n, n, {}));
    if (stiffness_builder) {
        prepared.stiffness = std::make_shared<const CsrMatrix>(
            std::move(*stiffness_builder).finish());
    }
    prepared.robin = std::make_shared<const CsrMatrix>(
        CsrMatrix::from_triplets(n, n, robin_entries));
    if (!prepared.stiffness) {
        // If volume stiffness is evaluated later, the placeholder and
        // diagnostic film are the same immutable matrix.
        prepared.stiffness = prepared.robin;
    }
    const auto csr_end = now();
    prepared.capacity_weights = prepared.mass->multiply(
        std::vector<double>(n, 1.0));
    if (timings) {
        timings->total_seconds += elapsed(begin, now());
        timings->volume_loop_seconds += elapsed(volume_begin, volume_end);
        timings->sampled_capacity_seconds += sampled_seconds;
        timings->csr_finalization_seconds += elapsed(csr_begin, csr_end);
    }
    return prepared;
}

namespace {

// Static material data is immutable and lives in the enclosing prepared
// problem for the complete solve. Only time-level data needs ownership here.
struct TransientHeat3DMaterialState {
    const PreparedTransientHeat3D* prepared;
    CsrEndpointSnapshot::Owner dynamic_mass;
    CsrEndpointSnapshot::Owner dynamic_stiffness;
    std::vector<double> dynamic_capacity_weights;

    [[nodiscard]] const CsrEndpointSnapshot::Owner& mass_owner() const {
        return dynamic_mass ? dynamic_mass : prepared->mass;
    }
    [[nodiscard]] const CsrEndpointSnapshot::Owner& stiffness_owner() const {
        // A dynamic state contains volume K only; the step adds static film.
        return dynamic_stiffness ? dynamic_stiffness : prepared->stiffness;
    }
    [[nodiscard]] const CsrMatrix& mass() const { return *mass_owner(); }
    [[nodiscard]] const CsrMatrix& stiffness() const { return *stiffness_owner(); }
    [[nodiscard]] const std::vector<double>& capacity_weights() const {
        return dynamic_mass ? dynamic_capacity_weights : prepared->capacity_weights;
    }
};

void prepare_step_operators(
    const PreparedTransientHeat3D& prepared,
    double time_step,
    TransientHeat3DScheme scheme,
    const TransientHeat3DMaterialState& previous_material,
    const TransientHeat3DMaterialState& next_material,
    TransientHeat3DStepCache& cache,
    const CsrEndpointSnapshot::Owner& previous_time_dependent_robin,
    const CsrEndpointSnapshot::Owner& next_time_dependent_robin,
    bool release_obsolete_ic0_early
) {
    if (cache.operators && cache.time_step == time_step &&
        cache.scheme == scheme &&
        cache.material_mass.matches(&previous_material.mass(), &next_material.mass()) &&
        cache.material_stiffness.matches(&previous_material.stiffness(), &next_material.stiffness()) &&
        cache.time_dependent_robin.matches(previous_time_dependent_robin.get(), next_time_dependent_robin.get())) {
        return;
    }

    // This slot cannot serve the requested step. Drop the obsolete arrays
    // before allocating replacements. Default mode still allows a hit if
    // the rebuilt CSR is exactly identical.
    cache.discard_operator_slot();
    if (release_obsolete_ic0_early) cache.cached_cg.release_cached_factor();

    const double theta =
        scheme == TransientHeat3DScheme::BackwardEuler ? 1.0 : 0.5;
    const bool dynamic_conductivity =
        static_cast<bool>(prepared.time_dependent_diffusivity) ||
        static_cast<bool>(prepared.time_dependent_diffusivity_tensor);
    TransientHeat3DStepOperators next;
    const bool has_separate_static_film = dynamic_conductivity && prepared.robin->non_zeros() != 0U;
    next.stream_previous_film = previous_time_dependent_robin && !has_separate_static_film;
    const bool project_next_film = next_time_dependent_robin && !has_separate_static_film;
    {
        std::optional<CsrMatrix> lhs_storage, rhs_storage;
        const auto add_film = [](std::optional<CsrMatrix>& adjusted,
                                 const CsrMatrix& volume, const CsrMatrix& film) {
            adjusted = CsrMatrix::linear_combination(
                adjusted ? *adjusted : volume, 1.0, film, 1.0);
        };
        if (has_separate_static_film) {
            // Dynamic material states contain K(t) only; the static
            // material path already includes the static film.
            add_film(lhs_storage, next_material.stiffness(), *prepared.robin);
            add_film(rhs_storage, previous_material.stiffness(), *prepared.robin);
        }
        if (next_time_dependent_robin && !project_next_film) {
            add_film(lhs_storage, next_material.stiffness(), *next_time_dependent_robin);
        }
        if (previous_time_dependent_robin && !next.stream_previous_film) {
            add_film(rhs_storage, previous_material.stiffness(), *previous_time_dependent_robin);
        }
        auto projected = project_next_film
            ? linalg::detail::CsrDirichletProjection::combine_nested(
                next_material.mass(), next_material.stiffness(), *next_time_dependent_robin,
                theta * time_step, prepared.constrained)
            : linalg::detail::CsrDirichletProjection::combine(
                next_material.mass(), 1.0,
                lhs_storage ? *lhs_storage : next_material.stiffness(), theta * time_step,
                prepared.constrained);
        next.system = std::make_shared<const CsrMatrix>(std::move(projected.system));
        next.reactions = std::move(projected.reactions);
        next.boundary_couplings = std::move(projected.boundary_couplings);
        lhs_storage.reset();
        const double rhs_scale = -(1.0 - theta) * time_step;
        if (next.stream_previous_film) {
            linalg::detail::validate_streamed_csr_nested_sum(
                previous_material.mass(), previous_material.stiffness(),
                *previous_time_dependent_robin, rhs_scale);
        } else if (rhs_storage) {
            next.rhs_with_film = CsrMatrix::linear_combination(
                previous_material.mass(), 1.0, *rhs_storage, rhs_scale);
        } else {
            // Preserve coefficient-validation timing: the original assembled
            // RHS before evaluating per-step prescribed-value callbacks.
            linalg::detail::validate_streamed_csr_combination(
                previous_material.mass(), 1.0, previous_material.stiffness(), rhs_scale);
        }
    }
    if (cache.operator_builds == std::numeric_limits<std::size_t>::max()) {
        throw std::overflow_error("Transient 3D operator-build counter overflowed.");
    }
    // Keep the operator slot empty until all endpoint owners are recorded.
    cache.material_mass.remember(
        {&previous_material.mass(), previous_material.mass_owner()},
        {&next_material.mass(), next_material.mass_owner()});
    cache.material_stiffness.remember(
        {&previous_material.stiffness(), previous_material.stiffness_owner()},
        {&next_material.stiffness(), next_material.stiffness_owner()});
    cache.time_dependent_robin.remember(
        {previous_time_dependent_robin.get(), previous_time_dependent_robin},
        {next_time_dependent_robin.get(), next_time_dependent_robin});
    cache.time_step = time_step;
    cache.scheme = scheme;
    cache.operators = std::move(next);
    ++cache.operator_builds;
}
 
std::vector<double> evaluate_time_dependent_source_load(
    const PreparedTransientHeat3D& prepared,
    double time
) {
    if (!prepared.time_dependent_source) return {};
    if (!std::isfinite(time) || prepared.mesh == nullptr ||
        prepared.element_jacobians.size() != prepared.mesh->elements.size()) {
        throw std::logic_error("Transient 3D time-dependent source preparation is inconsistent.");
    }

    const auto& mesh = *prepared.mesh;
    std::vector<double> load(prepared.initial_state.size(), 0.0);
    auto jacobian_cursor=prepared.element_jacobians.cursor();
    for (std::size_t element = 0; element < mesh.elements.size(); ++element) {
        const auto& cell = mesh.elements[element];
        const double jacobian = jacobian_cursor.next();
        const auto accumulate = [&](const SimplexQuadraturePoint<4>& quadrature) {
            const auto point = simplex_point(mesh, cell, quadrature.shape);
            const double source = prepared.time_dependent_source(
                point.x, point.y, point.z, time);
            if (!std::isfinite(source)) {
                throw std::invalid_argument("Transient 3D time-dependent source must be finite.");
            }
            const double weight = jacobian * quadrature.weight;
            for (std::size_t i = 0; i < 4; ++i) {
                const double contribution = source * quadrature.shape[i] * weight;
                if (!std::isfinite(contribution)) {
                    throw std::overflow_error("Transient 3D time-dependent source load overflowed.");
                }
                load[cell[i]] += contribution;
                if (!std::isfinite(load[cell[i]])) {
                    throw std::overflow_error("Transient 3D time-dependent source accumulation overflowed.");
                }
            }
        };
        if (prepared.cubic_source_quadrature) {
            for (const auto& quadrature : tetrahedron_degree_three_quadrature) accumulate(quadrature);
        } else {
            for (const auto& quadrature : tetrahedron_degree_two_quadrature) accumulate(quadrature);
        }
    }
    return load;
}


std::vector<double> evaluate_time_dependent_neumann_load(
    const PreparedTransientHeat3D& prepared,
    double time
) {
    if (prepared.time_dependent_neumann_faces.empty()) return {};
    if (!std::isfinite(time) || prepared.mesh == nullptr) {
        throw std::logic_error(
            "Transient 3D time-dependent Neumann preparation is inconsistent.");
    }

    const auto& mesh = *prepared.mesh;
    std::vector<double> load(prepared.initial_state.size(), 0.0);
    for (const auto& boundary : prepared.time_dependent_neumann_faces) {
        for (const auto& quadrature : triangle_face_degree_two_quadrature) {
            const auto point = simplex_point(mesh, boundary.face, quadrature.shape);
            const double flux = boundary.outward_flux(
                point.x, point.y, point.z, time);
            if (!std::isfinite(flux)) {
                throw std::invalid_argument(
                    "Transient 3D time-dependent Neumann flux must be finite.");
            }
            for (std::size_t i = 0; i < 3; ++i) {
                const double contribution =
                    -flux * quadrature.shape[i] * boundary.area_scale *
                    quadrature.weight;
                if (!std::isfinite(contribution)) {
                    throw std::overflow_error(
                        "Transient 3D time-dependent Neumann load overflowed.");
                }
                load[boundary.face[i]] += contribution;
                if (!std::isfinite(load[boundary.face[i]])) {
                    throw std::overflow_error(
                        "Transient 3D time-dependent Neumann accumulation overflowed.");
                }
            }
        }
    }
    return load;
}

struct TimeDependentRobinEvaluation3D {
    CsrEndpointSnapshot::Owner matrix;
    std::vector<double> ambient_load;
};

TimeDependentRobinEvaluation3D evaluate_time_dependent_robin(
    const PreparedTransientHeat3D& prepared,
    double time
) {
    if (!std::isfinite(time) || prepared.mesh == nullptr ||
        prepared.time_dependent_robin_faces.empty()) {
        throw std::logic_error(
            "Transient 3D time-dependent Robin preparation is inconsistent.");
    }

    const auto& mesh = *prepared.mesh;
    const std::size_t n = prepared.initial_state.size();
    std::vector<Triplet> entries;
    if (prepared.time_dependent_robin_faces.size() >
        entries.max_size() / 27U) {
        throw std::length_error(
            "Transient 3D time-dependent Robin matrix exceeds storage limits.");
    }
    entries.reserve(prepared.time_dependent_robin_faces.size() * 27U);
    std::vector<double> ambient_load(n, 0.0);

    for (const auto& boundary : prepared.time_dependent_robin_faces) {
        for (const auto& quadrature : triangle_face_degree_two_quadrature) {
            const auto point = simplex_point(mesh, boundary.face, quadrature.shape);
            const double transfer = boundary.transfer_coefficient(
                point.x, point.y, point.z, time);
            const double ambient = boundary.ambient_value(
                point.x, point.y, point.z, time);
            if (!std::isfinite(transfer) || transfer < 0.0 ||
                !std::isfinite(ambient)) {
                throw std::invalid_argument(
                    "Transient 3D time-dependent Robin data must be finite with h >= 0.");
            }
            const double weight = boundary.area_scale * quadrature.weight;
            const double ambient_transfer = transfer * ambient;
            if (!std::isfinite(weight) || !std::isfinite(ambient_transfer)) {
                throw std::overflow_error(
                    "Transient 3D time-dependent Robin quadrature overflowed.");
            }
            for (std::size_t i = 0; i < 3; ++i) {
                const auto row = boundary.face[i];
                const double load_contribution =
                    ambient_transfer * quadrature.shape[i] * weight;
                if (!std::isfinite(load_contribution)) {
                    throw std::overflow_error(
                        "Transient 3D time-dependent Robin load overflowed.");
                }
                ambient_load[row] += load_contribution;
                if (!std::isfinite(ambient_load[row])) {
                    throw std::overflow_error(
                        "Transient 3D time-dependent Robin load accumulation overflowed.");
                }
                for (std::size_t j = 0; j < 3; ++j) {
                    const double value =
                        transfer * quadrature.shape[i] * quadrature.shape[j] * weight;
                    if (!std::isfinite(value)) {
                        throw std::overflow_error(
                            "Transient 3D time-dependent Robin matrix overflowed.");
                    }
                    entries.push_back({row, boundary.face[j], value});
                }
            }
        }
    }

    return {
        std::make_shared<const CsrMatrix>(CsrMatrix::from_triplets(n, n, entries)),
        std::move(ambient_load)
    };
}

TransientHeat3DMaterialState evaluate_time_dependent_materials(
    const PreparedTransientHeat3D& prepared,
    double time
) {
    if (!std::isfinite(time) || prepared.mesh == nullptr) {
        throw std::logic_error(
            "Transient 3D time-dependent material preparation is inconsistent.");
    }

    TransientHeat3DMaterialState state{&prepared, {}, {}, {}};
    const bool dynamic_capacity =
        static_cast<bool>(prepared.time_dependent_volumetric_capacity);
    const bool dynamic_conductivity =
        static_cast<bool>(prepared.time_dependent_diffusivity) ||
        static_cast<bool>(prepared.time_dependent_diffusivity_tensor);
    if (!dynamic_capacity && !dynamic_conductivity) {
        return state;
    }

    SpatialScalarField3D scalar_field;
    SymmetricTensorField3D tensor_field;
    if (prepared.time_dependent_diffusivity) {
        const auto field = prepared.time_dependent_diffusivity;
        scalar_field = [field, time](double x, double y, double z) {
            return field(x, y, z, time);
        };
    }
    if (prepared.time_dependent_diffusivity_tensor) {
        const auto field = prepared.time_dependent_diffusivity_tensor;
        tensor_field = [field, time](double x, double y, double z) {
            return field(x, y, z, time);
        };
    }
    std::optional<ConductivityField3D> conductivity;
    if (dynamic_conductivity) {
        conductivity.emplace(ConductivityField3D{scalar_field, tensor_field});
        conductivity->validate();
    }

    const auto& mesh = *prepared.mesh;
    const std::size_t n = prepared.initial_state.size();
    std::optional<linalg::detail::StreamingCsrBuilder> mass_builder, stiffness_builder;
    if (dynamic_capacity) mass_builder.emplace(n, n, true);
    if (dynamic_conductivity) stiffness_builder.emplace(n, n, true);

    for (std::size_t element = 0; element < mesh.elements.size(); ++element) {
        const auto& cell = mesh.elements[element];
        const auto basis = evaluate_tetrahedron_p1_physical_gradients_3d(mesh, element);
        std::array<std::array<double, 4>, 4> local_mass{};
        P1Matrix3D local_stiffness{};
        if (conductivity) {
            local_stiffness = integrate_p1_volume_3d(
                mesh, cell, basis, *conductivity,
                [&](const Point3D& point, const auto& shape, double weight) {
                    if (dynamic_capacity && !prepared.cubic_capacity_quadrature) {
                        const double capacity = positive(
                            prepared.time_dependent_volumetric_capacity(
                                point.x, point.y, point.z, time),
                            "Time-dependent volumetric heat capacity");
                        for (std::size_t i = 0; i < 4; ++i) {
                            for (std::size_t j = 0; j < 4; ++j) {
                                local_mass[i][j] += capacity * shape[i] * shape[j] * weight;
                            }
                        }
                    }
                });
        }
        if (dynamic_capacity && (!conductivity || prepared.cubic_capacity_quadrature)) {
            const double jacobian = std::abs(basis.signed_jacobian_determinant);
            if (!std::isfinite(jacobian) || !(jacobian > 0.0)) {
                throw std::overflow_error(
                    "Transient 3D material element volume is not representable.");
            }
            const auto accumulate = [&](const auto& quadrature) {
                const auto point = simplex_point(mesh, cell, quadrature.shape);
                const double capacity = positive(
                    prepared.time_dependent_volumetric_capacity(
                        point.x, point.y, point.z, time),
                    "Time-dependent volumetric heat capacity");
                const double weight = jacobian * quadrature.weight;
                for (std::size_t i = 0; i < 4; ++i) {
                    for (std::size_t j = 0; j < 4; ++j) {
                        local_mass[i][j] +=
                            capacity * quadrature.shape[i] * quadrature.shape[j] * weight;
                    }
                }
            };
            if (prepared.cubic_capacity_quadrature) {
                for (const auto& quadrature : tetrahedron_degree_three_quadrature) accumulate(quadrature);
            } else {
                for (const auto& quadrature : tetrahedron_degree_two_quadrature) accumulate(quadrature);
            }
        }
        if (dynamic_capacity) {
            for (std::size_t i = 0; i < 4; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    local_mass[j][i] = local_mass[i][j];
                }
            }
        }
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 4; ++j) {
                if (dynamic_capacity) {
                    if (!std::isfinite(local_mass[i][j])) {
                        throw std::overflow_error(
                            "Transient 3D time-dependent mass matrix overflowed.");
                    }
                    mass_builder->add(cell[i], cell[j], local_mass[i][j]);
                }
                if (dynamic_conductivity) {
                    if (!std::isfinite(local_stiffness[i][j])) {
                        throw std::overflow_error(
                            "Transient 3D time-dependent stiffness matrix overflowed.");
                    }
                    stiffness_builder->add(cell[i], cell[j], local_stiffness[i][j]);
                }
            }
        }
    }

    if (dynamic_capacity) {
        state.dynamic_mass = std::make_shared<const CsrMatrix>(std::move(*mass_builder).finish());
        state.dynamic_capacity_weights = state.mass().multiply(
            std::vector<double>(n, 1.0));
    }
    if (dynamic_conductivity) {
        state.dynamic_stiffness = std::make_shared<const CsrMatrix>(std::move(*stiffness_builder).finish());
    }
    return state;
}

} // namespace

static TransientHeat3DResult solve_prepared_transient_heat_3d_impl(
    const PreparedTransientHeat3D& prepared,
    const TransientHeat3DOptions& options,
    std::vector<double> state,
    TransientHeat3DStepCache& cache,
    std::optional<double> max_abs_balance_joules
) {
    validate_time_grid(options);
    const std::size_t n = prepared.initial_state.size();
    if (state.size() != n) {
        throw std::invalid_argument("Transient 3D initial temperature length mismatch.");
    }
    for (const double value : state) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Transient 3D initial temperatures must be finite.");
        }
    }
    const auto initial_prescribed =
        evaluate_prescribed_values(prepared, options.start_time);
    for (std::size_t node = 0; node < n; ++node) {
        if (initial_prescribed[node]) {
            state[node] = *initial_prescribed[node];
        }
    }

    const double dt = options.time_step;
    const double theta =
        options.scheme == TransientHeat3DScheme::BackwardEuler ? 1.0 : 0.5;
    auto previous_material =
        evaluate_time_dependent_materials(prepared, options.start_time);
    std::vector<double> previous_time_source;
    if (prepared.time_dependent_source && theta < 1.0) {
        previous_time_source = evaluate_time_dependent_source_load(
            prepared, options.start_time);
    }
    std::vector<double> previous_time_neumann;
    if (!prepared.time_dependent_neumann_faces.empty() && theta < 1.0) {
        previous_time_neumann = evaluate_time_dependent_neumann_load(
            prepared, options.start_time);
    }
    std::optional<TimeDependentRobinEvaluation3D> previous_time_robin;
    if (!prepared.time_dependent_robin_faces.empty() && theta < 1.0) {
        previous_time_robin = evaluate_time_dependent_robin(
            prepared, options.start_time);
    }

    TransientHeat3DResult result;
    result.final_time = options.start_time +
        dt * static_cast<double>(options.steps);
    result.linear_solvers.reserve(options.steps);
    result.diagnostics.reserve(options.steps);

    // Publish the constraint-projected initial field as frame zero.
    if (options.on_step) {
        options.on_step(0U, options.start_time, state);
    }

    const bool profile = static_cast<bool>(options.on_step_timings);
    using Clock = std::chrono::steady_clock;
    for (std::size_t step = 1; step <= options.steps; ++step) {
        TransientHeatStepTimings3D timings;
        auto last = profile ? Clock::now() : Clock::time_point{};
        const auto mark = [&](double& stage) {
            if (!profile) return;
            const auto now = Clock::now();
            stage = std::chrono::duration<double>(now - last).count();
            last = now;
        };
        const auto known_operator_miss = [&] {
            // A known miss must not pin a third material generation. Skip
            // full comparisons for coalesced keys; the final exact check
            // still handles those, including previously static endpoints.
            return cache.operators &&
                (cache.time_step != dt || cache.scheme != options.scheme ||
                 (cache.material_mass.has_distinct_pair() &&
                  !cache.material_mass.matches_previous(&previous_material.mass())) ||
                 (cache.material_stiffness.has_distinct_pair() &&
                  !cache.material_stiffness.matches_previous(&previous_material.stiffness())) ||
                 (cache.time_dependent_robin.has_distinct_pair() &&
                  !cache.time_dependent_robin.matches_previous(
                      previous_time_robin ? previous_time_robin->matrix.get() : nullptr)));
        };
        if (options.release_obsolete_ic0_early && known_operator_miss()) {
            cache.discard_operator_slot();
            cache.cached_cg.release_cached_factor();
        }
        const double step_time = options.start_time + dt * static_cast<double>(step);
        auto next_time_source = prepared.time_dependent_source
            ? evaluate_time_dependent_source_load(prepared, step_time)
            : std::vector<double>{};
        auto next_time_neumann =
            !prepared.time_dependent_neumann_faces.empty()
                ? evaluate_time_dependent_neumann_load(prepared, step_time)
                : std::vector<double>{};
        std::optional<TimeDependentRobinEvaluation3D> next_time_robin;
        if (!prepared.time_dependent_robin_faces.empty()) {
            next_time_robin = evaluate_time_dependent_robin(prepared, step_time);
        }
        mark(timings.endpoint_loads_seconds);
        if (!options.release_obsolete_ic0_early && known_operator_miss())
            cache.discard_operator_slot();
        auto next_material =
            evaluate_time_dependent_materials(prepared, step_time);
        mark(timings.material_seconds);
        prepare_step_operators(
            prepared, dt, options.scheme, previous_material, next_material, cache,
            previous_time_robin ? previous_time_robin->matrix : CsrEndpointSnapshot::Owner{},
            next_time_robin ? next_time_robin->matrix : CsrEndpointSnapshot::Owner{},
            options.release_obsolete_ic0_early);
        const auto& operators = *cache.operators;
        mark(timings.operator_seconds);

        const bool has_neumann = !prepared.time_dependent_neumann_faces.empty();
        const bool has_robin = !prepared.time_dependent_robin_faces.empty();
        const bool has_source = static_cast<bool>(prepared.time_dependent_source);
        const long double weighted_neumann_sum = has_neumann
            ? validate_and_sum_weighted_load(theta, next_time_neumann, previous_time_neumann,
                "Transient 3D weighted Neumann load overflowed.")
            : 0.0L;
        const std::vector<double> empty_load;
        const auto& previous_robin_load = previous_time_robin
            ? previous_time_robin->ambient_load : empty_load;
        long double weighted_robin_sum = 0.0L;
        if (has_robin) {
            if (!next_time_robin || (theta < 1.0 && !previous_time_robin)) {
                throw std::logic_error(
                    "Transient 3D time-dependent Robin endpoint data are incomplete.");
            }
            weighted_robin_sum = validate_and_sum_weighted_load(
                theta, next_time_robin->ambient_load, previous_robin_load,
                "Transient 3D weighted Robin load overflowed.");
        }

        const auto current_prescribed =
            evaluate_prescribed_values(prepared, step_time);

        const long double weighted_source_sum = has_source
            ? validate_and_sum_weighted_load(theta, next_time_source, previous_time_source,
                "Transient 3D weighted source load overflowed.")
            : 0.0L;
        // Only prescribed rows contribute to discrete reaction work. Save
        // their unmodified RHS entries in ascending row order.
        std::vector<double> physical_dirichlet_rhs;
        physical_dirichlet_rhs.reserve(static_cast<std::size_t>(std::count_if(
            current_prescribed.begin(), current_prescribed.end(),
            [](const auto& fixed) { return fixed.has_value(); })));
        auto solved = [&] {
            const double rhs_scale = -(1.0 - theta) * dt;
            auto rhs = [&] {
                if (operators.stream_previous_film) {
                    return linalg::detail::multiply_streamed_csr_nested_sum(
                        previous_material.mass(), previous_material.stiffness(),
                        *previous_time_robin->matrix, rhs_scale, state);
                }
                if (operators.rhs_with_film) return operators.rhs_with_film->multiply(state);
                return linalg::detail::multiply_streamed_csr_combination(
                    previous_material.mass(), 1.0, previous_material.stiffness(), rhs_scale, state);
            }();
            for (std::size_t i = 0; i < n; ++i) {
                const double load = (prepared.total_load.empty() ? 0.0 : prepared.total_load[i]) +
                    (has_source ? weighted_endpoint_load(i, theta, next_time_source, previous_time_source) : 0.0) +
                    (has_neumann ? weighted_endpoint_load(i, theta, next_time_neumann, previous_time_neumann) : 0.0) +
                    (has_robin ? weighted_endpoint_load(i, theta, next_time_robin->ambient_load, previous_robin_load) : 0.0);
                rhs[i] += dt * load;
                if (!std::isfinite(rhs[i])) {
                    throw std::overflow_error("Transient 3D RHS overflowed.");
                }
                if (current_prescribed[i]) {
                    physical_dirichlet_rhs.push_back(rhs[i]);
                }
            }
            {
                std::vector<double> boundary_shift(n, 0.0);
                for (const auto& edge : operators.boundary_couplings) {
                    if (!current_prescribed[edge.column]) {
                        throw std::logic_error(
                            "Transient 3D constrained DOF has no prescribed value.");
                    }
                    boundary_shift[edge.row] -=
                        edge.value * *current_prescribed[edge.column];
                    if (!std::isfinite(boundary_shift[edge.row])) {
                        throw std::overflow_error(
                            "Transient 3D boundary shift overflowed.");
                    }
                }

                for (std::size_t i = 0; i < n; ++i) {
                    rhs[i] += boundary_shift[i];
                    if (current_prescribed[i]) {
                        rhs[i] = *current_prescribed[i];
                    }
                    if (!std::isfinite(rhs[i])) {
                        throw std::overflow_error("Transient 3D boundary RHS overflowed.");
                    }
                }
            }

            {
                // Solve for the small increment rather than the large absolute
                // temperature. Defect correction avoids loss of relative precision
                // when the absolute temperature is much larger than its increment.
                const auto current_product = operators.system->multiply(state);
                for (std::size_t i = 0; i < n; ++i) {
                    rhs[i] -= current_product[i];
                    if (!std::isfinite(rhs[i])) {
                        throw std::overflow_error("Transient 3D correction load overflowed.");
                    }
                }
            }
            mark(timings.rhs_seconds);
            auto linear = cache.cached_cg.solve(operators.system, rhs, options.solver_options,
                                                {}, profile ? &timings.cg : nullptr);
            mark(timings.linear_solve_seconds);
            return linear;
        }();
        if (!solved.converged) {
            throw std::runtime_error(
                "Transient 3D step " + std::to_string(step) +
                " failed: " + solved.message);
        }

        std::vector<double> next(n);
        for (std::size_t i = 0; i < n; ++i) {
            next[i] = state[i] + solved.solution[i];
            if (current_prescribed[i]) {
                next[i] = *current_prescribed[i];
            }
            if (!std::isfinite(next[i])) {
                throw std::overflow_error(
                    "Transient 3D corrected temperature overflowed.");
            }
        }
        if (options.retain_step_solutions) {
            solved.solution = next;
        } else {
            std::vector<double>{}.swap(solved.solution);
        }

        const auto previous_robin = prepared.robin->multiply(state);
        const auto next_robin = prepared.robin->multiply(next);
        const auto previous_time_robin_product = previous_time_robin
            ? previous_time_robin->matrix->multiply(state)
            : std::vector<double>{};
        const auto next_time_robin_product = next_time_robin
            ? next_time_robin->matrix->multiply(next)
            : std::vector<double>{};

        TransientHeatStepDiagnostics3D diagnostic;
        diagnostic.time = step_time;
        if (!std::isfinite(diagnostic.time)) {
            throw std::overflow_error("Transient 3D time overflowed.");
        }
        diagnostic.heat_content = dot(next_material.capacity_weights(), next);
        diagnostic.source_energy = dt * (
            checked_energy_sum(prepared.volume_load_total) + checked_energy_sum(weighted_source_sum));
        if (!std::isfinite(diagnostic.source_energy)) {
            throw std::overflow_error("Transient 3D source energy overflowed.");
        }
        diagnostic.neumann_energy = dt * (
            checked_energy_sum(prepared.neumann_load_total) + checked_energy_sum(weighted_neumann_sum));
        diagnostic.robin_energy = dt * (
            checked_energy_sum(prepared.ambient_load_total) + checked_energy_sum(weighted_robin_sum) -
            theta * (sum(next_robin) + sum(next_time_robin_product)) -
            (1.0 - theta) *
                (sum(previous_robin) + sum(previous_time_robin_product)));
        std::size_t prescribed_row = 0;
        for (std::size_t row = 0; row < n; ++row) {
            if (current_prescribed[row]) {
                diagnostic.dirichlet_energy +=
                    operators.reactions.multiply_row(prescribed_row, next) -
                    physical_dirichlet_rhs[prescribed_row];
                ++prescribed_row;
            }
        }
        diagnostic.balance_residual =
            diagnostic.heat_content - dot(previous_material.capacity_weights(), state) -
            diagnostic.source_energy - diagnostic.neumann_energy -
            diagnostic.robin_energy - diagnostic.dirichlet_energy;
        if (!std::isfinite(diagnostic.source_energy) ||
            !std::isfinite(diagnostic.neumann_energy) ||
            !std::isfinite(diagnostic.robin_energy) ||
            !std::isfinite(diagnostic.dirichlet_energy) ||
            !std::isfinite(diagnostic.balance_residual)) {
            throw std::overflow_error("Transient 3D energy diagnostic overflowed.");
        }
        if (max_abs_balance_joules &&
            std::abs(diagnostic.balance_residual) > *max_abs_balance_joules) {
            throw TransientHeat3DBalanceLimitExceeded(
                step, diagnostic.time, diagnostic.balance_residual, *max_abs_balance_joules);
        }

        mark(timings.diagnostics_seconds);
        if (profile) {
            options.on_step_timings(step, timings);
        }
        if (options.on_accepted_step) {
            options.on_accepted_step(step, next, diagnostic, solved);
        }
        if (theta < 1.0 && prepared.time_dependent_source) {
            previous_time_source = std::move(next_time_source);
        }
        if (theta < 1.0 && !prepared.time_dependent_neumann_faces.empty()) {
            previous_time_neumann = std::move(next_time_neumann);
        }
        if (theta < 1.0 && next_time_robin) {
            previous_time_robin = std::move(next_time_robin);
        }
        previous_material = std::move(next_material);
        state = std::move(next);
        result.diagnostics.push_back(diagnostic);
        result.linear_solvers.push_back(std::move(solved));
        if (options.on_step) {
            options.on_step(step, diagnostic.time, state);
        }
    }

    result.temperature = std::move(state);
    return result;
}

TransientHeat3DResult solve_prepared_transient_heat_3d(
    const PreparedTransientHeat3D& prepared,
    const TransientHeat3DOptions& options,
    std::vector<double> state,
    TransientHeat3DStepCache& cache
) {
    return solve_prepared_transient_heat_3d_impl(
        prepared, options, std::move(state), cache, std::nullopt);
}

TransientHeat3DResult solve_frozen_transient_heat_3d(
    const TransientHeat3DProblem& problem,const TransientHeat3DOptions& options,
    const SampledCapacity3D& sampled_capacity,const std::optional<double>& balance_limit,
    TransientHeatPreparationTimings3D* timings,
    const AffineCapacity3D& affine_capacity
) {
    if (balance_limit && (!std::isfinite(*balance_limit) || *balance_limit<0.)) {
        throw std::invalid_argument(sampled_capacity
            ? "Invalid sampled thermal capacity solver controls."
            : "Transient 3D energy balance limit must be finite and nonnegative.");
    }
    validate_time_grid(options);
    const auto prepared=prepare_transient_heat_3d(problem,options.start_time,sampled_capacity,timings,affine_capacity);
    TransientHeat3DStepCache cache;
    return solve_prepared_transient_heat_3d_impl(
        prepared,options,prepared.initial_state,cache,balance_limit);
}

} // namespace detail

TransientHeat3DBalanceLimitExceeded::TransientHeat3DBalanceLimitExceeded(
    std::size_t step, double time, double residual_joules, double limit_joules
) : std::runtime_error("Transient 3D step " + std::to_string(step) +
                       " exceeded the discrete energy balance limit."),
    step_(step), time_(time), residual_joules_(residual_joules), limit_joules_(limit_joules) {}

TransientHeat3DResult solve_transient_heat_3d(
    const TransientHeat3DProblem& problem,
    const TransientHeat3DOptions& options
) {
    detail::validate_time_grid(options);
    const auto prepared = detail::prepare_transient_heat_3d(problem, options.start_time);
    detail::TransientHeat3DStepCache cache;
    return detail::solve_prepared_transient_heat_3d(
        prepared, options, prepared.initial_state, cache);
}

TransientHeat3DResult solve_transient_heat_3d_with_balance_limit(
    const TransientHeat3DProblem& problem,
    double max_abs_balance_joules,
    const TransientHeat3DOptions& options
) {
    if (!std::isfinite(max_abs_balance_joules) || max_abs_balance_joules < 0.0) {
        throw std::invalid_argument("Transient 3D energy balance limit must be finite and nonnegative.");
    }
    detail::validate_time_grid(options);
    const auto prepared = detail::prepare_transient_heat_3d(problem, options.start_time);
    detail::TransientHeat3DStepCache cache;
    return detail::solve_prepared_transient_heat_3d_impl(
        prepared, options, prepared.initial_state, cache, max_abs_balance_joules);
}

} // namespace toxal::fem
