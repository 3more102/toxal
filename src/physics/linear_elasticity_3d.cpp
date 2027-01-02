#include "toxal/physics/linear_elasticity_3d.hpp"

#include "toxal/fem/tetrahedron_h1.hpp"
#include "../linalg/streaming_csr_builder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::physics {
namespace {

struct ElasticModuli {
    double bulk{};
    double mu{};
};

[[nodiscard]] double narrow_checked(long double value,const char* error){
    if(!std::isfinite(value)||std::abs(value)>std::numeric_limits<double>::max())
        throw std::overflow_error(error);
    return static_cast<double>(value);
}

[[nodiscard]] ElasticModuli elastic_moduli(const IsotropicElasticMaterial3D& material) {
    const long double e=material.young_modulus;
    const long double nu=material.poisson_ratio;
    if(!std::isfinite(e)||!(e>0.L)||!std::isfinite(nu)||!(nu>-1.L&&nu<.5L))
        throw std::invalid_argument(
            "3D isotropic elasticity requires finite E > 0 and -1 < nu < 0.5.");
    // K is not lambda + 2*mu/3: near nu=-1 those large opposite
    // terms lose the finite volumetric modulus to cancellation.
    const double mu=narrow_checked(e/(2.L*(1.L+nu)),
                                  "3D elasticity shear modulus is not representable.");
    const double bulk=narrow_checked(e/(3.L*(1.L-2.L*nu)),
                                    "3D elasticity bulk modulus is not representable.");
    if(!(mu>0.)||!(bulk>0.))
        throw std::overflow_error("3D elasticity positive bulk/shear moduli are not representable.");
    return {bulk,mu};
}

[[nodiscard]] bool finite(const ElasticVector3D& x) {
    return std::all_of(x.begin(), x.end(),
                       [](double value) { return std::isfinite(value); });
}

[[nodiscard]] std::size_t find_root(
    std::vector<std::size_t>& parents, std::size_t node
) {
    while (parents[node] != node) {
        parents[node] = parents[parents[node]];
        node = parents[node];
    }
    return node;
}

[[nodiscard]] double vector_norm(const ElasticVector3D& a) {
    return std::hypot(a[0], a[1], a[2]);
}

[[nodiscard]] ElasticVector3D between(
    const fem::Point3D& a, const fem::Point3D& b
) {
    return {b.x - a.x, b.y - a.y, b.z - a.z};
}

[[nodiscard]] ElasticVector3D cross(
    const ElasticVector3D& a, const ElasticVector3D& b
) {
    return {
        a[1]*b[2] - a[2]*b[1],
        a[2]*b[0] - a[0]*b[2],
        a[0]*b[1] - a[1]*b[0]
    };
}

[[nodiscard]] fem::BoundaryFace3D sorted_face(fem::BoundaryFace3D face) {
    std::sort(face.begin(), face.end());
    return face;
}

// Rank of the Cartesian restrictions on u(p)=t+omega cross (p-origin).
// Normalize the geometry before checking the 6-column row space. Reorthogonalize
// twice and reject numerically dependent restraints rather than trusting CG
// to identify rigid motions from a particular load vector.
bool restrains_rigid_motion(const fem::TetrahedralMesh3D& mesh,
    const std::vector<const DisplacementConstraint3D*>& constraints) {
    const auto& origin = mesh.nodes[constraints.front()->node];
    double scale = 0.;
    for (const auto* c : constraints) {
        const auto delta = between(origin, mesh.nodes[c->node]);
        if (!finite(delta)) return false;
        for (const double value : delta) scale = std::max(scale, std::abs(value));
    }
    if (!(scale > 0.)) return false;

    std::array<std::array<double,6>,6> orthogonal{};
    std::size_t rank = 0;
    for (const auto* c : constraints) {
        const auto delta = between(origin, mesh.nodes[c->node]);
        const double x = delta[0]/scale, y = delta[1]/scale, z = delta[2]/scale;
        const std::array<std::array<double,6>,3> rows{{
            {1.,0.,0.,0.,z,-y},{0.,1.,0.,-z,0.,x},{0.,0.,1.,y,-x,0.}}};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (!c->active[axis]) continue;
            auto v = rows[axis];
            for (int pass = 0; pass < 2; ++pass) {
                for (std::size_t r = 0; r < rank; ++r) {
                    double projection = 0.;
                    for (std::size_t j = 0; j < v.size(); ++j) projection += v[j]*orthogonal[r][j];
                    for (std::size_t j = 0; j < v.size(); ++j) v[j] -= projection*orthogonal[r][j];
                }
            }
            double length2 = 0.;
            for (const auto value : v) length2 += value*value;
            const double length = std::sqrt(length2);
            if (length <= 128.*std::numeric_limits<double>::epsilon()) continue;
            for (std::size_t j = 0; j < v.size(); ++j) orthogonal[rank][j] = v[j]/length;
            if (++rank == 6) return true;
        }
    }
    return false;
}

// Full-vector vertex constraints remove all six rigid motions if, and only
// if, the anchored points contain a noncollinear triple on each component.
void require_rigid_mode_anchors(
    const fem::TetrahedralMesh3D& mesh,
    std::span<const DisplacementConstraint3D> constraints
) {
    std::vector<std::size_t> parents(mesh.nodes.size());
    for (std::size_t i = 0; i < parents.size(); ++i) parents[i] = i;
    for (const auto& cell : mesh.elements) {
        const auto first = find_root(parents, cell[0]);
        for (std::size_t i = 1; i < cell.size(); ++i) {
            const auto other = find_root(parents, cell[i]);
            if (first != other) parents[other] = first;
        }
    }
    std::map<std::size_t, std::vector<const DisplacementConstraint3D*>> fixed_by_component;
    for (const auto& constraint : constraints) {
        fixed_by_component[find_root(parents, constraint.node)].push_back(&constraint);
    }
    std::set<std::size_t> components;
    for (std::size_t i = 0; i < mesh.nodes.size(); ++i) {
        components.insert(find_root(parents, i));
    }
    for (const auto component : components) {
        const auto found = fixed_by_component.find(component);
        if (found != fixed_by_component.end() &&
            std::any_of(found->second.begin(), found->second.end(), [](const auto* c) {
                return !std::all_of(c->active.begin(), c->active.end(), [](bool active) { return active; });
            })) {
            if (!restrains_rigid_motion(mesh, found->second)) {
                throw std::invalid_argument(
                    "Partial 3D elastic displacement constraints leave a rigid body mode.");
            }
            continue;
        }
        if (found == fixed_by_component.end() || found->second.size() < 3) {
            throw std::invalid_argument(
                "Each 3D elastic component needs three noncollinear fully fixed vertices.");
        }
        const auto& nodes = found->second;
        const auto& first = mesh.nodes[nodes.front()->node];
        ElasticVector3D direction{};
        double longest = 0.0;
        for (const auto* c : nodes) {
            const auto trial = between(first, mesh.nodes[c->node]);
            const double length = vector_norm(trial);
            if (length > longest) {
                longest = length;
                direction = trial;
            }
        }
        if (!(longest > 0.0) || !std::isfinite(longest)) {
            throw std::invalid_argument("Degenerate 3D elastic displacement anchors.");
        }
        // Compare the dimensionless sine of the angle. The unscaled
        // squared cross product has length^4 units and can underflow or
        // overflow even when an admissible tetrahedron's volume is finite.
        for (double& value : direction) value /= longest;
        bool independent = false;
        for (const auto* c : nodes) {
            auto trial = between(first, mesh.nodes[c->node]);
            const double trial_norm = vector_norm(trial);
            if (!(trial_norm > 0.0) || !std::isfinite(trial_norm)) continue;
            for (double& value : trial) value /= trial_norm;
            const double sine = vector_norm(cross(direction, trial));
            if (std::isfinite(sine) && sine > 1.0e-12) {
                independent = true;
                break;
            }
        }
        if (!independent) {
            throw std::invalid_argument(
                "Collinear 3D elastic displacement anchors leave a rigid rotation.");
        }
    }
}

[[nodiscard]] ElasticTensor6 strain_from_gradient(
    const std::array<ElasticVector3D, 3>& grad
) {
    return {
        grad[0][0], grad[1][1], grad[2][2],
        0.5 * (grad[0][1] + grad[1][0]),
        0.5 * (grad[1][2] + grad[2][1]),
        0.5 * (grad[0][2] + grad[2][0])
    };
}

struct ConstitutiveResponse {
    ElasticTensor6 stress{};
    long double work{};
};

[[nodiscard]] ConstitutiveResponse stress_from_strain(
    const ElasticTensor6& eps,const ElasticModuli& mat
){
    const long double x=eps[0],y=eps[1],z=eps[2];
    const long double trace=x+y+z;
    // Pairwise differences give exactly zero deviatoric strain for
    // equal normal components, unlike eps_i - trace/3 rounded separately.
    const std::array<long double,3> dev{
        ((x-y)+(x-z))/3.L,((y-x)+(y-z))/3.L,((z-x)+(z-y))/3.L};
    const long double pressure=static_cast<long double>(mat.bulk)*trace;
    const long double twice_mu=2.L*mat.mu;
    ConstitutiveResponse response;
    long double dev_squared=0.L;
    for(std::size_t i=0;i<3;++i){
        response.stress[i]=narrow_checked(pressure+twice_mu*dev[i],
                                         "Non-finite 3D thermoelastic stress.");
        dev_squared+=dev[i]*dev[i];
    }
    for(std::size_t i=3;i<6;++i){
        const long double shear=eps[i];
        response.stress[i]=narrow_checked(twice_mu*shear,
                                         "Non-finite 3D thermoelastic stress.");
        dev_squared+=2.L*shear*shear;
    }
    // Nonnegative constitutive work K*tr(eps)^2 + 2*mu*dev(eps):dev(eps).
    // Avoid cancellation between large signed normal stress-work terms.
    response.work=static_cast<long double>(mat.bulk)*trace*trace+twice_mu*dev_squared;
    if(!std::isfinite(response.work))
        throw std::overflow_error("Non-finite 3D elastic constitutive work.");
    return response;
}

} // namespace

LinearElasticity3DResult solve_linear_elasticity_3d(
    const LinearElasticity3DProblem& problem,
    const linalg::SolverOptions& solver_options
) {
    problem.mesh.validate();
    const auto node_count = problem.mesh.nodes.size();
    const auto cell_count = problem.mesh.elements.size();
    if (node_count > std::numeric_limits<std::size_t>::max() / 3U) {
        throw std::length_error("3D elasticity DOF count overflows.");
    }
    if (problem.cell_materials.size() != cell_count ||
        (!problem.cell_body_force_density.empty() &&
         problem.cell_body_force_density.size() != cell_count)) {
        throw std::invalid_argument(
            "3D elasticity requires one material and optional body force per cell.");
    }
    std::vector<ElasticModuli> materials;
    materials.reserve(cell_count);
    for (const auto& material : problem.cell_materials) {
        materials.push_back(elastic_moduli(material));
    }
    for (const auto& f : problem.cell_body_force_density) {
        if (!finite(f)) {
            throw std::invalid_argument("3D elastic body-force density must be finite.");
        }
    }

    // Thermal expansion is prescribed here; heat conduction is not solved.
    // Either both cellwise inputs are absent or both cover every tetrahedron.
    const auto& expansion = problem.cell_thermal_expansion_per_kelvin;
    const auto& delta_temperature = problem.cell_temperature_change_kelvin;
    if (expansion.empty() != delta_temperature.empty() ||
        (!expansion.empty() &&
         (expansion.size() != cell_count ||
          delta_temperature.size() != cell_count))) {
        throw std::invalid_argument(
            "3D thermal strain requires matching per-cell expansion and temperature arrays.");
    }
    std::vector<double> thermal_eigenstrain(cell_count, 0.0);
    std::vector<double> thermal_pressure(cell_count, 0.0);
    if (!expansion.empty()) {
        for (std::size_t e = 0; e < cell_count; ++e) {
            if (!std::isfinite(expansion[e]) ||
                !std::isfinite(delta_temperature[e])) {
                throw std::invalid_argument(
                    "3D thermal expansion coefficients and temperature changes must be finite.");
            }
            thermal_eigenstrain[e] = expansion[e] * delta_temperature[e];
            thermal_pressure[e] = narrow_checked(
                3.L*materials[e].bulk*thermal_eigenstrain[e],
                "Non-finite 3D thermal eigenstress.");
            if (!std::isfinite(thermal_eigenstrain[e]) ||
                !std::isfinite(thermal_pressure[e])) {
                throw std::overflow_error("Non-finite 3D thermal eigenstrain or stress.");
            }
        }
    }

    std::vector<std::optional<double>> prescribed(3U * node_count);
    std::set<std::size_t> fixed_vertices;
    for (const auto& condition : problem.prescribed_displacements) {
        if (condition.node >= node_count) {
            throw std::out_of_range("3D elastic constraint references a missing vertex.");
        }
        if (!fixed_vertices.insert(condition.node).second || !finite(condition.value)) {
            throw std::invalid_argument(
                "Duplicate 3D elastic vertex constraint or non-finite displacement.");
        }
        if (std::none_of(condition.active.begin(), condition.active.end(), [](bool active) { return active; })) {
            throw std::invalid_argument("A 3D elastic displacement record must constrain at least one axis.");
        }
        for (std::size_t i = 0; i < 3U; ++i) {
            if (condition.active[i]) prescribed[3U * condition.node + i] = condition.value[i];
        }
    }
    require_rigid_mode_anchors(problem.mesh, problem.prescribed_displacements);

    std::set<fem::BoundaryFace3D> exterior;
    for (const auto& face : extract_boundary_faces_3d(problem.mesh)) {
        exterior.insert(sorted_face(face));
    }
    std::set<fem::BoundaryFace3D> assigned_tractions;
    for (const auto& condition : problem.face_tractions) {
        if (!exterior.contains(sorted_face(condition.face)) ||
            !assigned_tractions.insert(sorted_face(condition.face)).second ||
            !finite(condition.traction)) {
            throw std::invalid_argument(
                "3D elastic traction must be finite and assigned once to an exterior face.");
        }
    }

    std::vector<fem::TetrahedronP1PhysicalGradients3D> geometries;
    geometries.reserve(cell_count);
    std::vector<double> rhs(3U * node_count, 0.0);
    std::vector<ElasticVector3D> force_residual;
    if (problem.recover_nodal_force_residual) force_residual.resize(node_count);

    for (std::size_t e = 0; e < cell_count; ++e) {
        const auto& tet = problem.mesh.elements[e];
        geometries.push_back(fem::evaluate_tetrahedron_p1_physical_gradients_3d(problem.mesh, e));
        const auto& geometry = geometries.back();
        const double volume = std::abs(geometry.signed_jacobian_determinant) / 6.0;
        const auto& grad = geometry.gradients;
        const auto force = problem.cell_body_force_density.empty()
            ? ElasticVector3D{} : problem.cell_body_force_density[e];
        for (std::size_t a = 0; a < 4U; ++a) {
            for (std::size_t i = 0; i < 3U; ++i) {
                const auto row = 3U * tet[a] + i;
                const auto body_load = volume * force[i] / 4.0;
                rhs[row] += body_load;
                if (!force_residual.empty()) force_residual[tet[a]][i] -= body_load;
                // C:(alpha*deltaT*I) = 3*K*alpha*deltaT*I.
                // Move this eigenstress to the applied-load side of weak form.
                rhs[row] += volume * thermal_pressure[e] * grad[a][i];
                if (!std::isfinite(rhs[row])) {
                    throw std::overflow_error("Non-finite 3D elastic nodal load.");
                }
            }
        }
    }
    for (const auto& condition : problem.face_tractions) {
        const auto& face = condition.face;
        const auto& p0 = problem.mesh.nodes[face[0]];
        const auto edge1 = between(p0, problem.mesh.nodes[face[1]]);
        const auto edge2 = between(p0, problem.mesh.nodes[face[2]]);
        // hypot avoids squaring a representable cross product into zero
        // or infinity. The mesh itself still enforces its geometric range.
        const double area = 0.5 * vector_norm(cross(edge1, edge2));
        if (!(area > 0.0) || !std::isfinite(area)) {
            throw std::overflow_error("Invalid 3D elastic traction face area.");
        }
        for (const auto node : face) {
            for (std::size_t i = 0; i < 3U; ++i) {
                const auto row = 3U * node + i;
                const auto traction_load = area * condition.traction[i] / 3.0;
                rhs[row] += traction_load;
                if (!force_residual.empty()) force_residual[node][i] -= traction_load;
                if (!std::isfinite(rhs[row])) {
                    throw std::overflow_error("Non-finite 3D elastic traction load.");
                }
            }
        }
    }

    // Assemble only after all physical loads are present. Eliminate each
    // prescribed column in element order, before duplicate reduction, to
    // preserve the original RHS arithmetic for nonzero displacements.
    const auto dof = rhs.size();
    auto assemble = [&] {
        linalg::detail::StreamingCsrBuilder builder(dof, dof, true);
        for (std::size_t e = 0; e < cell_count; ++e) {
            const auto& tet = problem.mesh.elements[e];
            const auto& geometry = geometries[e];
            const double volume = std::abs(geometry.signed_jacobian_determinant) / 6.0;
            const auto& mat = materials[e];
            const auto& grad = geometry.gradients;
            for (std::size_t a = 0; a < 4U; ++a) {
                for (std::size_t i = 0; i < 3U; ++i) {
                    const auto row = 3U * tet[a] + i;
                    // Fully prescribed rows are replaced by identity.
                    // Do not form unused potentially ill-scaled stiffness terms.
                    if(prescribed[row])continue;
                    for (std::size_t b = 0; b < 4U; ++b) {
                        const long double dot = static_cast<long double>(grad[a][0])*grad[b][0] +
                            static_cast<long double>(grad[a][1])*grad[b][1] +
                            static_cast<long double>(grad[a][2])*grad[b][2];
                        for (std::size_t j = 0; j < 3U; ++j) {
                            const auto col = 3U * tet[b] + j;
                            const long double volumetric=static_cast<long double>(grad[a][i])*grad[b][j];
                            const long double deviatoric=static_cast<long double>(grad[a][j])*grad[b][i]
                                +(i==j?dot:0.L)-(2.L/3.L)*volumetric;
                            const double k=narrow_checked(static_cast<long double>(volume)*
                                (static_cast<long double>(mat.bulk)*volumetric+
                                 static_cast<long double>(mat.mu)*deviatoric),
                                "Non-finite 3D elastic stiffness.");
                            if (prescribed[col]) {
                                rhs[row] -= k * *prescribed[col];
                                if (!std::isfinite(rhs[row])) {
                                    throw std::overflow_error("Diffusion Dirichlet RHS correction overflowed.");
                                }
                            } else if (k != 0.0) {
                                builder.add(row, col, k);
                            }
                        }
                    }
                }
            }
        }
        for (std::size_t row = 0; row < dof; ++row) {
            if (prescribed[row]) builder.add(row, row, 1.0);
        }
        return std::move(builder).finish();
    };
    LinearElasticity3DResult result;
    result.linear_solver = [&] {
        const auto matrix = assemble();
        std::vector<double> initial(dof, 0.0);
        for (std::size_t row = 0; row < dof; ++row) {
            if (prescribed[row]) initial[row] = rhs[row] = *prescribed[row];
        }
        return linalg::solve_conjugate_gradient(matrix, rhs, solver_options, initial);
    }();
    result.displacement.resize(node_count);
    for (std::size_t node = 0; node < node_count; ++node) {
        for (std::size_t i = 0; i < 3U; ++i) {
            result.displacement[node][i] = result.linear_solver.solution[3U * node + i];
        }
    }
    if (result.linear_solver.converged) {
        result.nodal_force_residual_N = std::move(force_residual);
    }
    result.cell_strain.reserve(cell_count);
    result.cell_stress.reserve(cell_count);
    for (std::size_t e = 0; e < cell_count; ++e) {
        const auto& geometry = geometries[e];
        const double volume = std::abs(geometry.signed_jacobian_determinant) / 6.0;
        std::array<ElasticVector3D, 3> gradient{};
        for (std::size_t a = 0; a < 4U; ++a) {
            const auto node = problem.mesh.elements[e][a];
            for (std::size_t i = 0; i < 3U; ++i) {
                for (std::size_t j = 0; j < 3U; ++j) {
                    gradient[i][j] += result.displacement[node][i] *
                                      geometry.gradients[a][j];
                }
            }
        }
        const auto strain = strain_from_gradient(gradient);
        auto elastic_strain = strain;
        for (std::size_t i = 0; i < 3U; ++i) {
            elastic_strain[i] -= thermal_eigenstrain[e];
        }
        for(double value:elastic_strain)if(!std::isfinite(value))
            throw std::overflow_error("Non-finite 3D thermoelastic strain.");
        const auto response=stress_from_strain(elastic_strain,materials[e]);
        const auto& stress=response.stress;
        result.strain_energy_joules += narrow_checked(
            .5L*volume*response.work,"Non-finite 3D elastic strain energy.");
        if (!std::isfinite(result.strain_energy_joules)) {
            throw std::overflow_error("Non-finite 3D elastic strain energy.");
        }
        if (!result.nodal_force_residual_N.empty()) {
            // The recovered Cauchy stress already subtracts thermal strain.
            // Integrating sigma * grad(N_a) gives the original, uneliminated
            // internal force. No global stiffness copy is needed.
            for (std::size_t a = 0; a < 4U; ++a) {
                const auto& g = geometry.gradients[a];
                auto& r = result.nodal_force_residual_N[problem.mesh.elements[e][a]];
                r[0] += volume * (stress[0]*g[0] + stress[3]*g[1] + stress[5]*g[2]);
                r[1] += volume * (stress[3]*g[0] + stress[1]*g[1] + stress[4]*g[2]);
                r[2] += volume * (stress[5]*g[0] + stress[4]*g[1] + stress[2]*g[2]);
                if (!finite(r)) {
                    throw std::overflow_error("Non-finite 3D elastic nodal force residual.");
                }
            }
        }
        result.cell_strain.push_back(strain);
        result.cell_stress.push_back(stress);
    }
    return result;
}

} // namespace toxal::physics
