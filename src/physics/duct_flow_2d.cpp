#include "toxal/physics/duct_flow_2d.hpp"

#include "toxal/fem/diffusion_2d.hpp"
#include "toxal/fem/h1_space_2d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::physics {

DuctFlow2DResult solve_duct_flow_2d(const DuctFlow2DProblem& problem,
                                    const linalg::SolverOptions& options) {
    const double mu = problem.dynamic_viscosity_pa_s;
    const double drive = problem.pressure_drop_pa_per_m;
    if (!std::isfinite(mu) || mu <= 0 || !std::isfinite(drive)) {
        throw std::invalid_argument("Duct flow requires positive finite viscosity and finite pressure drop.");
    }
    if (problem.order != fem::H1TriangleOrder::P1 && problem.order != fem::H1TriangleOrder::P2) {
        throw std::invalid_argument("Unsupported duct flow element order.");
    }
    const auto& mesh = problem.cross_section;
    mesh.validate();
    fem::ScalarDiffusion2DProblem equation;
    equation.mesh = mesh;
    equation.diffusivity = [mu](double, double) { return mu; };
    equation.source = [drive](double, double) { return drive; };

    // Infer the entire wall, including any holes. Strong edge conditions
    // constrain the midpoints of quadratic edges as well as the vertices.
    std::map<fem::EdgeKey2D, std::size_t> wall;
    std::vector<std::vector<std::size_t>> neighbors(mesh.elements.size());
    for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
        const auto& t = mesh.elements[e];
        for (std::size_t i = 0; i < 3; ++i) {
            const auto [it, inserted] = wall.emplace(std::minmax(t[i], t[(i + 1) % 3]), e);
            if (!inserted) {
                neighbors[e].push_back(it->second);
                neighbors[it->second].push_back(e);
                wall.erase(it);
            }
        }
    }
    // A resolved channel must not hide a second disconnected channel with
    // all DOFs constrained. Require one edge-connected section per solve.
    std::vector<bool> seen(mesh.elements.size(), false);
    std::vector<std::size_t> queue{0};
    seen.front() = true;
    for (std::size_t i = 0; i < queue.size(); ++i) {
        for (const auto e : neighbors[queue[i]]) {
            if (!seen[e]) {
                queue.push_back(e);
                seen[e] = true;
            }
        }
    }
    if (queue.size() != mesh.elements.size()) {
        throw std::invalid_argument("Solve one edge-connected duct cross-section at a time.");
    }
    for (const auto& entry : wall) {
        const auto& edge = entry.first;
        equation.dirichlet_edges.push_back({{edge.first, edge.second},
                                            [](double, double) { return 0.; }});
    }
    auto field = fem::solve_scalar_diffusion_h1_2d(equation, problem.order, options);
    if (!field.linear_solver.converged) {
        throw std::runtime_error("Duct flow CG failed: " + field.linear_solver.message);
    }

    // Independently integrate the pressure power and viscous dissipation.
    // Both u and |grad u|^2 have degree <= 2 on a straight-sided P2 cell.
    fem::H1DofManager2D space(mesh, problem.order);
    long double area = 0, flow = 0, dissipation = 0;
    for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
        const auto& dofs = space.element_dofs(e);
        const auto& t = mesh.elements[e];
        const auto a = mesh.nodes[t[0]], b = mesh.nodes[t[1]], c = mesh.nodes[t[2]];
        const double bx = b.x - a.x, by = b.y - a.y, cx = c.x - a.x, cy = c.y - a.y;
        const double det = bx * cy - by * cx;
        area += 0.5L * std::abs(det);
        for (const auto& q : fem::triangle_face_degree_two_quadrature) {
            const auto basis = fem::evaluate_triangle_h1_basis(problem.order, q.shape[1], q.shape[2]);
            long double u = 0, dr = 0, ds = 0;
            for (std::size_t j = 0; j < dofs.count; ++j) {
                const double v = field.values[dofs[j]];
                u += v * basis.values[j];
                dr += v * basis.reference_gradients[j][0];
                ds += v * basis.reference_gradients[j][1];
            }
            const auto dx = (cy * dr - by * ds) / det;
            const auto dy = (bx * ds - cx * dr) / det;
            const auto weight = static_cast<long double>(q.weight) * std::abs(det);
            flow += weight * u;
            dissipation += weight * mu * (dx * dx + dy * dy);
        }
    }

    DuctFlow2DResult result{std::move(field.linear_solver), static_cast<double>(area),
                            static_cast<double>(flow), static_cast<double>(flow / area),
                            static_cast<double>(drive * flow), static_cast<double>(dissipation)};
    if (!std::isfinite(result.area_m2) || !std::isfinite(result.flow_rate_m3_per_s) ||
        !std::isfinite(result.mean_velocity_m_per_s) || !std::isfinite(result.pressure_work_w_per_m) ||
        !std::isfinite(result.viscous_dissipation_w_per_m) || result.area_m2 <= 0) {
        throw std::overflow_error("Duct flow integrals outside supported numeric range.");
    }
    if (drive != 0 && (result.pressure_work_w_per_m <= 0 || result.viscous_dissipation_w_per_m <= 0 ||
                       result.flow_rate_m3_per_s == 0 || result.mean_velocity_m_per_s == 0)) {
        throw std::runtime_error("Unresolved duct flow. Refine the mesh and check scales and tolerances.");
    }
    return result;
}

} // namespace toxal::physics
