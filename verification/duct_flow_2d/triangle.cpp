// Independent field check on an equilateral duct with a closed cubic profile.
#include "toxal/fem/h1_space_2d.hpp"
#include "toxal/fem/mesh_refinement_2d.hpp"
#include "toxal/physics/duct_flow_2d.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

namespace {
using namespace toxal;
using Order = fem::H1TriangleOrder;

double velocity(double x, double y) {
    const double top = 2 * y / std::numbers::sqrt3;
    return 0.75 * top * (x - 0.5 * top) * (1 - x - 0.5 * top);
}

double l2_error(const physics::DuctFlow2DProblem& p, const physics::DuctFlow2DResult& r) {
    // Four-point Gauss on [0,1]^2 and Duffy map. Squared error has
    // degree 6, giving at most degrees 7 and 6 including the Jacobian.
    constexpr std::array x{0.06943184420297371, 0.33000947820757187,
                           0.6699905217924281, 0.9305681557970262};
    constexpr std::array w{0.17392742256872692, 0.32607257743127307,
                           0.32607257743127307, 0.17392742256872692};
    const auto& mesh = p.cross_section;
    fem::H1DofManager2D space(mesh, p.order);
    long double sum = 0;
    for (std::size_t e = 0; e < mesh.elements.size(); ++e) {
        const auto& dofs = space.element_dofs(e);
        const auto& t = mesh.elements[e];
        const auto a = mesh.nodes[t[0]], b = mesh.nodes[t[1]], c = mesh.nodes[t[2]];
        const double det = std::abs((b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x));
        for (std::size_t i = 0; i < 4; ++i) {
            for (std::size_t j = 0; j < 4; ++j) {
                const double s = x[i], t2 = (1 - s) * x[j], t1 = 1 - s - t2;
                const auto basis = fem::evaluate_triangle_h1_basis(p.order, s, t2);
                double u = 0;
                for (std::size_t k = 0; k < dofs.count; ++k) {
                    u += basis.values.at(k) * r.linear_solver.solution.at(dofs[k]);
                }
                const double diff = u - velocity(t1 * a.x + s * b.x + t2 * c.x,
                                                 t1 * a.y + s * b.y + t2 * c.y);
                sum += w[i] * w[j] * (1 - s) * det * diff * diff;
            }
        }
    }
    return static_cast<double>(std::sqrt(sum));
}
} // namespace

int main() {
    const double exact = std::numbers::sqrt3 / 320.;
    std::cout << "order,n,dofs,iterations,residual_rel,flow,abs_error,rel_error,l2_error,"
                 "energy_error,power_imbalance_rel,l2_order,energy_order\n" << std::setprecision(12);
    for (const auto order : {Order::P1, Order::P2}) {
        fem::TriangleMesh2D mesh{{{0, 0}, {1, 0}, {.5, std::numbers::sqrt3 / 2}}, {{0, 1, 2}}};
        double prev_l2 = 0, prev_energy = 0;
        for (unsigned n = 2; n <= 64; n *= 2) {
            mesh = fem::refine_triangles_uniformly_2d(mesh).mesh;
            if (n < 4) continue;
            physics::DuctFlow2DProblem p{mesh, 1., 1., order};
            const auto r = physics::solve_duct_flow_2d(p, {5000, 1.e-11, 0., linalg::PreconditionerType::Jacobi});
            const auto& cg = r.linear_solver;
            const double q = r.flow_rate_m3_per_s, d = r.viscous_dissipation_w_per_m;
            const double l2 = l2_error(p, r);
            const double energy = std::sqrt(exact - 2 * q + d);
            const int degree = order == Order::P1 ? 1 : 2;
            std::cout << degree << ',' << n << ',' << cg.solution.size() << ',' << cg.iterations << ','
                      << cg.residual_norm / cg.initial_residual_norm << ',' << q << ',' << std::abs(q - exact)
                      << ',' << std::abs(q / exact - 1) << ',' << l2 << ',' << energy << ','
                      << std::abs(q - d) / q << ',';
            if (n > 4) {
                const double l2_order = std::log2(prev_l2 / l2), e_order = std::log2(prev_energy / energy);
                std::cout << l2_order << ',' << e_order;
                if (n == 64 && !(l2_order > degree + 0.9 && e_order > degree - 0.1)) {
                    throw std::runtime_error("Observed asymptotic rate is too low");
                }
            } else {
                std::cout << ',';
            }
            std::cout << '\n';
            if (!(std::abs(q - d) / q < 1.e-9 && l2 > 0 && energy > 0)) {
                throw std::runtime_error("Invalid energy or L2 audit");
            }
            prev_l2 = l2;
            prev_energy = energy;
        }
    }
}
