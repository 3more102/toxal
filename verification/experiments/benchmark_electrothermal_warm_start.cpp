#include "toxal/physics/nonlinear_electrothermal_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

namespace {
using namespace toxal::physics;

NonlinearElectrothermal3DProblem plate(double voltage, std::size_t n) {
    const auto box = toxal::fem::make_box_mesh_3d(0, 1, 0, 1, 0, 1, n, n, n);
    NonlinearElectrothermal3DProblem problem;
    problem.base.electrical.mesh = box.mesh;
    problem.base.thermal.mesh = box.mesh;
    problem.base.electrical.cell_diffusivity.assign(box.mesh.elements.size(), 2.0);
    problem.base.thermal.cell_diffusivity.assign(box.mesh.elements.size(), 4.0);
    problem.conductivity_scale = [](double t) { return 1.0 + 0.06 * (t - 300.0); };
    problem.thermal_conductivity_scale = problem.conductivity_scale;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](double x) {
            return std::all_of(face.begin(), face.end(),
                [&](std::size_t i) { return box.mesh.nodes[i].x == x; });
        };
        const bool left = on(0.0);
        if (left || on(1.0)) {
            problem.base.electrical.dirichlet_faces.push_back(
                {face, [v = left ? 0.0 : voltage](double, double, double) { return v; }});
            problem.base.thermal.dirichlet_faces.push_back(
                {face, [](double, double, double) { return 300.0; }});
        }
    }
    return problem;
}
}  // namespace

int main() {
    constexpr std::size_t n = 12, pairs = 6;
    toxal::linalg::SolverOptions inner;
    inner.relative_tolerance = 1e-13;
    inner.preconditioner = toxal::linalg::PreconditionerType::IncompleteCholesky0;
    NonlinearElectrothermal3DOptions outer;
    outer.absolute_tolerance_kelvin = 1e-8;
    outer.relative_tolerance = 0;
    auto low = solve_nonlinear_electrothermal_3d(plate(9.9, n), outer, inner, inner);
    if (!low.converged) throw std::runtime_error("Initial operating point did not converge");
    const auto cold = plate(10.0, n);
    auto warm = cold;
    warm.initial_nodal_temperature_kelvin = std::move(low.fields.thermal_solution.values);
    const auto timed = [&](const auto& problem) {
        const auto start = std::chrono::steady_clock::now();
        auto result = solve_nonlinear_electrothermal_3d(problem, outer, inner, inner);
        const double seconds = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - start).count();
        if (!result.converged || result.max_fixed_point_residual_kelvin > 1e-8 ||
            std::abs(result.fields.thermal_balance.signed_balance_defect) > 1e-8) {
            throw std::runtime_error("Target solve did not close");
        }
        return std::pair{seconds, std::move(result)};
    };
    std::cout << "pair,order,cold_s,warm_s,cold_iters,warm_iters,max_delta_K,delta_power_W\n";
    for (std::size_t i = 0; i < pairs; ++i) {
        auto a = timed(i % 2 == 0 ? cold : warm);
        auto b = timed(i % 2 == 0 ? warm : cold);
        if (i % 2 != 0) std::swap(a, b);
        double temperature_difference = 0.0;
        const auto& at = a.second.fields.thermal_solution.values;
        const auto& bt = b.second.fields.thermal_solution.values;
        for (std::size_t j = 0; j < at.size(); ++j) {
            temperature_difference = std::max(temperature_difference, std::abs(at[j] - bt[j]));
        }
        const double power_difference = std::abs(a.second.fields.total_joule_power_watts -
                                                 b.second.fields.total_joule_power_watts);
        if (temperature_difference > 5e-8 || power_difference > 1e-6) {
            throw std::runtime_error("Warm and cold results disagree");
        }
        std::cout << i << ',' << (i % 2 == 0 ? "CW" : "WC") << ',' << a.first << ','
                  << b.first << ',' << a.second.iterations << ',' << b.second.iterations << ','
                  << temperature_difference << ',' << power_difference << '\n';
    }
}
