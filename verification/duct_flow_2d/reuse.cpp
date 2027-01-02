// Repeat identical requests solely to measure construction vs reuse.
#include "toxal/physics/duct_flow_2d.hpp"
#include <array>
#include <chrono>
#include <iostream>
#include <stdexcept>

namespace {
using namespace toxal;
using Clock = std::chrono::steady_clock;
constexpr std::array rates{1.e-10, -2.e-10, 4.e-10, -8.e-10, 1.e-9, -2.e-9, 4.e-9, -8.e-9};
using Batch = std::array<physics::DuctRate2DResult, rates.size()>;

void compare(const physics::DuctRate2DResult& a, const physics::DuctRate2DResult& b) {
    if (a.pressure_drop_pa_per_m != b.pressure_drop_pa_per_m ||
        a.mean_velocity_m_per_s != b.mean_velocity_m_per_s ||
        a.pressure_work_w_per_m != b.pressure_work_w_per_m ||
        a.viscous_dissipation_w_per_m != b.viscous_dissipation_w_per_m ||
        a.wall_drag_n_per_m != b.wall_drag_n_per_m ||
        a.momentum_defect_n_per_m != b.momentum_defect_n_per_m ||
        a.velocity_m_per_s != b.velocity_m_per_s || a.walls.size() != b.walls.size()) {
        throw std::runtime_error("Batch discrepancy");
    }
    for (std::size_t i = 0; i < a.walls.size(); ++i) {
        if (a.walls[i].edge != b.walls[i].edge || a.walls[i].length_m != b.walls[i].length_m ||
            a.walls[i].shear_pa != b.walls[i].shear_pa) throw std::runtime_error("Shear discrepancy");
    }
}
} // namespace

int main() {
    const auto grid = fem::make_rectangle_mesh_2d(0, .001, 0, .001, 16, 16);
    const linalg::SolverOptions opts{5000, 1.e-10, 0., linalg::PreconditionerType::Jacobi};
    auto prepare = [&] { return physics::DuctRateModel2D(grid.mesh, .001, fem::H1TriangleOrder::P2, opts); };
    std::cout << "repeat,first,rebuild_ns,reuse_ns,agreement\n";
    for (int rep = 0; rep < 8; ++rep) {
        Batch fresh, cached;
        long long rebuild = 0, reuse = 0;
        for (int pass = 0; pass < 2; ++pass) {
            const auto start = Clock::now();
            const bool batch = (rep + pass) % 2 != 0;
            if (batch) {
                const auto model = prepare();
                for (std::size_t i = 0; i < rates.size(); ++i) cached[i] = model.at_flow_rate(rates[i]);
            } else {
                for (std::size_t i = 0; i < rates.size(); ++i) fresh[i] = prepare().at_flow_rate(rates[i]);
            }
            (batch ? reuse : rebuild) = std::chrono::duration_cast<std::chrono::nanoseconds>(
                Clock::now()-start).count();
        }
        for (std::size_t i = 0; i < rates.size(); ++i) compare(fresh[i], cached[i]);
        std::cout << rep << ',' << (rep % 2 ? "reuse" : "rebuild") << ','
                  << rebuild << ',' << reuse << ",exact\n";
    }
}
