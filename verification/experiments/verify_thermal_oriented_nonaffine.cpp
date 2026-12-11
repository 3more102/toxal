#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/model/oriented_thermal_material_3d.hpp"
#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace {
using namespace toxal::fem;
constexpr double dt = 0.05;
constexpr auto steps = 4;
constexpr double horizon = steps * dt;

double exact(double x, double, double) { return 300.0 + x * x; }
double y_plus_flux(double x) { return 4.8*x*(1+0.1*x*x); }

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

struct Witness {
    std::size_t tetrahedra{};
    double l2{}, h1{}, max_closure{}, source{}, neumann{}, robin{}, dirichlet{};
};

Witness run(std::size_t points, bool rotate) {
    const auto box = make_box_mesh_3d(0,1,0,1,0,1,points,points,points);
    TransientHeat3DProblem problem;
    problem.diffusion.mesh = box.mesh;
    for (const auto& node : box.mesh.nodes)
        problem.initial_temperature.push_back(exact(node.x,node.y,node.z));

    // Manufactured field in GLOBAL coordinates, derived without using the
    // rotation helper or a solve. Kxx=3.8 (1+0.1x²), Kxy=-2.4 (1+0.1x²).
    problem.diffusion.source = [](double x,double,double){ return -3.8*(2+0.6*x*x); };
    for (const auto& face : box.boundary_faces) {
        const auto at = [&](auto predicate) {
            return std::all_of(face.begin(), face.end(),
                               [&](std::size_t id){return predicate(box.mesh.nodes[id]);});
        };
        if (at([](auto v){return v.x==0;}) || at([](auto v){return v.x==1;})) {
            problem.diffusion.dirichlet_faces.push_back({face, exact});
        } else if (at([](auto v){return v.y==0;})) {
            problem.diffusion.neumann_faces.push_back({face,
                [](double x,double,double){return -y_plus_flux(x);}});
        } else if (at([](auto v){return v.y==1;})) {
            problem.diffusion.robin_faces.push_back({face,[](double,double,double){return 4.;},
               [](double x,double y,double z){return exact(x,y,z)-y_plus_flux(x)/4.;}});
        }
    }
    std::istringstream table("TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n"
                             "295 12 1 3.5 2 0 0 0\n305 12 3 10.5 6 0 0 0\n");
    auto material = toxal::model::read_tabulated_thermal_material_3d(table);
    if (rotate) {
        constexpr toxal::model::MaterialAxes3D rotation{{{.8,-.6,0},{.6,.8,0},{0,0,1}}};
        material = toxal::model::orient_thermal_material_3d(std::move(material),rotation);
    }
    NonlinearHeatStep3DOptions options;
    options.time_step = dt;
    options.absolute_tolerance_kelvin = 1e-10;
    options.solver_options.relative_tolerance = 1e-13;
    Witness measured;
    measured.tetrahedra = box.mesh.elements.size();
    for (int step = 0; step < steps; ++step) {
        options.start_time = dt * step;
        auto accepted = solve_nonlinear_heat_step_3d(problem,material,options);
        require(accepted.converged && accepted.frozen_diagnostics.has_value(), "nonlinear step failed");
        const auto& e = *accepted.frozen_diagnostics;
        measured.max_closure = std::max(measured.max_closure,std::abs(e.balance_residual));
        measured.source += e.source_energy;
        measured.neumann += e.neumann_energy;
        measured.robin += e.robin_energy;
        measured.dirichlet += e.dirichlet_energy;
        problem.initial_temperature = std::move(accepted.temperature);
    }
    const auto err = compute_error_norms_3d(box.mesh,problem.initial_temperature,
        {exact,[](double x,double,double){return 2*x;},
          [](double,double,double){return 0.;},[](double,double,double){return 0.;}});
    measured.l2 = err.l2;
    measured.h1 = err.h1_seminorm;
    return measured;
}

void report(const char* mode, const Witness& x) {
    std::cout << mode << ',' << x.tetrahedra << ',' << x.l2 << ',' << x.h1 << ','
              << x.max_closure << ',' << std::abs(x.source+8.36*horizon) << ','
              << std::abs(x.neumann-2.52*horizon) << ','
              << std::abs(x.robin+2.52*horizon) << ','
              << std::abs(x.dirichlet-8.36*horizon) << '\n';
}
}

int main() {
    try {
        std::cout << std::setprecision(11)
                  << "mode,tetrahedra,L2_K,H1_K_per_m,assembled_closure_max_J,"
                     "source_gap_J,neumann_gap_J,robin_gap_J,weak_dirichlet_gap_J\n";
        std::array<Witness,3> runs{run(2,true),run(4,true),run(8,true)};
        for (const auto& r : runs) {
            report("oriented",r);
            require(r.max_closure < 1e-8 && std::abs(r.source+8.36*horizon)<1e-9 &&
                    std::abs(r.neumann-2.52*horizon)<1e-9,
                    "independent integrated load mismatch or assembled closure failed");
        }
        for (std::size_t i=1;i<runs.size();++i) {
            const auto order = std::log2(runs[i-1].l2 / runs[i].l2);
            std::cout << "L2_order," << order << '\n';
            require(order >= 1.8, "nonaffine spatial L2 order below 1.8");
        }
        const auto wrong=run(8,false);
        report("unoriented_negative",wrong);
        const auto& fine = runs.back();
        require(fine.l2 < 0.0035 && wrong.l2 > 8*fine.l2,
                "oriented field error or orientation negative gate failed");
        require(std::abs(fine.robin+2.52*horizon) < 0.01*2.52*horizon &&
                std::abs(fine.dirichlet-8.36*horizon) < 0.01*8.36*horizon,
                "finest boundary energy mismatch exceeds 1 percent");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
