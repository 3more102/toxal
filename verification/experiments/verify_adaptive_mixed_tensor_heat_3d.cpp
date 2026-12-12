#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include "toxal/model/oriented_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using namespace toxal::fem;
constexpr double horizon = 0.4;
constexpr double transfer = 4.0;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

double exact(double x, double, double, double t) { return 300.0 + x + t*t; }
// Positive magnitude of the signed xy term (Kxy is negative).
double cross_flux(double x, double t, bool shape_changing) {
    return 2.4 + (shape_changing ? 0.10 : 0.24)*(x+t*t);
}
double z_flux(double x, double t) { return -.3+.04*(x+t*t); }

enum class Law { Rotated, Unrotated, ShapeChanging, FrozenCrossTerms };

TransientHeat3DProblem problem(bool shape_changing) {
    auto box = make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    TransientHeat3DProblem p;
    for (const auto& face : box.boundary_faces) {
        const auto on = [&](auto pred) {
            return std::all_of(face.begin(), face.end(),
                               [&](std::size_t i) { return pred(box.mesh.nodes[i]); });
        };
        if (on([](auto v) { return v.x == 0; }) || on([](auto v) { return v.x == 1; })) {
            p.time_dependent_dirichlet_faces.push_back({face, exact});
        } else if (on([](auto v) { return v.y == 0; })) {
            p.time_dependent_neumann_faces.push_back({face,
                [shape_changing](double x,double,double,double t) { return -cross_flux(x,t,shape_changing); }});
        } else if (on([](auto v) { return v.y == 1; })) {
            p.time_dependent_robin_faces.push_back({face,
                [](double,double,double,double) { return transfer; },
                [shape_changing](double x,double y,double z,double t) {
                    return exact(x,y,z,t) - cross_flux(x,t,shape_changing)/transfer;
                }});
        } else if (shape_changing) {
            require(on([](auto v) { return v.z == 0; }) ||
                    on([](auto v) { return v.z == 1; }), "unclassified boundary face");
            const double sign = on([](auto v) { return v.z == 0; }) ? 1. : -1.;
            p.time_dependent_neumann_faces.push_back({face,
                [sign](double x,double,double,double t) { return sign*z_flux(x,t); }});
        }
    }
    p.diffusion.mesh = std::move(box.mesh);
    p.time_dependent_source = [](double x,double,double,double t) {
        return 2.0*t*(12.0 + x + t*t) - 0.38;
    };
    return p;
}

NonlinearHeatMaterial3D material(Law law) {
    NonlinearHeatMaterial3D local{
        [](double t) {
            const auto s = 1.0 + 0.1*(t-300.0);
            return SymmetricTensor3D{2.0*s,7.0*s,4.0*s,0,0,0};
        },
        [](double a,double b) { return 12.0 + ((a-300.0)+(b-300.0))/2.0; }};
    if (law == Law::Unrotated) return local;
    if (law == Law::ShapeChanging || law == Law::FrozenCrossTerms) {
        local.conductivity = [law](double t) {
            const double u = t-300.;
            const double cross = law == Law::FrozenCrossTerms ? 0. : u;
            const double s = 1.+.1*u;
            return SymmetricTensor3D{3.8*s,5.2*s,4.*s,-2.4-.10*cross,-.3+.04*cross,0.};
        };
        return local;
    }
    constexpr toxal::model::MaterialAxes3D axes{{{.8,-.6,0},{.6,.8,0},{0,0,1}}};
    return toxal::model::orient_thermal_material_3d(std::move(local), axes);
}

// Integrate H(T)=12u+u²/2, u=T-300, independently of solver diagnostics.
// For P1 on a tetrahedron, the volume-normalized integrals of lambda_i,
// lambda_i² and lambda_i*lambda_j (i != j) are 1/4, 1/10 and 1/20.
// All tetrahedra of this uniform mesh have the same volume; total volume is 1.
long double enthalpy(const TetrahedralMesh3D& mesh, const std::vector<double>& temperature) {
    long double total = 0;
    for (const auto& tet : mesh.elements) {
        long double sum = 0, squares = 0;
        for (auto node : tet) {
            const long double u = static_cast<long double>(temperature.at(node))-300.L;
            sum += u;
            squares += u*u;
        }
        total += 3*sum + (sum*sum+squares)/40;
    }
    return total / static_cast<long double>(mesh.elements.size());
}

struct Result {
    std::size_t accepted{}, rejected{};
    double field_error{}, enthalpy_error{}, ledger_closure{}, input_gap{}, boundary_gap{};
};

Result run(const TransientHeat3DProblem& p, double tolerance, Law kind) {
    const auto law = material(kind);
    const bool shape_changing = kind == Law::ShapeChanging || kind == Law::FrozenCrossTerms;
    NonlinearHeatControllerOptions3D options;
    options.end_time = horizon;
    options.max_step = horizon;
    options.tolerance_kelvin = tolerance;
    options.step_options.absolute_tolerance_kelvin = 1e-11;
    options.step_options.solver_options.relative_tolerance = 1e-13;
    NonlinearHeatControllerState3D state;
    state.next_step = horizon;
    for (const auto& node : p.diffusion.mesh.nodes)
        state.temperature.push_back(exact(node.x,node.y,node.z,0.0));
    const auto initial = enthalpy(p.diffusion.mesh,state.temperature);
    require(std::abs(initial-(6.L+1.L/6.L)) < 1e-12L, "initial enthalpy quadrature failed");
    auto previous_h = initial;
    double previous_time = 0.0;
    double robin = 0.0, dirichlet = 0.0, right_rule_cross = 0.0;
    Result r;
    while (const auto step = advance_adaptive_nonlinear_heat_3d(p,law,options,state)) {
        require(!step->attempts.empty(), "controller did not record attempts");
        for (auto a = step->attempts.begin(); a != step->attempts.end()-1; ++a) {
            require(a->status == NonlinearHeatAdaptiveStatus3D::TemporalError &&
                    a->estimated_error_kelvin && *a->estimated_error_kelvin > tolerance,
                    "expected temporal rejection, not failed nonlinear convergence");
        }
        const auto& accepted = step->attempts.back();
        require(accepted.status == NonlinearHeatAdaptiveStatus3D::Accepted &&
                accepted.estimated_error_kelvin && *accepted.estimated_error_kelvin <= tolerance,
                "accepted trial exceeded its local tolerance");
        r.rejected += step->attempts.size()-1;
        double accepted_input = 0.0;
        for (const auto& b : step->accepted_half_budgets) {
            const auto width = b.time-previous_time;
            require(width > 0.0, "accepted half-step did not advance");
            previous_time = b.time;
            // Closed-form volume/surface integrals, using backward-Euler sample times.
            const auto source = width*(2.0*b.time*(12.5+b.time*b.time)-0.38);
            const auto neumann = width*cross_flux(0.5,b.time,shape_changing);
            r.input_gap = std::max({r.input_gap,std::abs(b.source_energy-source),
                                    std::abs(b.neumann_energy-neumann)});
            right_rule_cross += neumann;
            robin += b.robin_energy;
            dirichlet += b.dirichlet_energy;
            accepted_input += b.source_energy+b.neumann_energy+b.robin_energy+b.dirichlet_energy;
        }
        require(previous_time == state.time, "published ledger ends at the wrong time");
        const auto current_h = enthalpy(p.diffusion.mesh,state.temperature);
        r.ledger_closure = std::max(r.ledger_closure,
            static_cast<double>(std::abs(current_h-previous_h-accepted_input)));
        previous_h = current_h;
        for (std::size_t i=0; i<state.temperature.size(); ++i) {
            const auto& x = p.diffusion.mesh.nodes[i];
            r.field_error = std::max(r.field_error,
                std::abs(state.temperature[i]-exact(x.x,x.y,x.z,state.time)));
        }
    }
    r.accepted = state.accepted_steps;
    require(state.time == horizon && r.rejected > 0 && r.rejected == state.rejected_steps,
            "did not exercise rejection and reach the requested horizon");
    const auto t2 = horizon*horizon;
    r.enthalpy_error = static_cast<double>(std::abs(previous_h-initial-(12.5*t2+0.5*t2*t2)));
    r.boundary_gap = std::max(std::abs(robin+right_rule_cross),
                              std::abs(dirichlet-0.38*horizon));
    require(r.ledger_closure < 1e-8 && r.input_gap < 1e-10,
            "independent enthalpy closure or prescribed load mismatch");
    return r;
}

void print(const char* kind, double tolerance, const Result& r) {
    std::cout << kind << ',' << tolerance << ',' << r.accepted << ',' << r.rejected << ','
              << r.field_error << ',' << r.enthalpy_error << ',' << r.ledger_closure << ','
              << r.input_gap << ',' << r.boundary_gap << '\n';
}
} // namespace

int main() {
    try {
        std::cout.imbue(std::locale::classic());
        std::cout << std::setprecision(12)
                  << "case,tolerance_K,accepted,rejected,max_field_error_K,final_enthalpy_error_J,"
                     "max_macro_enthalpy_closure_J,max_prescribed_load_gap_J,boundary_gap_J\n";
        const auto p = problem(false);
        constexpr std::array tolerances{1.6e-3,4e-4,1e-4};
        Result previous;
        for (double tolerance : tolerances) {
            const auto current = run(p,tolerance,Law::Rotated);
            print("rotated",tolerance,current);
            if (previous.accepted != 0)
                require(current.accepted > previous.accepted &&
                        current.field_error < 0.70*previous.field_error &&
                        current.enthalpy_error < 0.70*previous.enthalpy_error,
                        "tighter time tolerance did not improve the analytical comparison");
            previous = current;
        }
        const auto wrong = run(p,tolerances.back(),Law::Unrotated);
        print("unrotated_control",tolerances.back(),wrong);
        require(previous.field_error < 0.003 && previous.enthalpy_error < 0.025 &&
                previous.boundary_gap < 0.03 && wrong.field_error > 8*previous.field_error &&
                wrong.boundary_gap > 4*previous.boundary_gap,
                "analytical accuracy or orientation discrimination gate failed");
        const auto changing = problem(true);
        previous = {};
        for (double tolerance : tolerances) {
            const auto current = run(changing,tolerance,Law::ShapeChanging);
            print("shape_changing",tolerance,current);
            if (previous.accepted != 0)
                require(current.accepted > previous.accepted &&
                        current.field_error < .70*previous.field_error &&
                        current.enthalpy_error < .70*previous.enthalpy_error,
                        "shape-changing law did not improve with tighter time tolerance");
            previous = current;
        }
        const auto frozen = run(changing,tolerances.back(),Law::FrozenCrossTerms);
        print("frozen_cross_terms",tolerances.back(),frozen);
        require(previous.field_error < .003 && previous.enthalpy_error < .025 &&
                previous.boundary_gap < .03 && frozen.field_error > 2.*previous.field_error,
                "shape-changing tensor accuracy or frozen-term discrimination failed");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
