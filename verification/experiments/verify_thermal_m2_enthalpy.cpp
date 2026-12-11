// Research witness, not a public nonlinear solver or a general material API.
// Uses the production P1 Backward-Euler solver as the inner linear solve.
#include "toxal/fem/transient_heat_3d.hpp"
#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/fem/tagged_boundary_flux_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using namespace toxal::fem;
using Field=std::vector<double>;
using Point=std::array<double,3>;
using Tensor=std::array<Point,3>;
constexpr Tensor k0{{{3.,.35,-.2},{.35,4.,.45},{-.2,.45,5.}}};
constexpr Tensor k1{{{.30,.045,-.025},{.045,.45,.065},{-.025,.065,.52}}};
constexpr double baseline=300.0;
constexpr double horizon=0.5;

void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}
double enthalpy(double t) {
    const double d=t-baseline;
    return d*(2.0+.1*d);
}
double temperature_from_enthalpy(double h) {
    return baseline+(2*h)/(2+std::sqrt(4+.4*h));
}
double exact(double time) {
    return temperature_from_enthalpy(6*time+3*time*time);
}
double difference(const Field& a,const Field& b) {
    require(a.size()==b.size(),"Incompatible nonlinear trial states");
    double error=0.;
    for (std::size_t i=0;i<a.size();++i) {
        const double e=std::abs(a[i]-b[i]);
        require(std::isfinite(e),"Nonfinite nonlinear trial");
        error=std::max(error,e);
    }
    return error;
}
double mean(const Field& a,const std::array<std::size_t,4>& tet) {
    double t=0.;
    for (const auto id:tet) t+=.25*a.at(id);
    return t;
}

// The legacy cell-average control and the pointwise quadratic enthalpy
// mode share the same nonlinear loop and conservation gate.
double pointwise_energy(const TetrahedralMesh3D& mesh,const Field& field);
struct Trial {
    Field field;
    double budget{};
    double source{};
    double closure{};
    double boundary{};
    double neumann{};
    double robin{};
    double dirichlet{};
};
NonlinearHeatMaterial3D fixture_material(bool invalid_capacity=false, bool invalid_tensor=false,
                                         bool diagonal_only=false) {
    return {
        [=](double t) -> SymmetricTensor3D {
            const double b=t-baseline;
            return {
                invalid_tensor ? -1.0 : k0[0][0]+k1[0][0]*b,
                k0[1][1]+k1[1][1]*b, k0[2][2]+k1[2][2]*b,
                diagonal_only ? 0. : k0[0][1]+k1[0][1]*b,
                diagonal_only ? 0. : k0[0][2]+k1[0][2]*b,
                diagonal_only ? 0. : k0[1][2]+k1[1][2]*b
            };
        },
        [=](double a,double b) {
            return invalid_capacity ? -1. : 2.+.1*((a-baseline)+(b-baseline));
        }
    };
}
Trial audit_trial(const TransientHeat3DProblem& scratch, const Field& old, Field field,
                  const TransientHeatStepDiagnostics3D& energy, bool pointwise, bool insulated) {
    if (insulated)
        require(energy.neumann_energy==0.0 && energy.robin_energy==0.0 &&
                energy.dirichlet_energy==0.0,"Insulated control exchanged boundary energy");
    // Independently evaluate H, not C_eff*T or the mass matrix.
    double change=0.;
    if (pointwise) {
        change=pointwise_energy(scratch.diffusion.mesh,field)-
               pointwise_energy(scratch.diffusion.mesh,old);
    } else {
        const auto& cells=scratch.diffusion.mesh.elements;
        long double jump=0.0L;
        for (const auto& cell:cells)
            jump+=enthalpy(mean(field,cell))-enthalpy(mean(old,cell));
        change=static_cast<double>(jump/cells.size());
    }
    const double boundary=energy.neumann_energy+energy.robin_energy+energy.dirichlet_energy;
    require(std::abs(change-energy.source_energy-boundary)<=2e-9,"Independent enthalpy budget mismatch");
    return Trial{std::move(field),change,energy.source_energy,
                 energy.balance_residual,boundary,energy.neumann_energy,
                 energy.robin_energy,energy.dirichlet_energy};
}
std::optional<Trial> advance(TransientHeat3DProblem& scratch,const Field& old,
                             double begin,double end,std::size_t limit,
                             bool invalid_capacity=false,bool invalid_tensor=false,
                             bool insulated=true,bool diagonal_only=false) {
    const auto material=fixture_material(invalid_capacity,invalid_tensor,diagonal_only);
    const toxal::linalg::SolverOptions solver{2000,1e-13,1e-13,
        toxal::linalg::PreconditionerType::IncompleteCholesky0};
    if (!scratch.nodal_volumetric_capacity.empty()) {
        auto model=scratch;
        model.initial_temperature=old;
        model.nodal_volumetric_capacity.clear();
        model.diffusion.cell_diffusivity_tensors.clear();
        NonlinearHeatStep3DOptions options;
        options.start_time=begin;
        options.time_step=end-begin;
        options.max_iterations=limit;
        options.absolute_tolerance_kelvin=2e-11;
        options.max_abs_balance_joules=2e-9;
        options.solver_options=solver;
        auto result=solve_nonlinear_heat_step_3d(model,material,options);
        if (!result.converged) return std::nullopt;
        return audit_trial(scratch,old,std::move(result.temperature),*result.frozen_diagnostics,true,insulated);
    }
    Field iterate=old;
    for (std::size_t attempt=0;attempt<limit;++attempt) {
        for (std::size_t cell=0;cell<scratch.diffusion.mesh.elements.size();++cell) {
            const auto& tet=scratch.diffusion.mesh.elements[cell];
            scratch.cell_volumetric_capacity[cell]=material.enthalpy_secant(mean(old,tet),mean(iterate,tet));
            scratch.diffusion.cell_diffusivity_tensors[cell]=material.conductivity(mean(iterate,tet));
        }
        scratch.initial_temperature=old;
        TransientHeat3DOptions options;
        options.time_step=end-begin;
        options.start_time=begin;
        options.retain_step_solutions=false;
        options.solver_options=solver;
        auto result=solve_transient_heat_3d_with_balance_limit(scratch,2e-9,options);
        if (difference(result.temperature,iterate)<=2e-11)
            return audit_trial(scratch,old,std::move(result.temperature),result.diagnostics.at(0),false,insulated);
        iterate=std::move(result.temperature);
    }
    return std::nullopt;
}

struct Study {
    Field field;
    double time{};
    std::size_t accepted{},rejected{};
    double deposited{},enthalpy_change{},max_closure{},sum_substep_width_squared{};
};
using AcceptedHalf = std::function<void(const Trial&,double,double)>;
Study adaptive(TransientHeat3DProblem& p,const Field& initial,double tolerance,
               const AcceptedHalf& observer={}) {
    Study out; out.field=initial;
    double width=horizon;
    constexpr double lower=1.0e-6;
    for (std::size_t attempts=0;out.time<horizon;++attempts) {
        require(attempts<10000,"Adaptive experiment attempt cap");
        const double end=std::min(out.time+width,horizon);
        const double mid=std::midpoint(out.time,end);
        require(out.time<mid && mid<end,"Nonadvancing adaptive time");
        const bool insulated=!observer;
        std::optional<Trial> one,two;
        double suggested=width;
        if (!p.nodal_volumetric_capacity.empty()) {
            auto model=p;
            model.initial_temperature=out.field;
            model.nodal_volumetric_capacity.clear();
            model.diffusion.cell_diffusivity_tensors.clear();
            NonlinearHeatStep3DOptions options;
            options.start_time=out.time;
            options.time_step=end-out.time;
            options.max_iterations=24;
            options.absolute_tolerance_kelvin=2e-11;
            options.max_abs_balance_joules=2e-9;
            options.solver_options={2000,1e-13,1e-13,
                toxal::linalg::PreconditionerType::IncompleteCholesky0};
            auto trial=try_adaptive_nonlinear_heat_step_3d(model,fixture_material(),tolerance,options);
            suggested=observer ? trial.suggested_time_step : 0.5*width;
            if (trial.status==NonlinearHeatAdaptiveStatus3D::Accepted) {
                one=audit_trial(p,out.field,std::move(trial.first_half->temperature),
                    *trial.first_half->frozen_diagnostics,true,insulated);
                two=audit_trial(p,one->field,std::move(trial.second_half->temperature),
                    *trial.second_half->frozen_diagnostics,true,insulated);
            }
        } else {
            auto full=advance(p,out.field,out.time,end,24,false,false,insulated);
            one=advance(p,out.field,out.time,mid,24,false,false,insulated);
            two=one ? advance(p,one->field,mid,end,24,false,false,insulated) : std::nullopt;
            const bool finite_trial=full && one && two;
            const auto error=finite_trial ? difference(full->field,two->field) : 2*tolerance;
            if (!finite_trial || error>tolerance) {
                suggested=width*(observer && finite_trial ?
                    std::clamp(.9*std::sqrt(tolerance/error),.2,.8) : .5);
                two.reset();
            } else if (observer) {
                suggested=width*(error>0. ? std::clamp(.9*std::sqrt(tolerance/error),.5,2.) : 2.);
            }
        }
        if (!two) {
            require(width>lower && suggested<width,"Adaptive experiment minimum step");
            width=std::max(lower,suggested);
            ++out.rejected;
            continue;
        }
        const auto h1=mid-out.time,h2=end-mid;
        if (observer) {
            observer(*one,h1,mid);
            observer(*two,h2,end);
        } else {
            require(std::abs(two->source-h2*(6+6*end))<2e-12 &&
                    std::abs(one->source-h1*(6+6*mid))<2e-12,
                    "Source ledger includes discarded trial or wrong endpoint");
        }
        out.field=std::move(two->field);
        out.time=end;
        out.deposited+=one->source+two->source;
        out.enthalpy_change+=one->budget+two->budget;
        out.max_closure=std::max({out.max_closure,std::abs(one->closure),std::abs(two->closure)});
        out.sum_substep_width_squared+=h1*h1+h2*h2;
        ++out.accepted;
        // The mixed test adapts both directions. The insulated control
        // deliberately preserves its deterministic dyadic grid.
        if (observer) width=std::clamp(suggested,lower,horizon);
    }
    return out;
}
TransientHeat3DProblem cube(TetrahedralMesh3D mesh) {
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(mesh);
    p.diffusion.cell_diffusivity_tensors.resize(p.diffusion.mesh.elements.size());
    p.cell_volumetric_capacity.resize(p.diffusion.mesh.elements.size());
    p.time_dependent_source=[](double,double,double,double t){return 6+6*t;};
    return p;
}
TransientHeat3DProblem cube(std::size_t n) {
    return cube(make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh);
}
// Stationary t=0 slice of the nonaffine manufactured oracle. The
// exact solution is stationary at ALL physical times in this separate
// experiment, so a shared time grid does not add a continuum time error.
constexpr Tensor curvature{{{1.,.15,-.1},{.15,.7,.2},{-.1,.2,.5}}};
constexpr Point linear{.4,.3,.2};
double dot(Point a,Point b) {
    return std::inner_product(a.begin(),a.end(),b.begin(),0.);
}
double manufactured_temperature(Point x) {
    double rise=1.+dot(linear,x);
    for (std::size_t i=0;i<3;++i) rise+=.5*x[i]*dot(curvature[i],x);
    return baseline+rise;
}
Point manufactured_gradient(Point x) {
    Point gradient=linear;
    for (std::size_t i=0;i<3;++i) gradient[i]+=dot(curvature[i],x);
    return gradient;
}
Point tensor_row(double rise,std::size_t i) {
    Point row=k0[i];
    for (std::size_t j=0;j<3;++j) row[j]+=rise*k1[i][j];
    return row;
}
double amp(double t) { return 1.+.5*t+.25*t*t; }
double scaled_temperature(Point x,double t) {
    return baseline+amp(t)*(manufactured_temperature(x)-baseline);
}
Point scaled_gradient(Point x,double t) {
    auto grad=manufactured_gradient(x);
    for (auto& g:grad) g*=amp(t);
    return grad;
}
double manufactured_source(Point x,double t=0.,bool evolving=false) {
    const auto grad=scaled_gradient(x,t);
    const double rise=scaled_temperature(x,t)-baseline;
    double result=evolving ? (2.+.2*rise)*(.5+.5*t)*(manufactured_temperature(x)-baseline) : 0.;
    for (std::size_t i=0;i<3;++i)
        result-=amp(t)*dot(tensor_row(rise,i),curvature[i])+grad[i]*dot(k1[i],grad);
    return result;
}
double manufactured_outward_flux(Point x,std::size_t axis,int side,double t=0.) {
    return (side==0 ? 1. : -1.)*dot(tensor_row(scaled_temperature(x,t)-baseline,axis),
                                                     scaled_gradient(x,t));
}
struct SpatialResult {
    ErrorNorms3D errors;
    double max_budget{},max_exact_neumann_error{};
};
TransientHeat3DProblem mixed_problem(std::size_t n,bool evolving) {
    auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
    auto p=cube(std::move(box.mesh));
    p.time_dependent_source=[evolving](double x,double y,double z,double t) {
        return manufactured_source({x,y,z},evolving ? t : 0.,evolving);
    };
    const auto& mesh=p.diffusion.mesh;
    for (const auto& face:box.boundary_faces) {
        for (std::size_t axis=0;axis<3;++axis) for (int side=0;side<2;++side) {
            const auto on=[&](auto i) {
                const auto& node=mesh.nodes[i];
                return Point{node.x,node.y,node.z}[axis]==static_cast<double>(side);
            };
            if (!std::ranges::all_of(face,on)) continue;
            if (axis==0 && side==0) {
                p.time_dependent_dirichlet_faces.push_back({face,
                    [evolving](double x,double y,double z,double t) {
                        return scaled_temperature({x,y,z},evolving ? t : 0.);
                    }});
            } else if (axis==0) {
                p.time_dependent_robin_faces.push_back({face,
                    [evolving](double,double y,double,double t){return 3.+.25*y+(evolving ? t : 0.);},
                    [=](double x,double y,double z,double t) {
                        const Point point{x,y,z};
                        const double time=evolving ? t : 0.;
                        return scaled_temperature(point,time)-
                            manufactured_outward_flux(point,axis,side,time)/(3.+.25*y+time);
                    }});
            } else {
                p.time_dependent_neumann_faces.push_back({face,[=](double x,double y,double z,double t) {
                    return manufactured_outward_flux({x,y,z},axis,side,evolving ? t : 0.);
                }});
            }
        }
    }
    require(p.time_dependent_dirichlet_faces.size()==2*n*n &&
            p.time_dependent_robin_faces.size()==2*n*n &&
            p.time_dependent_neumann_faces.size()==8*n*n,"Incomplete mixed boundary");
    return p;
}
Field manufactured_initial(const TetrahedralMesh3D& mesh) {
    Field field;
    for (const auto& node:mesh.nodes) field.push_back(manufactured_temperature({node.x,node.y,node.z}));
    return field;
}
ErrorNorms3D manufactured_error(const TetrahedralMesh3D& mesh,const Field& field,double t) {
    return compute_error_norms_3d(mesh,field,{
        [t](double x,double y,double z){return scaled_temperature({x,y,z},t);},
        [t](double x,double y,double z){return scaled_gradient({x,y,z},t)[0];},
        [t](double x,double y,double z){return scaled_gradient({x,y,z},t)[1];},
        [t](double x,double y,double z){return scaled_gradient({x,y,z},t)[2];}});
}
SpatialResult stationary_mixed(std::size_t n,bool diagonal_only=false) {
    auto p=mixed_problem(n,false);
    const auto& mesh=p.diffusion.mesh;
    auto field=manufactured_initial(mesh);
    SpatialResult out;
    constexpr double step=1./32;
    for (std::size_t i=0;i<8;++i) {
        auto next=advance(p,field,static_cast<double>(i)*step,
                          static_cast<double>(i+1)*step,24,false,false,false,diagonal_only);
        require(next.has_value(),"Mixed nonlinear experiment did not converge");
        out.max_budget=std::max(out.max_budget,std::abs(next->budget-next->source-next->boundary));
        // Independent polynomial integrals from the Python reference at t=0.
        constexpr double exact_source=-11.209275;
        constexpr double exact_neumann_input=7.249233333333333;
        require(std::abs(next->source-step*exact_source)<2e-11,"Incorrect integrated source");
        out.max_exact_neumann_error=std::max(out.max_exact_neumann_error,
            std::abs(next->neumann-step*exact_neumann_input));
        field=std::move(next->field);
    }
    out.errors=manufactured_error(mesh,field,0.);
    return out;
}
// Independent tensor-product integration on the reference cube/faces,
// not the tetrahedral assembly or weak residual.
constexpr double offset=0.38729833462074168852;
constexpr Point gp{.5-offset,.5,.5+offset};
constexpr Point gw{5./18,4./9,5./18};
double reference_face_input(double t,std::size_t axis,int side) {
    double total=0.;
    for (std::size_t i=0;i<3;++i) for (std::size_t j=0;j<3;++j) {
        Point x{};
        x[axis]=static_cast<double>(side);
        std::size_t idx=0;
        for (std::size_t d=0;d<3;++d) if (d!=axis) x[d]=idx++==0 ? gp[i] : gp[j];
        total-=gw[i]*gw[j]*manufactured_outward_flux(x,axis,side,t);
    }
    return total;
}
// Check the physical constitutive flux recovered from the computed field,
// independently of the FE reaction and Robin/Neumann load balances.
std::array<double,6> constitutive_wall_rates(const TransientHeat3DProblem& p,
                                            const Field& field) {
    const auto material=fixture_material();
    ScalarDiffusion3DProblem diffusion;
    diffusion.mesh=p.diffusion.mesh;
    for (const auto& cell:diffusion.mesh.elements)
        diffusion.cell_diffusivity_tensors.push_back(material.conductivity(mean(field,cell)));
    std::vector<BoundaryFace3D> faces;
    std::vector<int> tags;
    const auto add=[&](const auto& boundary, int first_axis, int last_axis){
        for (const auto& face:boundary) {
            const auto& indices=face.face;
            bool found=false;
            for (int axis=first_axis;axis<=last_axis;++axis) for (int side=0;side<2;++side) {
                const auto on=[&](auto i){
                    const auto& v=diffusion.mesh.nodes[i];
                    return Point{v.x,v.y,v.z}[static_cast<std::size_t>(axis)]==side;
                };
                if (!std::ranges::all_of(indices,on)) continue;
                faces.push_back(indices);
                tags.push_back(2*axis+side);
                found=true;
            }
            require(found,"Cannot identify exterior wall");
        }
    };
    add(p.time_dependent_dirichlet_faces,0,0);
    add(p.time_dependent_robin_faces,0,0);
    add(p.time_dependent_neumann_faces,1,2);
    const auto cell_flux=evaluate_p1_tetrahedral_flux_3d(diffusion,field);
    const auto walls=evaluate_tagged_boundary_flux_3d(diffusion.mesh,faces,tags,cell_flux);
    require(walls.size()==6,"Constitutive flux did not cover all six walls");
    std::array<double,6> result{};
    for (const auto& wall:walls) {
        require(std::abs(wall.area-1.)<1e-12,"Incorrect unit-cube wall area");
        result.at(static_cast<std::size_t>(wall.physical_tag))=wall.outward_heat_rate;
    }
    return result;
}
double reference_source_input(double t) {
    double total=0.;
    for (std::size_t i=0;i<3;++i) for (std::size_t j=0;j<3;++j) for (std::size_t k=0;k<3;++k)
        total+=gw[i]*gw[j]*gw[k]*manufactured_source({gp[i],gp[j],gp[k]},t,true);
    return total;
}
// Exact spatial integration of the quadratic H(T_h) on a uniform cube's
// P1 tetrahedra. Independently measures the variance term which the cell
// average approximation omits; it is NOT the witness's assembled storage.
double pointwise_energy(const TetrahedralMesh3D& mesh,const Field& field) {
    long double total=0.;
    for (const auto& cell:mesh.elements) {
        long double sum=0.,squares=0.;
        for (auto id:cell) {
            const auto d=static_cast<long double>(field.at(id))-baseline;
            sum+=d;
            squares+=d*d;
        }
        total+=.5L*sum+.005L*(sum*sum+squares);
    }
    return static_cast<double>(total/mesh.elements.size());
}
struct TransientResult {
    ErrorNorms3D errors;
    std::size_t accepted{}, rejected{};
    double budget{}, source{}, neumann{}, robin{}, dirichlet{}, pointwise_gap{};
    std::array<double,6> wall_error{};
};
TransientResult transient_mixed(std::size_t n,double tolerance,bool pointwise) {
    auto p=mixed_problem(n,true);
    if (pointwise) {
        p.cell_volumetric_capacity.clear();
        p.nodal_volumetric_capacity.assign(p.diffusion.mesh.nodes.size(),2.);
    }
    const auto& mesh=p.diffusion.mesh;
    const auto initial=manufactured_initial(mesh);
    TransientResult out;
    double signed_robin=0.,signed_dirichlet=0.,elapsed=0.;
    long double total_energy=0.;
    auto study=adaptive(p,initial,tolerance,[&](const Trial& v,double dt,double now){
        require(now>elapsed && now-elapsed==dt,"Probe received a rejected or out-of-order half step");
        elapsed=now;
        const auto exact_source=dt*reference_source_input(now);
        const auto exact_robin=dt*reference_face_input(now,0,1);
        const auto exact_dirichlet=dt*reference_face_input(now,0,0);
        double exact_neumann=0.;
        for (std::size_t a=1;a<3;++a) for (int side=0;side<2;++side)
            exact_neumann+=dt*reference_face_input(now,a,side);
        out.budget=std::max(out.budget,std::abs(v.budget-v.source-v.boundary));
        total_energy+=static_cast<long double>(v.source)+v.boundary;
        out.source+=std::abs(v.source-exact_source);
        out.neumann+=std::abs(v.neumann-exact_neumann);
        signed_robin+=v.robin-exact_robin;
        signed_dirichlet+=v.dirichlet-exact_dirichlet;
    });
    require(elapsed==horizon && study.time==horizon && study.accepted>0,
            "Adaptive accepted ledger does not reach final time");
    out.errors=manufactured_error(mesh,study.field,horizon);
    if (pointwise) {
        const auto rates=constitutive_wall_rates(p,study.field);
        for (std::size_t wall=0;wall<rates.size();++wall) {
            const auto exact_outward=-reference_face_input(horizon,wall/2,static_cast<int>(wall%2));
            require(rates[wall]*exact_outward>0.,"Raw physical wall flux has incorrect sign");
            out.wall_error[wall]=std::abs(rates[wall]-exact_outward);
        }
    }
    out.accepted=study.accepted;
    out.rejected=study.rejected;
    out.robin=std::abs(signed_robin);
    out.dirichlet=std::abs(signed_dirichlet);
    out.pointwise_gap=std::abs(pointwise_energy(mesh,study.field)-pointwise_energy(mesh,initial)-
                               static_cast<double>(total_energy));
    return out;
}
// For spatially uniform heating H(T)=6t+3t². On an outer grid of
// width h each accepted production trial advances by two BE steps h/2.
// The signed enthalpy defect is exactly 3*(h/2)^2 per half step, while
// comparing the single wide step against the fine pair predicts the
// nodal temporal estimator with the closed-form inverse H.
void production_time_order() {
    auto p=cube(2);
    p.diffusion.cell_diffusivity_tensors.clear();
    p.cell_volumetric_capacity.clear();
    const Field initial(p.diffusion.mesh.nodes.size(),baseline);
    std::optional<double> previous;
    for (const auto count:{8u,16u,32u}) {
        const auto width=horizon/count;
        p.initial_temperature=initial;
        double max_estimator_error=0.,max_ledger_error=0.;
        for (unsigned k=0;k<count;++k) {
            NonlinearHeatStep3DOptions options;
            options.start_time=k*width;
            options.time_step=width;
            const auto start_H=6*options.start_time+3*options.start_time*options.start_time
                               +3*(2*k)*(width/2)*(width/2);
            const auto end=(k+1)*width;
            const auto middle=end-width/2;
            const auto first_H=start_H+width/2*(6+6*middle);
            const auto fine_H=first_H+width/2*(6+6*end);
            const auto wide_H=start_H+width*(6+6*end);
            const auto estimated=temperature_from_enthalpy(wide_H)-temperature_from_enthalpy(fine_H);
            auto trial=try_adaptive_nonlinear_heat_step_3d(p,fixture_material(),0.02,options);
            require(trial.status==NonlinearHeatAdaptiveStatus3D::Accepted && trial.time==end &&
                    trial.first_half && trial.second_half && trial.estimated_error_kelvin,
                    "Prescribed-grid trial did not accept both half steps");
            max_estimator_error=std::max(max_estimator_error,
                std::abs(*trial.estimated_error_kelvin-estimated));
            const std::array predicted{first_H,fine_H}, old{start_H,first_H};
            const std::array accepted{&*trial.first_half,&*trial.second_half};
            for (std::size_t i=0;i<2;++i) {
                const auto& a=*accepted[i];
                require(a.frozen_diagnostics.has_value(),"Accepted half step has no ledger");
                require(difference(a.temperature,Field(initial.size(),temperature_from_enthalpy(predicted[i])))<2e-8,
                        "Production fine state diverges from discrete enthalpy inversion");
                const auto& ledger=*a.frozen_diagnostics;
                max_ledger_error=std::max({max_ledger_error,
                    std::abs(ledger.source_energy-(predicted[i]-old[i])),
                    std::abs(enthalpy(a.temperature.front())-old[i]-ledger.source_energy)});
                require(ledger.neumann_energy==0. && ledger.robin_energy==0. && ledger.dirichlet_energy==0.,
                        "Production insulated step exchanged heat through walls");
            }
            if (k==0) {
                const auto rejected=try_adaptive_nonlinear_heat_step_3d(p,fixture_material(),estimated/2,options);
                require(rejected.status==NonlinearHeatAdaptiveStatus3D::TemporalError &&
                        rejected.time==options.start_time && !rejected.first_half && !rejected.second_half &&
                        p.initial_temperature==initial && rejected.suggested_time_step<width,
                        "Temporal rejection did not preserve the accepted field and ledger");
            }
            p.initial_temperature=std::move(trial.second_half->temperature);
        }
        const auto error=difference(p.initial_temperature,Field(initial.size(),exact(horizon)));
        const auto order=previous ? std::log2(*previous/error) : 0.;
        require(max_estimator_error<4e-8 && max_ledger_error<4e-8 &&
                (!previous || (order>.98 && order<1.02)), "Production time order/estimator gate failed");
        std::cout<<"production_uniform_outer_trials="<<count<<",accepted_half_steps="<<2*count
                 <<",width_s="<<width<<",continuum_linf_K="<<error<<",order="<<order
                 <<",max_estimator_error_K="<<max_estimator_error<<",max_ledger_error_J="<<max_ledger_error
                 <<",temporal_rejection_control=pass\n";
        previous=error;
    }
}
} // namespace

int main() try {
    auto p=cube(2);
    const Field initial(p.diffusion.mesh.nodes.size(),baseline);
    const auto loose=adaptive(p,initial,2e-3),tight=adaptive(p,initial,1.25e-4);
    const Field reference(initial.size(),exact(horizon));
    const auto el=difference(loose.field,reference),et=difference(tight.field,reference);
    require(loose.time==horizon && tight.time==horizon && loose.rejected>0 &&
            tight.rejected>loose.rejected && tight.accepted>loose.accepted,
            "Adaptive experiment did not distinguish tolerances");
    require(et<.4*el && et<.01,"Tighter time control did not improve exact temperature");
    for (const auto* s:{&loose,&tight}) {
        // Integral of the prescribed linear-in-time source plus the exact
        // right-endpoint quadrature bias of the accepted half-step grid.
        const auto discrete=6*horizon+3*horizon*horizon+3*s->sum_substep_width_squared;
        require(std::abs(s->deposited-discrete)<2e-12 &&
                difference(s->field,Field(initial.size(),temperature_from_enthalpy(discrete)))<2e-9,
                "Mismatch against independently predicted discrete enthalpy");
        require(std::abs(s->deposited-s->enthalpy_change)<2e-8 &&
                std::abs(enthalpy(s->field.front())-s->enthalpy_change)<2e-8 &&
                difference(s->field,Field(initial.size(),s->field.front()))<2e-9,
                "Accepted enthalpy or uniformity mismatch");
    }
    double uniform_mesh_difference=0.;
    for (const auto n:{1u,4u}) {
        auto alternate=cube(n);
        const Field reference_initial(alternate.diffusion.mesh.nodes.size(),baseline);
        auto study=adaptive(alternate,reference_initial,1.25e-4);
        require(study.accepted==tight.accepted && study.rejected==tight.rejected,
                "The uniform mode changed the time-step decisions across meshes");
        uniform_mesh_difference=std::max(uniform_mesh_difference,
            difference(study.field,Field(study.field.size(),tight.field.front())));
    }
    require(uniform_mesh_difference<2e-9,"Uniform storage varied across grids");
    require(!advance(p,initial,0,horizon,1),"A one-iteration nonlinear trial advanced");
    for (const auto bad:{0,1}) {
        bool rejected=false;
        try { (void)advance(p,initial,0,horizon,24,bad==0,bad==1); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"Invalid capacity or tensor was not rejected");
    }
    require(difference(initial,Field(initial.size(),baseline))==0.,"A failed trial changed accepted input");
    std::cout<<std::setprecision(16)
             <<"uniform_enthalpy_cells="<<p.diffusion.mesh.elements.size()
             <<",loose_accepted="<<loose.accepted<<",loose_rejected="<<loose.rejected
             <<",loose_exact_error_K="<<el<<",tight_accepted="<<tight.accepted
             <<",tight_rejected="<<tight.rejected<<",tight_exact_error_K="<<et
             <<",tight_budget_error_J="<<std::abs(tight.deposited-tight.enthalpy_change)
             <<",tight_max_closure_J="<<tight.max_closure
             <<",uniform_cross_mesh_error_K="<<uniform_mesh_difference<<'\n';
    std::optional<ErrorNorms3D> previous;
    for (const auto n:{2u,4u,8u}) {
        const auto witness=stationary_mixed(n);
        const auto& e=witness.errors;
        const double l2_order=previous ? std::log2(previous->l2/e.l2) : 0.;
        const double h1_order=previous ? std::log2(previous->h1_seminorm/e.h1_seminorm) : 0.;
        std::cout<<"stationary_mixed_cells="<<6*n*n*n<<",l2_K="<<e.l2
                 <<",h1_semi_K_per_m="<<e.h1_seminorm<<",l2_order="<<l2_order
                 <<",h1_order="<<h1_order<<",max_cell_average_budget_J="<<witness.max_budget
                 <<",max_neumann_error_J="<<witness.max_exact_neumann_error<<'\n';
        if (previous) require(l2_order>1.6 && h1_order>.8,"Mixed refinement below expected rate");
        require(witness.max_exact_neumann_error<2e-10,"Incorrect integrated Neumann flux");
        previous=e;
    }
    production_time_order();
    const auto diagonal=stationary_mixed(8,true);
    require(diagonal.errors.l2>4*previous->l2,"Diagonal-only control was not distinguished");
    std::cout<<"diagonal_only_l2_K="<<diagonal.errors.l2<<'\n';
    std::optional<TransientResult> coarse_mixed,standard_mixed;
    for (const auto n:{2u,4u,8u}) {
        const auto v=transient_mixed(n,3.e-3,true);
        std::cout<<"transient_mixed_cells="<<6*n*n*n<<",steps="<<v.accepted<<",rejected="<<v.rejected
                 <<",l2_K="<<v.errors.l2<<",h1_semi_K_per_m="<<v.errors.h1_seminorm
                 <<",max_cell_average_budget_J="<<v.budget<<",abs_source_error_J="<<v.source
                 <<",abs_neumann_error_J="<<v.neumann<<",net_robin_error_J="<<v.robin
                 <<",net_dirichlet_reaction_error_J="<<v.dirichlet
                 <<",pointwise_storage_gap_J="<<v.pointwise_gap<<'\n';
        require(v.rejected>0 && v.budget<2e-9 && v.source<2e-5 && v.neumann<2e-10 &&
                v.robin<.05 && v.dirichlet<.05 && v.pointwise_gap<2e-9,"Transient mixed physical gate");
        if (coarse_mixed) {
            require(v.errors.l2<.65*coarse_mixed->errors.l2 &&
                    v.errors.h1_seminorm<.7*coarse_mixed->errors.h1_seminorm &&
                    v.robin<coarse_mixed->robin,"Transient mixed refinement failed");
            for (std::size_t wall=0;wall<v.wall_error.size();++wall)
                require(v.wall_error[wall]<.7*coarse_mixed->wall_error[wall],
                        "Integrated raw physical flux did not improve on a wall");
        }
        std::cout<<"transient_raw_wall_flux_cells="<<6*n*n*n;
        for (std::size_t i=0;i<v.wall_error.size();++i)
            std::cout<<",wall_"<<i<<"_abs_error_W="<<v.wall_error[i];
        std::cout<<'\n';
        if (n==8)
            require(*std::ranges::max_element(v.wall_error)<.55,
                    "Finest raw wall flux exceeded the fixture-specific bound");
        coarse_mixed=v;
        if (n==4) standard_mixed=v;
    }
    const auto tight_mixed=transient_mixed(4,7.5e-4,true);
    std::cout<<"mixed_tight_n4_steps="<<tight_mixed.accepted<<",rejected="<<tight_mixed.rejected
             <<",l2_K="<<tight_mixed.errors.l2<<",h1_semi_K_per_m="<<tight_mixed.errors.h1_seminorm<<'\n';
    require(tight_mixed.accepted>standard_mixed->accepted &&
            tight_mixed.errors.l2<standard_mixed->errors.l2 &&
            tight_mixed.neumann<2e-10 && tight_mixed.budget<2e-9,
            "Mixed time-tolerance refinement failed");
    const auto cell_control=transient_mixed(8,3.e-3,false);
    require(cell_control.pointwise_gap>1e-5,"Cell-average negative control missed the pointwise defect");
    std::cout<<"cell_average_control_pointwise_gap_J="<<cell_control.pointwise_gap<<'\n';
} catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
