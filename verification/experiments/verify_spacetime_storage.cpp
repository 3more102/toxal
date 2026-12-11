#include "toxal/fem/adaptive_heat_3d.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <string_view>
#include <utility>

namespace {
using namespace toxal::fem;
constexpr double tolerance = 2e-8;
double temperature(double t) { return 2. + t; }
enum class StorageCase { local, averaged, quadratic_default, quadratic_cubic };
double storage(double t, bool quadratic) {
    return quadratic ? ((4. + t)/3.)*temperature(t) : (1.5 + .375*t)*temperature(t);
}

void check(bool ok, const char* description) {
    if (!ok) throw std::runtime_error(description);
}

double run(unsigned n, bool adaptive, StorageCase kind) {
    const bool averaged_capacity=kind==StorageCase::averaged;
    const bool cubic=kind==StorageCase::quadratic_cubic;
    const bool quadratic=cubic || kind==StorageCase::quadratic_default;
    auto box = make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n);
    TransientHeat3DProblem p;
    p.diffusion.mesh = std::move(box.mesh);
    const auto nodes = p.diffusion.mesh.nodes.size();
    const auto cells = p.diffusion.mesh.elements.size();
    p.diffusion.cell_diffusivity.assign(cells,.1);
    p.initial_temperature.assign(nodes,temperature(0.));
    p.time_dependent_volumetric_capacity = [averaged_capacity,quadratic](double x,double y,double,double t) {
        if (quadratic) return 1. + x*x + .25*t*(1.+y*y);
        return averaged_capacity ? 1.5 + .375*t : 1. + x + .25*t*(1.+y);
    };
    p.time_dependent_source = [quadratic](double x,double y,double,double t) {
        if (quadratic) return 1. + x*x + .25*(1.+y*y)*(2.+2.*t);
        return 1. + x + .25*(1.+y)*(2.+2.*t);
    };
    if (cubic) p.capacity_quadrature = TransientHeatCapacityQuadrature3D::DegreeThree;
    p.source_quadrature = TransientHeatSourceQuadrature3D::DegreeThree;
    double max_field=0., max_balance=0., max_storage=0., max_source=0., previous=0.;
    std::size_t frames=0, rejected=0;
    std::vector<double> published_times;
    auto field = [&](std::size_t i,double t,const auto& values) {
        check(i==frames+1 && values.size()==nodes,"unexpected field publication");
        ++frames;
        published_times.push_back(t);
        for (const double v:values) {
            check(std::isfinite(v),"nonfinite temperature");
            max_field=std::max(max_field,std::abs(v-temperature(t)));
        }
    };
    auto budget = [&](const auto& row) {
        const double t=row.time, increment=storage(t,quadratic)-storage(previous,quadratic);
        check(t>previous && row.neumann_energy==0. && row.robin_energy==0. &&
              row.dirichlet_energy==0.,"expected increasing time and insulated boundary");
        check(std::isfinite(row.heat_content) && std::isfinite(row.source_energy) &&
              std::isfinite(row.balance_residual),"nonfinite energy");
        max_storage=std::max(max_storage,std::abs(row.heat_content-storage(t,quadratic)));
        max_source=std::max(max_source,std::abs(row.source_energy-increment));
        max_balance=std::max(max_balance,std::abs(row.balance_residual));
        previous=t;
    };
    const auto start=std::chrono::steady_clock::now();
    if (adaptive) {
        AdaptiveHeat3DOptions opt;
        opt.initial_step=.125;
        opt.max_step=.375;
        opt.absolute_tolerance=1e-7;
        opt.relative_tolerance=0.;
        opt.solver_options.relative_tolerance=1e-13;
        opt.on_step=[&](std::size_t i,double t,const auto& values) {
            if (i!=0) field(i,t,values);
        };
        const auto result=solve_adaptive_heat_3d(p,opt);
        for (const auto& row:result.diagnostics) budget(row);
        rejected=result.rejected_steps;
        check(result.final_time==1. && frames==result.accepted_steps &&
              frames>=3 && result.diagnostics.size()==frames &&
              !result.attempts.empty() && result.attempts.back().accepted,
              "wrong adaptive history");
        check(published_times.front()==.125 && published_times.back()==1. &&
              std::adjacent_find(published_times.begin(),published_times.end(),
                  [](double a,double b) { return a>=b; }) == published_times.end() &&
              published_times[1]-published_times[0] != published_times[0],
              "adaptive test did not exercise unequal advancing steps");
        for (std::size_t i=0;i<frames;++i) {
            check(result.diagnostics[i].time==published_times[i],
                  "adaptive fields and energy diagnostics diverged");
        }
    } else {
        TransientHeat3DOptions opt;
        opt.scheme=TransientHeat3DScheme::CrankNicolson;
        opt.time_step=.25;
        opt.steps=4;
        opt.retain_step_solutions=false;
        opt.solver_options.relative_tolerance=1e-13;
        opt.on_accepted_step=[&](std::size_t i,const auto& values,const auto& row,const auto& solve) {
            check(solve.converged,"fixed solve did not converge");
            field(i,row.time,values);
            budget(row);
        };
        const auto result=solve_transient_heat_3d(p,opt);
        check(frames==4 && result.final_time==1.,"wrong fixed history");
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(previous==1. && max_balance<tolerance && max_storage<tolerance &&
          max_source<tolerance,"closed-form heat ledger failed");
    if (kind!=StorageCase::quadratic_default) {
        check(averaged_capacity ? max_field>.01 : max_field<tolerance,
              "independent field oracle did not distinguish the capacity model");
    }
    const char* label=cubic?"quadratic_cubic":quadratic?"quadratic_default":
        averaged_capacity?"averaged":"local";
    if (!averaged_capacity) check(rejected==0,"unexpected rejection for exact CN storage");
    std::cout<<std::setprecision(17)<<n<<','<<cells<<','<<nodes<<','
             <<(adaptive?"adaptive":"fixed")<<','<<label<<','
             <<frames<<','<<rejected<<','<<max_field<<','<<max_storage<<','<<max_source<<','
             <<max_balance<<','<<elapsed<<'\n';
    return max_field;
}
double time_capacity(double t) { return 1.+.25*t*t; }
double physical_energy(double t) { return (4./3.)*time_capacity(t)*temperature(t); }

TransientHeat3DProblem make_temporal_problem(unsigned n, double origin=0.) {
    auto box=make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n);
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(box.mesh);
    p.diffusion.cell_diffusivity.assign(p.diffusion.mesh.elements.size(),.1);
    p.initial_temperature.assign(p.diffusion.mesh.nodes.size(),2.);
    p.time_dependent_volumetric_capacity=[origin](double x,double,double,double t) {
        return (1.+x*x)*time_capacity(t-origin);
    };
    p.time_dependent_source=[origin](double x,double,double,double t) {
        const double u=t-origin;
        return (1.+x*x)*(1.+u+.75*u*u);
    };
    p.capacity_quadrature=TransientHeatCapacityQuadrature3D::DegreeThree;
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    return p;
}

// The composite trapezoid error supplies an independent reference even
// with intentionally nonzero temporal truncation error.
double run_temporal(unsigned n, unsigned steps) {
    const auto p=make_temporal_problem(n);
    const auto nodes=p.diffusion.mesh.nodes.size();
    const auto cells=p.diffusion.mesh.elements.size();
    TransientHeat3DOptions o;
    o.scheme=TransientHeat3DScheme::CrankNicolson;
    const double dt=1./steps;
    o.time_step=dt;
    o.steps=steps;
    o.retain_step_solutions=false;
    o.solver_options.relative_tolerance=1e-13;
    std::size_t frames=0;
    double field_error=0., discrete_error=0., energy_error=0., source_error=0., balance=0.;
    o.on_accepted_step=[&](std::size_t i,const auto& values,const auto& row,const auto& cg) {
        const double t=static_cast<double>(i)*dt;
        check(cg.converged && row.time==t && i==frames+1 && values.size()==nodes,
              "invalid temporal witness step");
        ++frames;
        const double offset=.125*t*dt*dt/time_capacity(t);
        for (double value:values) {
            check(std::isfinite(value),"nonfinite temporal field");
            discrete_error=std::max(discrete_error,std::abs(value-temperature(t)-offset));
            if (i==steps) field_error=std::max(field_error,std::abs(value-temperature(t)));
        }
        check(row.neumann_energy==0. && row.robin_energy==0. && row.dirichlet_energy==0. &&
              std::isfinite(row.heat_content) && std::isfinite(row.source_energy) &&
              std::isfinite(row.balance_residual),"invalid temporal energy ledger");
        energy_error=std::max(energy_error,
            std::abs(row.heat_content-physical_energy(t)-t*dt*dt/6.));
        source_error=std::max(source_error,std::abs(row.source_energy-
            (physical_energy(t)-physical_energy(t-dt)+dt*dt*dt/6.)));
        balance=std::max(balance,std::abs(row.balance_residual));
    };
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_transient_heat_3d(p,o);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(frames==steps && r.final_time==1. && discrete_error<tolerance &&
          energy_error<tolerance && source_error<tolerance && balance<tolerance,
          "analytical CN truncation or energy check failed");
    check(std::abs(field_error-.1*dt*dt)<tolerance,
          "measured final field did not match predicted CN error");
    std::cout<<std::setprecision(17)<<n<<','<<cells<<','<<nodes<<','<<steps<<','<<dt<<','
             <<field_error<<','<<discrete_error<<','<<energy_error<<','<<source_error<<','
             <<balance<<','<<elapsed<<'\n';
    return field_error;
}
double run_temporal_adaptive(unsigned n, double atol) {
    const auto p=make_temporal_problem(n);
    const auto nodes=p.diffusion.mesh.nodes.size();
    const auto cells=p.diffusion.mesh.elements.size();
    AdaptiveHeat3DOptions o;
    o.initial_step=.5;
    o.max_step=.5;
    o.absolute_tolerance=atol;
    o.relative_tolerance=0.;
    o.solver_options.relative_tolerance=1e-13;
    struct Frame { double t, low, high; };
    std::vector<Frame> frames;
    o.on_step=[&](std::size_t i,double t,const auto& values) {
        check(i==frames.size() && values.size()==nodes &&
              std::all_of(values.begin(),values.end(),[](double x){return std::isfinite(x);}),
              "invalid adaptive field publication");
        const auto [lo,hi]=std::minmax_element(values.begin(),values.end());
        frames.push_back({t,*lo,*hi});
    };
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_adaptive_heat_3d(p,o);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(r.final_time==1. && !r.attempts.empty() && !r.attempts.front().accepted &&
          r.rejected_steps>0 && frames.size()==r.accepted_steps+1 &&
          r.diagnostics.size()==r.accepted_steps && r.substep_solvers.size()==2*r.accepted_steps &&
          frames.front().t==0. && frames.front().low==2. && frames.front().high==2.,
          "invalid adaptive trial history");
    double accumulated=0.,t=0.,mass_error=0.,source_error=0.,field_error=0.,balance=0.,estimator_error=0.;
    std::size_t i=0, rejected=0;
    for (const auto& trial:r.attempts) {
        check(trial.start_time==t && trial.attempted_step>0.,"rejected trial advanced the clock");
        const double dt=trial.attempted_step, next=t+dt;
        const double local=dt*dt*dt/32.;
        const double expected=local/(atol*time_capacity(next));
        check(std::isfinite(trial.normalized_error) &&
              std::abs(trial.normalized_error-expected)<2e-6 &&
              (trial.normalized_error<=1.)==trial.accepted &&
              (expected<=1.)==trial.accepted,"adaptive estimate disagrees with the analytic defect");
        estimator_error=std::max(estimator_error,std::abs(trial.normalized_error-expected));
        if (!trial.accepted) {
            ++rejected;
            continue;
        }
        check(i<r.diagnostics.size(),"more accepted attempts than energy rows");
        const auto& row=r.diagnostics[i];
        const auto& frame=frames[i+1];
        check(r.substep_solvers[2*i].converged && r.substep_solvers[2*i+1].converged &&
              std::abs(frame.t-next)<1e-14 && std::abs(row.time-next)<1e-14 &&
              row.neumann_energy==0. && row.dirichlet_energy==0. && row.robin_energy==0. &&
              std::isfinite(row.heat_content) && std::isfinite(row.source_energy) &&
              std::isfinite(row.balance_residual),"accepted frame and ledger do not match");
        accumulated+=local;
        const auto tau=temperature(next)+accumulated/time_capacity(next);
        mass_error=std::max(mass_error,std::abs(row.heat_content-physical_energy(next)-(4./3.)*accumulated));
        source_error=std::max(source_error,std::abs(row.source_energy-
            (physical_energy(next)-physical_energy(t)+(4./3.)*local)));
        field_error=std::max({field_error,std::abs(frame.low-tau),std::abs(frame.high-tau)});
        balance=std::max(balance,std::abs(row.balance_residual));
        t=frame.t;
        ++i;
    }
    check(t==1. && i==r.accepted_steps && rejected==r.rejected_steps &&
          mass_error<tolerance && source_error<tolerance && field_error<tolerance && balance<tolerance,
          "accepted half-step ledger disagrees with analytical replay");
    const double endpoint_error=frames.back().high-temperature(1.);
    check(endpoint_error>0. &&
          std::abs(endpoint_error-accumulated/time_capacity(1.))<tolerance,
          "wrong sign or magnitude of the accepted physical trajectory error");
    std::cout<<std::setprecision(17)<<n<<','<<cells<<','<<nodes<<','<<atol<<','<<i<<','<<rejected<<','
             <<endpoint_error<<','<<field_error<<','<<mass_error<<','<<source_error<<','
             <<balance<<','<<estimator_error<<','<<elapsed<<'\n';
    return endpoint_error;
}
// Use a 1 s clock bin: a five-second macro-step rounds its midpoint
// onto the two- or three-second tick. Exact quadratic integration of
// the two unequal trapezoids is the independent half-pair reference.
double run_rounded_capacity(unsigned n, bool rounded) {
    const double origin=rounded ? 0x1p52 : 0.;
    const auto p=make_temporal_problem(n,origin);
    const auto nodes=p.diffusion.mesh.nodes.size();
    const auto cells=p.diffusion.mesh.elements.size();
    const double half_cubes=rounded ? 35. : 31.25;
    const double local=half_cubes/8.;
    const double energy_defect=(4./3.)*local;
    AdaptiveHeat3DOptions o;
    o.start_time=origin;
    o.end_time=origin+15.;
    o.initial_step=o.max_step=5.;
    o.min_step=1.;
    o.absolute_tolerance=1.;
    o.relative_tolerance=0.;
    o.solver_options.relative_tolerance=1e-13;
    std::size_t frames=0;
    double field=0.,storage_error=0.,source_error=0.,estimator=0.,balance=0.,endpoint=0.;
    o.on_step=[&](std::size_t i,double t,const auto& values) {
        const double expected_time=5.*static_cast<double>(i);
        const double reference=temperature(expected_time)+static_cast<double>(i)*local/time_capacity(expected_time);
        check(i==frames && t-origin==expected_time && values.size()==nodes,
              "invalid rounded-clock publication");
        ++frames;
        for (const double v:values) {
            check(std::isfinite(v),"invalid rounded-clock field");
            field=std::max(field,std::abs(v-reference));
        }
        endpoint=values.front();
    };
    const auto start=std::chrono::steady_clock::now();
    const auto r=solve_adaptive_heat_3d(p,o);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(r.final_time==o.end_time && r.accepted_steps==3 && r.rejected_steps==0 && frames==4 &&
          r.substep_solvers.size()==6 && r.attempts.size()==3 && r.diagnostics.size()==3,
          "wrong rounded-clock history");
    for (std::size_t i=0;i<3;++i) {
        const auto t=5.*static_cast<double>(i+1);
        const auto& a=r.attempts[i];
        const auto& row=r.diagnostics[i];
        check(a.accepted && a.start_time-origin==t-5. && a.attempted_step==5. && row.time-origin==t &&
              r.substep_solvers[2*i].converged && r.substep_solvers[2*i+1].converged &&
              row.neumann_energy==0. && row.dirichlet_energy==0. && row.robin_energy==0. &&
              std::isfinite(row.heat_content) && std::isfinite(row.source_energy) &&
              std::isfinite(row.balance_residual) && std::isfinite(a.normalized_error),
              "invalid rounded-clock witness row");
        estimator=std::max(estimator,std::abs(a.normalized_error-local/time_capacity(t)));
        storage_error=std::max(storage_error,
            std::abs(row.heat_content-physical_energy(t)-static_cast<double>(i+1)*energy_defect));
        source_error=std::max(source_error,
            std::abs(row.source_energy-(physical_energy(t)-physical_energy(t-5.)+energy_defect)));
        balance=std::max(balance,std::abs(row.balance_residual));
    }
    check(std::max({field,storage_error,source_error,estimator,balance})<tolerance,
          "rounded-clock replay disagrees with the exact unequal-step reference");
    std::cout<<std::setprecision(17)<<n<<','<<cells<<','<<nodes<<','<<(rounded?"rounded":"ordinary")<<','
             <<endpoint<<','<<field<<','<<storage_error<<','<<source_error<<','<<estimator<<','
             <<balance<<','<<seconds<<'\n';
    return endpoint;
}
} // namespace

int main(int argc,char** argv) {
    try {
        const std::string_view mode=argc>=2 ? argv[1] : "compact";
        if (argc==3 && mode=="temporal-rounded") {
            const std::string_view size=argv[2];
            check(size=="compact" || size=="larger","invalid rounded temporal mesh size");
            const unsigned n=size=="larger" ? 32U : 8U;
            const auto ordinary=run_rounded_capacity(n,false);
            const auto rounded=run_rounded_capacity(n,true);
            check(std::abs(rounded-ordinary-3.*(35.-31.25)/(8.*time_capacity(15.)))<tolerance,
                  "ordinary and rounded temporal paths failed to separate");
            return 0;
        }
        if (argc==3 && mode=="temporal-adaptive") {
            const std::string_view size=argv[2];
            check(size=="compact" || size=="larger","invalid adaptive temporal mesh size");
            const unsigned n=size=="larger" ? 32U : 8U;
            const auto loose=run_temporal_adaptive(n,2e-4);
            const auto tight=run_temporal_adaptive(n,2e-5);
            check(tight<loose/2.,"tighter local control did not reduce physical endpoint error");
            return 0;
        }
        if (argc==3 && mode=="temporal") {
            const std::string_view size=argv[2];
            check(size=="compact" || size=="larger","invalid temporal mesh size");
            const unsigned n=size=="larger" ? 32U : 8U;
            const double coarse=run_temporal(n,4);
            const double middle=run_temporal(n,8);
            const double fine=run_temporal(n,16);
            check(std::abs(coarse/middle-4.)<1e-5 && std::abs(middle/fine-4.)<1e-5,
                  "temporal second-order convergence failed");
            return 0;
        }
        if (argc==3 && mode=="quadratic") {
            const std::string_view size=argv[2];
            check(size=="compact" || size=="medium" || size=="larger","invalid quadratic mesh size");
            const unsigned n=size=="larger" ? 32U : size=="medium" ? 16U : 8U;
            const double base=run(n,false,StorageCase::quadratic_default);
            const double exact=run(n,false,StorageCase::quadratic_cubic);
            run(n,true,StorageCase::quadratic_cubic);
            check(base>100.*exact && base>1e-9,"quadratic control did not separate quadratures");
            return 0;
        }
        check(argc<=2 && (mode=="compact" || mode=="medium" || mode=="larger"),
              "usage: WITNESS [compact|medium|larger]");
        const unsigned n=mode=="larger" ? 32U : mode=="medium" ? 16U : 8U;
        run(n,false,StorageCase::local);
        run(n,true,StorageCase::local);
        run(n,false,StorageCase::averaged);
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
