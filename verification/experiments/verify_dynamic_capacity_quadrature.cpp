#include "toxal/fem/adaptive_heat_3d.hpp"
#include "dynamic_capacity_quadrature_fixture.hpp"

#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace thermal_capacity_witness;
constexpr double tolerance = 2e-8;

double run(unsigned n, bool cubic, bool dynamic_k, bool adaptive) {
    const auto p=make_problem(n,cubic,dynamic_k);
    const auto& mesh=p.diffusion.mesh;
    double max_field=0., max_storage=0., max_source=0., max_balance=0., previous=0.;
    std::size_t frames=0;
    std::uint64_t field_hash=0xcbf29ce484222325ULL;
    const auto check_field=[&](std::size_t i,double time,const auto& values) {
        require(i==frames+1 && values.size()==mesh.nodes.size(),"wrong frame indexing");
        ++frames;
        for (std::size_t j=0;j<values.size();++j) {
            require(std::isfinite(values[j]),"nonfinite temperature");
            max_field=std::max(max_field,std::abs(values[j]-temperature(mesh.nodes[j].x,time)));
            const auto bits=std::bit_cast<std::uint64_t>(values[j]);
            for (unsigned byte=0;byte<8;++byte) {
                field_hash ^= (bits>>(8*byte))&0xffULL;
                field_hash *= 0x100000001b3ULL;
            }
        }
    };
    const auto check_budget=[&](const auto& row) {
        const double t=row.time;
        require(t>previous && std::abs(row.neumann_energy)<tolerance &&
                row.robin_energy==0. && row.dirichlet_energy==0.,"wrong boundary energy");
        require(std::isfinite(row.heat_content) && std::isfinite(row.source_energy) &&
                std::isfinite(row.balance_residual),"nonfinite budget");
        max_storage=std::max(max_storage,std::abs(row.heat_content-stored_energy(t)));
        max_source=std::max(max_source,std::abs(row.source_energy-(stored_energy(t)-stored_energy(previous))));
        max_balance=std::max(max_balance,std::abs(row.balance_residual));
        previous=t;
    };
    const auto start=std::chrono::steady_clock::now();
    if (adaptive) {
        AdaptiveHeat3DOptions o;
        o.initial_step=.125;
        o.max_step=.375;
        o.absolute_tolerance=1e-8;
        o.relative_tolerance=0.;
        o.solver_options.relative_tolerance=1e-13;
        o.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
        o.on_step=[&](std::size_t i,double t,const auto& values) { if(i) check_field(i,t,values); };
        const auto r=solve_adaptive_heat_3d(p,o);
        require(r.final_time==1. && frames==4 && r.accepted_steps==frames && r.rejected_steps==0 &&
                r.diagnostics.size()==frames && r.substep_solvers.size()==2*frames &&
                r.diagnostics[0].time==.125 && r.diagnostics[1].time==.5,"wrong adaptive history");
        for (const auto& row:r.diagnostics) check_budget(row);
    } else {
        TransientHeat3DOptions o;
        o.scheme=TransientHeat3DScheme::CrankNicolson;
        o.time_step=.25;
        o.steps=4;
        o.retain_step_solutions=false;
        o.solver_options.relative_tolerance=1e-13;
        o.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
        o.on_accepted_step=[&](std::size_t i,const auto& values,const auto& row,const auto& cg) {
            require(cg.converged,"nonconverged fixed solve");
            check_field(i,row.time,values);
            check_budget(row);
        };
        const auto r=solve_transient_heat_3d(p,o);
        require(r.final_time==1. && frames==4,"wrong fixed history");
    }
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    require(previous==1. && max_storage<tolerance && max_source<tolerance && max_balance<tolerance,
            "independent heat ledger failed");
    if (cubic) require(max_field<tolerance,"degree-three storage failed affine field");
    std::cout<<std::setprecision(17)<<n<<','<<mesh.elements.size()<<','<<mesh.nodes.size()<<','
             <<(cubic?"three":"two")<<','<<(dynamic_k?"dynamic":"static")<<','<<(adaptive?"adaptive":"fixed")
             <<','<<frames<<','<<max_field<<','<<max_storage<<','<<max_source<<','<<max_balance<<','<<std::hex<<field_hash<<std::dec<<','<<seconds<<'\n';
    return max_field;
}

void invalid_controls() {
    // No callback may publish an accepted step when the new endpoint C is invalid.
    auto p=make_problem(4,true,true);
    TransientHeat3DOptions o;
    o.scheme=TransientHeat3DScheme::CrankNicolson;
    o.time_step=.25;
    o.steps=1;
    std::size_t accepted=0;
    o.on_accepted_step=[&](auto,const auto&,const auto&,const auto&){ ++accepted; };
    p.time_dependent_volumetric_capacity=[](double,double,double,double t) { return t==0. ? 1. : -1.; };
    const auto reject=[&] {
        try { (void)solve_transient_heat_3d(p,o); }
        catch(const std::invalid_argument&) {
            require(accepted==0,"invalid capacity published a frame");
            return;
        }
        throw std::runtime_error("invalid capacity was accepted");
    };
    reject();
    p.time_dependent_volumetric_capacity={};
    p.volumetric_capacity=[](double,double,double) { return 1.; };
    reject();
    p.capacity_quadrature=static_cast<TransientHeatCapacityQuadrature3D>(100);
    reject();
}
} // namespace

int main(int argc,char** argv) {
    try {
        const std::string_view mode=argc==2 ? argv[1] : "compact";
        require(argc<=2 && (mode=="compact" || mode=="medium" || mode=="large"),"usage: WITNESS [compact|medium|large]");
        const unsigned n=mode=="large" ? 32U : mode=="medium" ? 16U : 8U;
        const double default_error=run(n,false,false,false);
        const double exact_error=run(n,true,false,false);
        require(default_error>1e-9 && default_error>100.*exact_error,"manufactured case did not distinguish the rules");
        run(n,false,true,false);
        run(n,true,true,false);
        run(n,true,true,true);
        invalid_controls();
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
