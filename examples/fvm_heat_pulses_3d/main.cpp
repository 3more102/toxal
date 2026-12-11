#include "toxal/fvm/transient_heat_3d.hpp"

#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <string_view>

namespace {
using namespace toxal::fvm;

constexpr std::size_t nx=8, ny=4, nz=4;
constexpr double length=.08, width=.04, height=.04, ambient=300.;

void write_ledger(const auto& rows) {
    std::cout<<"time_s,source_J,outward_J,stored_J,balance_defect_J,max_cell_defect_J,linear_iterations\n";
    for (const auto& row:rows)
        std::cout<<row.time_s<<','<<row.source_J<<','<<row.outward_J<<','<<row.stored_J<<','
                 <<row.signed_balance_defect_J<<','<<row.max_cell_balance_defect_J<<','
                 <<row.linear_iterations<<'\n';
}

void write_profile(const auto& temperature) {
    // The loading is uniform across y and z. Export one line along x
    // through the middle of the slab (one value per x-cell center).
    std::cout<<"x_m,temperature_K\n";
    for (std::size_t i=0;i<nx;++i) {
        const auto c=i+nx*(ny/2+ny*(nz/2));
        std::cout<<(static_cast<double>(i)+.5)*length/static_cast<double>(nx)
                 <<','<<temperature[c]<<'\n';
    }
}
} // namespace

int main(int argc,char** argv) {
    const std::string_view mode=argc>1?argv[1]:"fixed";
    const std::string_view output=argc>2?argv[2]:"ledger";
    if (argc>3 || (mode!="fixed" && mode!="adaptive") ||
        (output!="ledger" && output!="profile")) {
        std::cerr<<"Usage: toxal_fvm_heat_pulses_3d [fixed|adaptive] [ledger|profile]\n";
        return 2;
    }

    try {
        AdaptiveTransientHeat3DProblem p;
        p.spatial.nx=nx; p.spatial.ny=ny; p.spatial.nz=nz;
        p.spatial.width_m=length; p.spatial.height_m=width; p.spatial.depth_m=height;
        p.spatial.conductivity_W_m_K.assign(nx*ny*nz,20.);
        p.volumetric_capacity_J_m3_K.assign(nx*ny*nz,2.e6);
        p.initial_temperature_K.assign(nx*ny*nz,ambient);
        p.spatial.source_W_m3.assign(nx*ny*nz,15000.);
        // x-min receives a pulse (negative outward flux is heat input).
        // x-max loses heat by convection. Other faces are insulated.
        p.spatial.boundary[0]={HeatBoundaryKind::OutwardFlux,
                               [](double,double,double){return -800.;},0.};
        p.spatial.boundary[1]={HeatBoundaryKind::Convection,
                               [](double,double,double){return ambient;},50.};
        p.outward_flux_schedule={{0.,0.},{.25,1.},{1.75,0.}};
        p.source_schedule={{0.,0.},{1.25,1.},{2.5,0.}};
        p.end_time_s=4.;
        p.scheme=HeatTimeScheme::CrankNicolson;
        p.energy_limit_J=1e-8;

        const toxal::linalg::SolverOptions cg{
            1000,1e-12,1e-16,toxal::linalg::PreconditionerType::IncompleteCholesky0};
        std::cout.imbue(std::locale::classic());
        std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
        if (mode=="adaptive") {
            p.initial_step_s=1.;
            p.min_step_s=1./4096.;
            p.max_step_s=1.;
            p.local_error_limit_K=1e-6;
            p.reuse_step_operators=true;
            const auto r=solve_adaptive_transient_heat_3d(p,cg);
            if (r.state!=AdaptiveHeatStop3D::Complete || r.time_s!=p.end_time_s) {
                std::cerr<<"Adaptive heat solve did not reach the final time.\n";
                return 1;
            }
            if (output=="ledger") write_ledger(r.accepted_substeps);
            else write_profile(r.temperature_K);
        } else {
            TransientHeat3DProblem fixed{p.spatial,p.volumetric_capacity_J_m3_K,
                p.initial_temperature_K,1.,4,p.scheme,p.energy_limit_J,
                p.source_schedule,p.outward_flux_schedule};
            const auto r=solve_transient_heat_3d(fixed,cg);
            if (r.state!=HeatRunState::Complete || r.accepted.size()!=fixed.steps) {
                std::cerr<<"Fixed-step heat solve did not reach the final time.\n";
                return 1;
            }
            if (output=="ledger") write_ledger(r.accepted);
            else write_profile(r.temperature_K);
        }
        if (!std::cout) {
            std::cerr<<"Failed writing the heat simulation output.\n";
            return 1;
        }
        return 0;
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
