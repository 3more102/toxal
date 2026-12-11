#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {
    using namespace toxal::fvm;
    const auto n=argc==2?static_cast<std::size_t>(std::stoull(argv[1])):32;
    if (n<4 || n>128 || argc>2) throw std::invalid_argument("Expected N in [4,128].");
    const auto cells=n*n*n;
    AdaptiveTransientHeat3DProblem p;
    p.spatial.nx=p.spatial.ny=p.spatial.nz=n;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1.;
    for (auto& axis:p.spatial.axis_faces_m) {
        axis.resize(n+1);
        for (std::size_t j=0;j<=n;++j) {
            const auto t=static_cast<double>(j)/static_cast<double>(n);
            axis[j]=t*(1.+t)/2.;
        }
    }
    p.spatial.conductivity_W_m_K.assign(cells,.001);
    p.volumetric_capacity_J_m3_K.resize(cells);
    p.spatial.source_W_m3.resize(cells);
    p.initial_temperature_K.assign(cells,300.);
    long double analytic_capacity=0.;
    const auto width=[&](std::size_t axis,std::size_t j) {
        const auto& faces=p.spatial.axis_faces_m[axis];
        return static_cast<long double>(faces[j+1])-faces[j];
    };
    for (std::size_t c=0;c<cells;++c) {
        const auto capacity=1.+static_cast<double>(c%7)/8.;
        p.volumetric_capacity_J_m3_K[c]=capacity;
        p.spatial.source_W_m3[c]=2.*capacity;
        analytic_capacity+=width(0,c%n)*width(1,(c/n)%n)*width(2,c/(n*n))*capacity;
    }
    p.scheme=HeatTimeScheme::CrankNicolson;
    p.end_time_s=.25;
    p.initial_step_s=p.max_step_s=1./64.;
    p.min_step_s=1./4096.;
    p.local_error_limit_K=1e-9;
    p.energy_limit_J=1e-10;
    p.reuse_step_operators=true;
    p.source_schedule={{0.,1.},{.03125,2.},{.0625,0.},{.125,.5},{.1875,1.}};
    const toxal::linalg::SolverOptions options{
        1000,2e-13,1e-17,toxal::linalg::PreconditionerType::IncompleteCholesky0};

    const auto begin=std::chrono::steady_clock::now();
    const auto r=solve_adaptive_transient_heat_3d(p,options);
    const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    if (r.state!=AdaptiveHeatStop3D::Complete || r.time_s!=p.end_time_s ||
        r.attempts.size()!=16 || r.accepted_substeps.size()!=32 ||
        r.matrix_builds!=2 || r.factor_builds!=2)
        throw std::runtime_error("Adaptive fixture did not complete its exact step pattern.");

    auto fingerprint=std::uint64_t{14695981039346656037ULL};
    const auto mix=[&](double v) {
        fingerprint=(fingerprint^std::bit_cast<std::uint64_t>(v))*1099511628211ULL;
    };
    // Integral of the scheduled temperature ramp is 2*(.03125+.0625+.03125+.0625)=.375 K.
    double max_error=0.,global=0.,local=0.,time=0.;
    long double source=0.;
    std::size_t iterations=0;
    for (const auto& a:r.attempts) {
        if (a.decision!=AdaptiveHeatDecision3D::Accepted || !a.estimated_error_K)
            throw std::runtime_error("Unexpected adaptive rejection.");
        mix(a.start_time_s); mix(a.duration_s); mix(*a.estimated_error_K);
    }
    for (const auto& v:r.temperature_K) {
        max_error=std::max(max_error,std::abs(v-300.375));
        mix(v);
    }
    for (const auto& e:r.accepted_substeps) {
        const auto delta=e.time_s-time;
        const std::size_t j=static_cast<std::size_t>(time*128.);
        const auto scale=j<4?1.:(j<8?2.:(j<16?0.:(j<24?.5:1.)));
        if (std::abs(e.source_J-2.*scale*delta*analytic_capacity)>2e-13L || e.outward_J!=0.)
            throw std::runtime_error("Unexpected source or boundary energy.");
        source+=e.source_J;
        iterations+=e.linear_iterations;
        global=std::max(global,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        mix(e.time_s); mix(e.source_J); mix(e.outward_J); mix(e.stored_J);
        mix(e.signed_balance_defect_J); mix(e.max_cell_balance_defect_J);
        fingerprint=(fingerprint^e.linear_iterations)*1099511628211ULL;
        time=e.time_s;
    }
    if (max_error>2e-10 || global>1e-10 || local>1e-10 ||
        std::abs(source-.375L*analytic_capacity)>2e-13L)
        throw std::runtime_error("Adaptive spatial storage verification failed.");

    std::cout<<std::setprecision(16)<<n<<','<<cells<<','<<elapsed<<','<<r.attempts.size()
             <<','<<r.accepted_substeps.size()<<','<<r.matrix_builds<<','<<r.factor_builds<<','<<iterations
             <<','<<source<<','<<max_error<<','<<global<<','<<local<<','<<std::hex<<fingerprint<<'\n';
}
