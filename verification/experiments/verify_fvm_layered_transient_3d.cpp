#include "toxal/fvm/transient_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>

namespace {
using namespace toxal::fvm;
constexpr double split=.375,q=.22, by=1.2,bz=-.8, rate=.75;
constexpr std::array<double,3> low{.05,.08,.12},high{.17,.19,.03};
constexpr std::array lengths{1.,.75,1.25};
constexpr double switch1=3./128.,switch2=9./128.,duration=1./8.;
constexpr double capacity_low=1.4,capacity_high=2.2;
constexpr double energy_tolerance=1e-9,temperature_tolerance=2e-8;
constexpr long double total_capacity=lengths[1]*lengths[2]*
    (split*capacity_low+(lengths[0]-split)*capacity_high);

void require(bool valid,const char* message) {
    if (!valid) throw std::runtime_error(message);
}

bool left(double x) { return x<split; }

double initial(double x,double y,double z) {
    return 300.-q*(std::min(x,split)/low[0]+std::max(x-split,0.)/high[0])+by*y+bz*z;
}

// Independently integrate each constant segment, rather than using trial
// steps or reconstructing the configured schedule object.
double rise(double t) {
    return rate*(std::min(t,switch1)+.25*std::clamp(t-switch1,0.,switch2-switch1)
                 +1.5*std::max(t-switch2,0.));
}

AdaptiveTransientHeat3DProblem fixture(std::size_t n,std::string_view mode) {
    AdaptiveTransientHeat3DProblem p;
    auto& g=p.spatial;
    g.nx=g.ny=g.nz=n;
    g.width_m=lengths[0]; g.height_m=lengths[1]; g.depth_m=lengths[2];
    for (std::size_t d=0;d<3;++d) {
        auto& faces=g.axis_faces_m[d];
        faces.resize(n+1);
        for (std::size_t i=0;i<=n;++i) {
            const auto u=static_cast<double>(i)/static_cast<double>(n);
            if (d==0)
                faces[i]=i<n/2 ? split*u*(1.+2.*u)
                    : split+(lengths[0]-split)*(u-.5)*(2.*u);
            else
                faces[i]=lengths[d]*u*(1.+u)/2.;
        }
        faces.back()=lengths[d];
    }
    g.boundary[0]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -q;},0.};
    g.boundary[1]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return q;},0.};
    g.boundary[2]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double){return (left(x)?low[1]:high[1])*by;},0.};
    g.boundary[3]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double){return -(left(x)?low[1]:high[1])*by;},0.};
    g.boundary[4]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double){return (left(x)?low[2]:high[2])*bz;},0.};
    g.boundary[5]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double){return -(left(x)?low[2]:high[2])*bz;},0.};
    if (mode=="wrong-wall") g.boundary[3].value=g.boundary[2].value;
    const auto cells=n*n*n;
    for (auto& axis:g.diagonal_conductivity_W_m_K) axis.resize(cells);
    g.source_W_m3.resize(cells);
    p.volumetric_capacity_J_m3_K.resize(cells);
    p.initial_temperature_K.resize(cells);
    const auto center=[&](std::size_t d,std::size_t i) {
        const auto& f=g.axis_faces_m[d];
        return std::midpoint(f[i],f[i+1]);
    };
    for (std::size_t c=0;c<cells;++c) {
        const auto x=center(0,c%n);
        const auto& k=left(x)?low:high;
        for (std::size_t d=0;d<3;++d) g.diagonal_conductivity_W_m_K[d][c]=k[d];
        const auto capacity=left(x)?capacity_low:capacity_high;
        g.source_W_m3[c]=rate*capacity;
        p.volumetric_capacity_J_m3_K[c]=capacity;
        p.initial_temperature_K[c]=initial(x,center(1,(c/n)%n),center(2,c/(n*n)));
    }
    p.source_schedule={{0.,1.},{switch1,.25},{switch2,1.5}};
    p.end_time_s=duration;
    p.initial_step_s=p.max_step_s=1./32.;
    p.min_step_s=1./4096.;
    p.local_error_limit_K=mode=="wrong-wall"?5e-3:1e-8;
    p.energy_limit_J=energy_tolerance;
    p.scheme=mode=="be"?HeatTimeScheme::BackwardEuler:HeatTimeScheme::CrankNicolson;
    if (mode=="capped") p.max_attempts=1;
    return p;
}

void verify(std::size_t n,std::string_view mode,std::size_t slots) {
    auto p=fixture(n,mode);
    p.reuse_step_operators=slots!=0;
    if (slots!=0) p.step_operator_cache_slots=slots;
    const toxal::linalg::SolverOptions options{
        mode=="capped"?std::size_t{1}:std::size_t{2000},1e-13,1e-16,
        toxal::linalg::PreconditionerType::IncompleteCholesky0};
    const auto begin=std::chrono::steady_clock::now();
    const auto r=solve_adaptive_transient_heat_3d(p,options);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
    if (mode=="capped") {
        require(r.state!=AdaptiveHeatStop3D::Complete && r.time_s==0. && r.accepted_substeps.empty() &&
                r.temperature_K==p.initial_temperature_K && r.attempts.size()==1 &&
                r.attempts.front().decision==AdaptiveHeatDecision3D::LinearNonconvergence,
                "Capped solve changed the accepted field or ledger");
        std::cout<<mode<<','<<n<<','<<seconds<<",untouched\n";
        return;
    }
    require(r.state==AdaptiveHeatStop3D::Complete && r.time_s==duration &&
            r.temperature_K.size()==p.initial_temperature_K.size(),"Incomplete layered transient");
    std::uint64_t digest=14695981039346656037ULL;
    const auto hash=[&](double v) {
        digest=(digest^std::bit_cast<std::uint64_t>(v))*1099511628211ULL;
    };
    std::size_t accepted=0,retries=0;
    double endpoint=0.;
    for (const auto& a:r.attempts) {
        if (a.decision==AdaptiveHeatDecision3D::Accepted) {
            require(a.start_time_s==endpoint && a.duration_s>0. &&
                    !(a.start_time_s<switch1 && a.start_time_s+a.duration_s>switch1) &&
                    !(a.start_time_s<switch2 && a.start_time_s+a.duration_s>switch2),
                    "Noncontiguous accepted steps or a crossed source switch");
            endpoint=a.start_time_s+a.duration_s;
            ++accepted;
        } else ++retries;
        hash(a.start_time_s); hash(a.duration_s);
        hash(a.estimated_error_K.value_or(-1.));
        digest=(digest^static_cast<unsigned>(a.decision))*1099511628211ULL;
    }
    require(endpoint==duration && r.accepted_substeps.size()==2*accepted,
            "Missing retained half-step or incomplete accepted horizon");
    double max_error=0., net=0., local=0., source_error=0.,storage_error=0.,outward=0.,t=0.;
    long double generated=0.;
    for (const auto& e:r.accepted_substeps) {
        const auto predicted=static_cast<double>(total_capacity)*(rise(e.time_s)-rise(t));
        source_error=std::max(source_error,std::abs(e.source_J-predicted));
        storage_error=std::max(storage_error,std::abs(e.stored_J-predicted));
        outward=std::max(outward,std::abs(e.outward_J));
        net=std::max(net,std::abs(e.signed_balance_defect_J));
        local=std::max(local,e.max_cell_balance_defect_J);
        generated+=e.source_J;
        t=e.time_s;
        for (double v:{e.time_s,e.source_J,e.outward_J,e.stored_J,
                      e.signed_balance_defect_J,e.max_cell_balance_defect_J}) hash(v);
        digest=(digest^e.linear_iterations)*1099511628211ULL;
    }
    for (std::size_t i=0;i<r.temperature_K.size();++i) {
        require(std::isfinite(r.temperature_K[i]),"Nonfinite temperature");
        max_error=std::max(max_error,std::abs(r.temperature_K[i]-(p.initial_temperature_K[i]+rise(duration))));
        hash(r.temperature_K[i]);
    }
    require(t==duration && net<=energy_tolerance && local<=energy_tolerance &&
            source_error<energy_tolerance &&
            std::abs(generated-total_capacity*rise(duration))<energy_tolerance,
            "Energy or independent source accounting failed");
    if (mode=="wrong-wall")
        require(max_error>1e-4 && outward>1e-5,"Wrong wall normal passed physical oracle");
    else require(accepted==5 && retries==0 && max_error<temperature_tolerance && outward<energy_tolerance &&
                 storage_error<energy_tolerance,"Analytical field, flux or storage check failed");
    std::cout<<mode<<','<<n<<','<<n*n*n<<','<<seconds<<','<<accepted<<','<<retries<<','
             <<r.accepted_substeps.size()<<','<<r.matrix_builds<<','<<r.factor_builds<<','
             <<generated<<','<<max_error<<','<<source_error<<','<<storage_error<<','<<outward<<','
             <<net<<','<<local<<','<<digest<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    try {
        require(argc==3 || argc==4,
                "Usage: toxal_fvm_layered_transient_3d N cn|be|wrong-wall|capped [cache slots 0..5]");
        const std::string_view width=argv[1],mode=argv[2];
        std::size_t n{};
        const auto parsed=std::from_chars(width.data(),width.data()+width.size(),n);
        require(parsed.ec==std::errc{} && parsed.ptr==width.data()+width.size() &&
                n>=4 && n<=96 && n%2==0,"N must be even, in [4,96]");
        require(mode=="cn"||mode=="be"||mode=="wrong-wall"||mode=="capped","Invalid case");
        std::cout<<std::setprecision(16);
        std::size_t slots=2;
        if (argc==4) {
            const std::string_view value=argv[3];
            const auto count=std::from_chars(value.data(),value.data()+value.size(),slots);
            require(count.ec==std::errc{} && count.ptr==value.data()+value.size() && slots<=5,
                    "Cache slots must be in [0,5]; 0 disables reuse");
        }
        verify(n,mode,slots);
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
