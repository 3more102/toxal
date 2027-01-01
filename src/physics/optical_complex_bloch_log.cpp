#include "toxal/physics/optical_complex_bloch_log.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
using Matrix=std::array<W,4>;
using Errors=std::array<long double,4>;
constexpr W I{0,1};
constexpr long double pi=std::numbers::pi_v<long double>,eps=std::numeric_limits<long double>::epsilon();
constexpr long double neginf=-std::numeric_limits<long double>::infinity();
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
long double maximum(const Matrix&m){long double v=0;for(const auto&z:m)v=std::max(v,std::abs(z));return v;}
W exprel(W z){
    if(std::abs(z)>=1e-3L)return (std::exp(z)-1.L)/z;
    W v{1},t{1};for(int j=1;j<=12;++j){t*=z/static_cast<long double>(j+1);v+=t;}return v;
}
double narrow(long double v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("complex Bloch output range");
    return static_cast<double>(v);
}
}
ComplexBlochLogResult solve_optical_complex_bloch_log(double lambda,std::span<const Layer> layers,double tol){
    if(!(lambda>0)||!std::isfinite(lambda)||!(tol>0&&tol<.1)||!std::isfinite(tol))
        throw std::invalid_argument("complex Bloch requires positive finite wavelength and edge tolerance in (0,.1)");
    Matrix p{W{1},W{},W{},W{1}};Errors error{};
    long double logscale=0,rotation=0,period=0,phase_diag=0;
    bool lossy=false;
    const long double k=2*pi/static_cast<long double>(lambda);
    for(const auto&l:layers){
        const W n{l.index.real(),l.index.imag()};
        if(!finite(n)||n.real()<0||n.imag()<0||n==W{}||!std::isfinite(l.thickness_m)||l.thickness_m<0)
            throw std::invalid_argument("complex Bloch requires passive nonzero layer and nonnegative finite thickness");
        if(l.thickness_m==0)continue;
        period+=l.thickness_m;lossy=lossy||(n.real()>0&&n.imag()>0);
        const long double u=k*l.thickness_m;
        const W delta=n*u,z=2.L*I*delta;
        if(!finite(delta)||std::abs(delta.real())>1e8L)
            throw std::domain_error("complex Bloch phase outside resolution range");
        const W ratio=exprel(z),C=std::abs(z)<1e-3L?1.L+z*ratio/2.L:(1.L+std::exp(z))/2.L,U=u*ratio;
        Matrix m{C,-U,n*n*U,C};Errors me{};
        const auto scale=maximum(m);
        if(!(scale>0)||!std::isfinite(scale))throw std::overflow_error("complex Bloch layer state range");
        // Diagnostic only: local arithmetic and phase sensitivity estimate;
        // propagate component-wise through product, preserving cancellation
        // awareness rather than treating normalized trace as exact.
        const long double local=64*eps*(1+std::abs(delta.real()));
        for(std::size_t i=0;i<4;++i){me[i]=local*std::max(1.L,std::abs(m[i]))/scale;m[i]/=scale;}
        Matrix q{};Errors qe{};
        for(std::size_t i=0;i<2;++i)for(std::size_t j=0;j<2;++j)for(std::size_t h=0;h<2;++h){
            const auto a=2*i+h,b=2*h+j,c=2*i+j;
            const W prod=p[a]*m[b];q[c]+=prod;
            qe[c]+=(std::abs(p[a])+error[a])*me[b]+error[a]*std::abs(m[b])+16*eps*std::abs(prod);
        }
        const long double qs=maximum(q);
        if(!(qs>0)||!std::isfinite(qs))throw std::overflow_error("complex Bloch product range");
        for(std::size_t i=0;i<4;++i){p[i]=q[i]/qs;error[i]=qe[i]/qs+8*eps*std::abs(p[i]);}
        logscale+=std::log(scale)+std::log(qs)+delta.imag();
        rotation=std::remainder(rotation-std::remainder(delta.real(),2*pi),2*pi);
        phase_diag+=local;
        if(!std::isfinite(logscale))throw std::overflow_error("complex Bloch log scale range");
    }
    if(!(period>0)||!std::isfinite(period)||period>std::numeric_limits<double>::max())
        throw std::invalid_argument("complex Bloch requires positive representable cell width");
    const W trace=(p[0]+p[3])/2.L;
    const long double mag=std::abs(trace),err=(error[0]+error[3])/2+8*eps*(std::abs(p[0])+std::abs(p[3]))+phase_diag*mag;
    ComplexBlochLogResult out;out.period_m=narrow(period);
    const long double logd=mag==0?neginf:logscale+std::log(mag);
    const long double logerr=err==0?neginf:logscale+std::log(err);
    out.log_abs_half_trace=logd==neginf?-std::numeric_limits<double>::infinity():narrow(logd);
    out.log_trace_roundoff_diagnostic=std::isfinite(logerr)?narrow(logerr):static_cast<double>(logerr);
    const long double angle=mag==0?0:std::remainder(std::arg(trace)+rotation,2*pi);
    out.half_trace_phase_rad=narrow(angle);
    if(logd<=std::log(static_cast<long double>(std::numeric_limits<double>::max()))){
        const W z=std::polar(std::exp(logd),angle);
        out.half_trace=Complex{narrow(z.real()),narrow(z.imag())};
    }
    if(!std::isfinite(err)||mag==0||err/mag>1e-8L)return out;
    const long double relative=err/mag;
    if(!lossy){
        // Pure real/imaginary passive indices yield a real discriminant.
        // Do not assign neutral propagation if the phase diagnostic conflicts.
        if(std::abs(std::sin(angle))>std::max(1e-12L,4*relative))return out;
        const bool negative=std::cos(angle)<0;
        if(std::abs(logd)<std::max(static_cast<long double>(tol),4*relative)){
            out.status=ComplexBlochStatus::EdgeNeighborhood;return out;
        }
        if(logd<0){
            out.status=ComplexBlochStatus::NeutralFolded;
            out.attenuation_per_period=0.;
            out.multiplier_phase_rad=narrow(std::acos((negative?-1.L:1.L)*std::exp(logd)));
        }else{
            out.status=ComplexBlochStatus::Decaying;
            out.attenuation_per_period=narrow(logd+std::log1p(std::sqrt(-std::expm1(-2*logd))));
            out.multiplier_phase_rad=negative?narrow(pi):0.;
        }
        return out;
    }
    long double attenuation,phase;
    if(logd>1){
        // For |D|>e, lambda_large=D(1+sqrt(1-1/D²)).
        // Select principal sqrt; <=1 reciprocal is the decaying branch.
        const W inv=std::polar(std::exp(-logd),-angle),factor=1.L+std::sqrt(1.L-inv*inv);
        attenuation=logd+std::log(std::abs(factor));phase=-angle-std::arg(factor);
    }else{
        const W D=std::polar(std::exp(logd),angle);
        const W root=std::acosh(D);
        attenuation=root.real();phase=-root.imag();
        const long double gap=std::min(std::abs(D-1.L),std::abs(D+1.L));
        if(gap<std::max(static_cast<long double>(tol),4*std::exp(logerr))){
            out.status=ComplexBlochStatus::BranchUnresolved;return out;
        }
    }
    if(!(attenuation>std::max(1e-12L,4*relative))||!std::isfinite(attenuation)){
        out.status=ComplexBlochStatus::BranchUnresolved;return out;
    }
    out.status=ComplexBlochStatus::Decaying;
    out.attenuation_per_period=narrow(attenuation);
    out.multiplier_phase_rad=narrow(std::remainder(phase,2*pi));
    return out;
}
}
