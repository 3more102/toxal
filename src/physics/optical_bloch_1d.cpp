#include "toxal/physics/optical_bloch_1d.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace toxal::optics {
namespace {
using W=long double;
using Mat=std::array<W,4>;
constexpr W eps=std::numeric_limits<W>::epsilon();
constexpr W pi=std::numbers::pi_v<W>;
constexpr W neg_inf=-std::numeric_limits<W>::infinity();

W maximum(const Mat& m) {
    W r=0;
    for (W x:m) r=std::max(r,std::abs(x));
    return r;
}
W log_abs(W v) {
    return v>0 ? std::log(v) : neg_inf;
}
void positive(double x) {
    if (!std::isfinite(x)||x<=0.0)
        throw std::invalid_argument("expected finite positive optical input");
}
}
BlochDispersion1D solve_optical_bloch_1d(double wavelength,
        std::span<const BlochLayer1D> layers,double tolerance) {
    positive(wavelength);
    if (!std::isfinite(tolerance)||tolerance<=0.0||tolerance>=0.1)
        throw std::invalid_argument("edge tolerance must be finite in (0,0.1)");
    Mat p{1,0,0,1}, error{};
    W log_scale=0,period=0;
    for (const auto& layer:layers) {
        positive(layer.refractive_index);
        if (!std::isfinite(layer.thickness_m)||layer.thickness_m<0)
            throw std::invalid_argument("invalid Bloch layer thickness");
        if (layer.thickness_m==0) continue;
        const W n=layer.refractive_index,d=layer.thickness_m;
        period+=d;
        const W delta=2*pi*n*(d/static_cast<W>(wavelength));
        if (!std::isfinite(delta)||!std::isfinite(period))
            throw std::overflow_error("unrepresentable Bloch phase or period");
        const W c=std::cos(delta),s=std::sin(delta);
        Mat l{c,s/n,-n*s,c};
        const W ls=maximum(l);
        if (!(ls>0)||!std::isfinite(ls))
            throw std::overflow_error("unrepresentable Bloch layer matrix");
        // Diagnostic roundoff estimate includes phase and elementary
        // function error, then propagates through the scaled product. It is
        // intentionally conservative around cancellation, not a proof bound.
        const W phase_err=32*eps*(1+std::abs(delta));
        Mat le{phase_err,phase_err/n,phase_err*n,phase_err};
        for (std::size_t k=0;k<4;++k) {l[k]/=ls;le[k]/=ls;}
        Mat q{},qe{};
        for (std::size_t i=0;i<2;++i) for (std::size_t j=0;j<2;++j) {
            const auto idx=2*i+j;
            for (std::size_t k=0;k<2;++k) {
                const auto a=2*i+k,b=2*k+j;
                const W prod=l[a]*p[b];
                q[idx]+=prod;
                qe[idx]+=(std::abs(l[a])+le[a])*error[b]+le[a]*std::abs(p[b])
                           +8*eps*std::abs(prod);
            }
        }
        const W qs=maximum(q);
        if (!(qs>0)||!std::isfinite(qs))
            throw std::overflow_error("unrepresentable scaled Bloch product");
        log_scale+=std::log(ls)+std::log(qs);
        for (std::size_t k=0;k<4;++k) {
            p[k]=q[k]/qs;
            error[k]=qe[k]/qs+4*eps*std::abs(p[k]);
        }
    }
    if (!(period>0)||period>std::numeric_limits<double>::max())
        throw std::invalid_argument("Bloch unit cell requires positive representable period");
    const W trace=(p[0]+p[3])/2;
    const W magnitude=std::abs(trace);
    const int sign=(trace>0)-(trace<0);
    const W uncertainty=(error[0]+error[3])/2+4*eps*magnitude;
    const W logd=log_scale+log_abs(magnitude);
    const W logerr=std::isfinite(uncertainty)?log_scale+log_abs(uncertainty):
                                           std::numeric_limits<W>::infinity();
    const W logupper=std::isfinite(uncertainty)?
        log_scale+log_abs(magnitude+uncertainty):std::numeric_limits<W>::infinity();
    const W loglower=std::isfinite(uncertainty)?
        log_scale+log_abs(std::max<W>(0,magnitude-uncertainty)):neg_inf;
    const W upper_edge=std::log1p(static_cast<W>(tolerance));
    const W lower_edge=std::log1p(-static_cast<W>(tolerance));
    BlochDispersion1D result{static_cast<double>(period),BlochBand1D::unresolved,
        std::nullopt,static_cast<double>(logd),sign,std::nullopt,std::nullopt,
        static_cast<double>(logerr)};
    if (logd<=std::log(static_cast<W>(std::numeric_limits<double>::max())))
        result.half_trace=static_cast<double>(sign*std::exp(logd));
    if (logupper<lower_edge) {
        result.band=BlochBand1D::propagating;
        result.phase_rad=static_cast<double>(std::acos(sign*std::exp(logd)));
        result.attenuation_per_period=0.0;
    } else if (loglower>upper_edge) {
        result.band=BlochBand1D::stop_band;
        result.phase_rad=sign<0?static_cast<double>(pi):0.0;
        // acosh(exp(logd)), without exp(logd) overflow; expm1 avoids
        // cancellation when the gap is close to its edge.
        result.attenuation_per_period=static_cast<double>(
            logd+std::log1p(std::sqrt(-std::expm1(-2*logd))));
    } else if (loglower>=lower_edge && logupper<=upper_edge) {
        result.band=BlochBand1D::edge_neighborhood;
        result.phase_rad=sign<0?static_cast<double>(pi):0.0;
        result.attenuation_per_period=0.0;
    }
    return result;
}
}
