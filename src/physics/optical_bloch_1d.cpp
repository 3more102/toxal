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
namespace {
BlochDispersion1D solve_impl(double wavelength,
        std::span<const BlochLayer1D> layers,double tolerance,
        BlochSlope1D* slope) {
    positive(wavelength);
    if (!std::isfinite(tolerance)||tolerance<=0.0||tolerance>=0.1)
        throw std::invalid_argument("edge tolerance must be finite in (0,0.1)");
    Mat p{1,0,0,1}, error{}, tangent{}, tangent_error{};
    bool tangent_valid=slope!=nullptr;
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
        Mat lp{},lpe{},qp{},qpe{};
        if (tangent_valid) {
            // d/d(log wavelength): d(delta)=-delta. The tangent is
            // the physical product derivative divided by the SAME scale
            // as p, not the derivative of the normalized p itself.
            lp={delta*s,-delta*c/n,delta*n*c,delta*s};
            const W pe=phase_err*(1+std::abs(delta));
            lpe={pe,pe/n,pe*n,pe};
            for(std::size_t k=0;k<4;++k){lp[k]/=ls;lpe[k]/=ls;}
        }
        Mat q{},qe{};
        for (std::size_t i=0;i<2;++i) for (std::size_t j=0;j<2;++j) {
            const auto idx=2*i+j;
            for (std::size_t k=0;k<2;++k) {
                const auto a=2*i+k,b=2*k+j;
                const W prod=l[a]*p[b];
                q[idx]+=prod;
                qe[idx]+=(std::abs(l[a])+le[a])*error[b]+le[a]*std::abs(p[b])
                           +8*eps*std::abs(prod);
                if(tangent_valid) {
                    const W u=lp[a]*p[b], v=l[a]*tangent[b];
                    qp[idx]+=u+v;
                    qpe[idx]+=(std::abs(lp[a])+lpe[a])*error[b]
                         +lpe[a]*std::abs(p[b])
                         +(std::abs(l[a])+le[a])*tangent_error[b]
                         +le[a]*std::abs(tangent[b])
                         +16*eps*(std::abs(u)+std::abs(v));
                }
            }
        }
        const W qs=maximum(q);
        if (!(qs>0)||!std::isfinite(qs))
            throw std::overflow_error("unrepresentable scaled Bloch product");
        log_scale+=std::log(ls)+std::log(qs);
        for (std::size_t k=0;k<4;++k) {
            p[k]=q[k]/qs;
            error[k]=qe[k]/qs+4*eps*std::abs(p[k]);
            if(tangent_valid) {
                tangent[k]=qp[k]/qs;
                tangent_error[k]=qpe[k]/qs+4*eps*std::abs(tangent[k]);
                if(!std::isfinite(tangent[k])||!std::isfinite(tangent_error[k]))
                    tangent_valid=false;
            }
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
    if(slope) {
        slope->log_derivative_roundoff_estimate=std::numeric_limits<double>::infinity();
        if(tangent_valid) {
            const W dt=(tangent[0]+tangent[3])/2;
            const W dm=std::abs(dt);
            const W de=(tangent_error[0]+tangent_error[3])/2+4*eps*dm;
            const W lde=log_scale+log_abs(de);
            slope->log_derivative_roundoff_estimate=static_cast<double>(lde);
            const W ldm=log_scale+log_abs(dm);
            if(dm>0 && de<=1e-8L*dm &&
               ldm<=std::log(static_cast<W>(std::numeric_limits<double>::max()))) {
                const W d=(dt>0?1:-1)*std::exp(ldm);
                const double d64=static_cast<double>(d);
                if(std::isfinite(d64)&&d64!=0.0) {
                    slope->d_half_trace_d_log_wavelength=d64;
                    if(result.band==BlochBand1D::propagating) {
                        const W abs_d=std::exp(logd);
                        const W margin=-std::expm1(logd); // 1-|D|
                        // The denominator is ill-conditioned near an edge.
                        // Require strong trace margin versus diagnostic error.
                        if(margin>0 && logerr<=std::log(margin)+std::log(1e-8L)) {
                            const W phase_derivative=-d/std::sqrt(margin*(1+abs_d));
                            const W ng=-static_cast<W>(wavelength)*phase_derivative/(2*pi*period);
                            const double pd64=static_cast<double>(phase_derivative),ng64=static_cast<double>(ng);
                            if(std::isfinite(pd64)&&pd64!=0 && std::isfinite(ng64)&&ng64!=0) {
                                slope->d_folded_phase_d_log_wavelength=pd64;
                                slope->folded_group_index=ng64;
                            }
                        }
                    }
                }
            }
        }
        slope->dispersion=result;
    }
    return result;
}
}
BlochDispersion1D solve_optical_bloch_1d(double wavelength,
    std::span<const BlochLayer1D> layers,double tolerance) {
    return solve_impl(wavelength,layers,tolerance,nullptr);
}
BlochSlope1D solve_optical_bloch_slope_1d(double wavelength,
    std::span<const BlochLayer1D> layers,double tolerance) {
    BlochSlope1D result{};
    (void)solve_impl(wavelength,layers,tolerance,&result);
    return result;
}
}
