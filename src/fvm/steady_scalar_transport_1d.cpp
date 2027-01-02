#include "toxal/fvm/steady_scalar_transport_1d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fvm {
namespace {
using W=long double;

struct FaceLaw {
    W ratio; // R/L in F=L*u_left-R*u_right, oriented in direction of flow
    W inverse_left;
    W back_coefficient; // R, for direct audit F=a*u_left+R*(u_left-u_right)
};

FaceLaw face_law(W length,W velocity,W diffusion,ScalarTransportFlux1D scheme) {
    const W resistance=length/diffusion;
    if (!std::isfinite(resistance) || !(resistance>0))
        throw std::range_error("Scalar transport face resistance outside working range.");
    W ratio=1,inverse_left=resistance;
    if (velocity>0) {
        const W pe=velocity*resistance;
        if (!std::isfinite(pe) || !(pe>0))
            throw std::range_error("Scalar transport face Peclet outside working range.");
        if (scheme==ScalarTransportFlux1D::ExponentialFitted) {
            ratio=std::exp(-pe);
            // expm1 retains small-cell-Peclet diffusion limit without subtraction.
            inverse_left=-std::expm1(-pe)/velocity;
        } else {
            ratio=1/(1+pe);
            inverse_left=resistance*ratio;
        }
    }
    if (!(inverse_left>0) || !std::isfinite(inverse_left))
        throw std::range_error("Scalar transport inverse face coefficient outside working range.");
    const W back=ratio/inverse_left;
    if (!std::isfinite(back))
        throw std::range_error("Scalar transport face coefficient outside working range.");
    return {ratio,inverse_left,back};
}

double narrow(W x) {
    const double out=static_cast<double>(x);
    if (!std::isfinite(x) || !std::isfinite(out))
        throw std::range_error("Scalar transport output outside binary64 range.");
    return out; // underflow follows normal binary64 rounding
}
} // namespace

SteadyScalarTransport1DResult solve_steady_scalar_transport_1d(
    const SteadyScalarTransport1DProblem& p) {
    const auto n=p.cells;
    const auto in_unit=[](double x){return std::isfinite(x)&&x>=0&&x<=1;};
    if (!n || n>1000000 || !std::isfinite(p.length_m) || !(p.length_m>0) ||
        !std::isfinite(p.diffusivity_m2_s) || !(p.diffusivity_m2_s>0) ||
        !std::isfinite(p.velocity_m_s) ||
        !in_unit(p.left_concentration) || !in_unit(p.right_concentration) ||
        (p.flux!=ScalarTransportFlux1D::Upwind && p.flux!=ScalarTransportFlux1D::ExponentialFitted))
        throw std::invalid_argument("Invalid bounded steady scalar transport problem.");
    const bool reverse=p.velocity_m_s<0;
    const W a=std::abs(static_cast<W>(p.velocity_m_s));
    const W h=static_cast<W>(p.length_m)/static_cast<W>(n);
    const W inlet=reverse?p.right_concentration:p.left_concentration;
    const W outlet=reverse?p.left_concentration:p.right_concentration;
    const auto edge=face_law(h/2,a,p.diffusivity_m2_s,p.flux);
    const auto interior=face_law(h,a,p.diffusivity_m2_s,p.flux);
    const auto law=[&](std::size_t face)->const FaceLaw& {
        return face==0 || face==n ? edge : interior;
    };

    // Each oriented face imposes u_j = F/L_j + r_j*u_{j+1}.
    // Prefix sums compose the shared conservative face-flux equations.
    // Prefix S_i and product P_i yield u_i = u_in+(u_out-u_in)*w_i
    // with w_i = (suffix product)*S_i/S_total. This avoids subtracting
    // nearly equal exponentials and is a convex interpolation by construction.
    std::vector<W> resistance(n+1);
    W prefix=1,sum=0;
    for (std::size_t j=0;j<=n;++j) {
        const auto& f=law(j);
        sum+=prefix*f.inverse_left;
        if (!std::isfinite(sum))
            throw std::range_error("Scalar transport composed resistance outside working range.");
        resistance[j]=sum;
        prefix*=f.ratio;
    }
    if (!(sum>0))
        throw std::range_error("Scalar transport zero composed resistance.");
    SteadyScalarTransport1DResult out;
    out.concentration.resize(n);
    W suffix=1;
    for (std::size_t j=n;j>0;--j) {
        suffix*=law(j).ratio;
        W weight=suffix*(resistance[j-1]/sum);
        if (!(weight>=0 && weight<=1))
            throw std::runtime_error("Scalar transport convex interpolation lost bounds.");
        const W value=(1-weight)*inlet+weight*outlet;
        out.concentration[reverse?n-j:j-1]=narrow(value);
    }

    out.face_flux_m_s.resize(n+1);
    const auto value=[&](std::size_t i)->W {
        if (i==0) return inlet;
        if (i==n+1) return outlet;
        return out.concentration[reverse?n-i:i-1];
    };
    for (std::size_t j=0;j<=n;++j) {
        const W left=value(j),right=value(j+1);
        const W flux=a*left+law(j).back_coefficient*(left-right);
        out.face_flux_m_s[reverse?n-j:j]=narrow(reverse?-flux:flux);
    }
    for (std::size_t j=0;j<n;++j)
        out.max_cell_balance_defect_m_s=std::max(out.max_cell_balance_defect_m_s,
            std::abs(narrow(static_cast<W>(out.face_flux_m_s[j+1])-out.face_flux_m_s[j])));
    out.net_outward_flux_m_s=narrow(static_cast<W>(out.face_flux_m_s.back())-out.face_flux_m_s.front());
    return out;
}
} // namespace toxal::fvm
