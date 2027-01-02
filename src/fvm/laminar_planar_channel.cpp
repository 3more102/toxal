#include "toxal/fvm/laminar_planar_channel.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace toxal::fvm {
namespace {
using W=long double;

// Resistance integral and its first moment in normalized cross-stream x=y/H.
struct Moment {
    W r{},m{};
    void add(W resistance,W center) {
        r+=resistance;m+=resistance*center;
        if(!std::isfinite(r)||!std::isfinite(m))
            throw std::range_error("Laminar channel resistance moment outside working range.");
    }
};
double narrow(W x) {
    const double y=static_cast<double>(x);
    if(!std::isfinite(x)||!std::isfinite(y))
        throw std::range_error("Laminar channel result outside binary64 range.");
    return y;
}
} // namespace

LaminarPlanarChannelResult solve_laminar_planar_channel(const LaminarPlanarChannelProblem& p) {
    const auto n=p.dynamic_viscosity_Pa_s.size();
    const auto positive=[](double x){return std::isfinite(x)&&x>0;};
    if(!n||n>1000000||!positive(p.channel_height_m)||
       !std::isfinite(p.dp_dx_Pa_m)||!std::isfinite(p.lower_wall_velocity_m_s)||
       !std::isfinite(p.upper_wall_velocity_m_s)||
       !std::all_of(p.dynamic_viscosity_Pa_s.begin(),p.dynamic_viscosity_Pa_s.end(),positive))
        throw std::invalid_argument("Invalid fully developed laminar planar channel.");
    const W height=p.channel_height_m,h=height/n;
    const W pressure_drop=static_cast<W>(p.dp_dx_Pa_m)*height;
    const W lower=p.lower_wall_velocity_m_s,upper=p.upper_wall_velocity_m_s;
    if(!(h>0)||!std::isfinite(pressure_drop))
        throw std::range_error("Laminar channel geometry/pressure outside working range.");
    std::vector<W> resistance(n);
    std::vector<Moment> suffix(n+1);
    for(std::size_t i=n;i-->0;) {
        resistance[i]=h/p.dynamic_viscosity_Pa_s[i];
        if(!(resistance[i]>0)||!std::isfinite(resistance[i]))
            throw std::range_error("Laminar channel cell resistance outside working range.");
        suffix[i]=suffix[i+1];
        suffix[i].add(resistance[i],(static_cast<W>(i)+.5L)/n);
    }
    const auto total=suffix.front();
    const W mean=total.m/total.r;
    const W motion=(upper-lower)/total.r;

    // tau(y)=mu du/dy, d(tau)/dy=dp/dx; continuity at viscosity jumps.
    // At any cross-section compose resistance to each wall. The pressure
    // contribution is a product of two positive resistances times their
    // mean-coordinate separation, avoiding cancellation of two large
    // integrated moment terms near the upper wall.
    const auto velocity=[&](const Moment& pre,const Moment& post)->W {
        if(pre.r==0)return lower;
        if(post.r==0)return upper;
        const W sum=pre.r+post.r;
        const W weight_left=post.r/sum,weight_right=pre.r/sum;
        const W weighted_motion=weight_left*lower+weight_right*upper;
        const W effective=std::min(pre.r,post.r)*(std::max(pre.r,post.r)/sum);
        const W separation=post.m/post.r-pre.m/pre.r;
        if(!std::isfinite(sum)||!(separation>=0))
            throw std::range_error("Laminar channel composed resistance lost ordering.");
        return weighted_motion-pressure_drop*(effective*separation);
    };
    LaminarPlanarChannelResult out;
    out.cell_center_velocity_m_s.resize(n);out.cell_average_velocity_m_s.resize(n);
    out.face_velocity_m_s.resize(n+1);out.face_shear_Pa.resize(n+1);
    out.face_velocity_m_s[0]=p.lower_wall_velocity_m_s;
    out.face_shear_Pa[0]=narrow(std::fma(pressure_drop,-mean,motion));
    Moment prefix;
    W left=lower,flow=0,max_defect=0;
    for(std::size_t i=0;i<n;++i) {
        Moment half_pre=prefix,half_post=suffix[i+1];
        const W center=(static_cast<W>(i)+.5L)/n;
        half_pre.add(resistance[i]/2,(static_cast<W>(i)+.25L)/n);
        half_post.add(resistance[i]/2,(static_cast<W>(i)+.75L)/n);
        const W mid=velocity(half_pre,half_post);
        prefix.add(resistance[i],center);
        const W right=velocity(prefix,suffix[i+1]);
        // Exact cell average of the reconstructed quadratic via Simpson rule.
        const W average=left/6+mid*(2.L/3)+right/6;
        out.cell_center_velocity_m_s[i]=narrow(mid);
        out.cell_average_velocity_m_s[i]=narrow(average);
        out.face_velocity_m_s[i+1]=narrow(right);
        out.face_shear_Pa[i+1]=narrow(std::fma(pressure_drop,
            static_cast<W>(i+1)/n-mean,motion));
        const W defect=static_cast<W>(out.face_shear_Pa[i+1])-out.face_shear_Pa[i]-
            static_cast<W>(p.dp_dx_Pa_m)*h;
        max_defect=std::max(max_defect,std::abs(defect));
        flow+=h*out.cell_average_velocity_m_s[i];
        left=right;
    }
    out.volume_flow_per_unit_span_m2_s=narrow(flow);
    out.max_cell_momentum_defect_Pa=narrow(max_defect);
    out.signed_global_momentum_defect_Pa=narrow(static_cast<W>(out.face_shear_Pa.back())-
        out.face_shear_Pa.front()-pressure_drop);
    return out;
}
} // namespace toxal::fvm
