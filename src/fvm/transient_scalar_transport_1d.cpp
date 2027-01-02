#include "toxal/fvm/transient_scalar_transport_1d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fvm {
namespace {
using W=long double;

double narrow(W x) {
    const auto d=static_cast<double>(x);
    if(!std::isfinite(x)||!std::isfinite(d))
        throw std::range_error("Scalar transport time integration outside binary64 range.");
    return d;
}
struct Coefficients{W l,r;};
Coefficients coefficients(W a,W D,W h,ScalarTransportFlux1D flux) {
    const W abs_a=std::abs(a),conductance=D/h;
    if(!std::isfinite(conductance)||!(conductance>0))
        throw std::range_error("Scalar transport diffusion outside working range.");
    W down=conductance;
    if(abs_a>0&&flux==ScalarTransportFlux1D::ExponentialFitted){
        const W pe=abs_a/conductance;
        if(!std::isfinite(pe)||!(pe>0))
            throw std::range_error("Scalar transport Peclet outside working range.");
        // exp(-Pe)/(1-exp(-Pe)): avoid overflow in exp(Pe).
        down=abs_a*std::exp(-pe)/(-std::expm1(-pe));
    }
    const W up=abs_a+down;
    if(!std::isfinite(up)||!std::isfinite(down)||!(up>0)||down<0)
        throw std::range_error("Scalar transport face coefficient outside working range.");
    return a<0?Coefficients{down,up}:Coefficients{up,down};
}
} // namespace

TransientScalarTransport1DResult solve_transient_scalar_transport_1d(
    const TransientScalarTransport1DProblem& p) {
    const auto n=p.initial_concentration.size();
    const bool rk=p.integrator==ScalarTransportTime1D::SSPRK2;
    if(n<3||n>1000000||!std::isfinite(p.length_m)||!(p.length_m>0)||
       !std::isfinite(p.velocity_m_s)||!std::isfinite(p.diffusivity_m2_s)||!(p.diffusivity_m2_s>0)||
       !std::isfinite(p.duration_s)||!(p.duration_s>0)||!std::isfinite(p.max_cfl)||
       !(p.max_cfl>0)||p.max_cfl>1||!p.max_steps||!p.max_stage_cell_updates||
       p.max_steps>1000000||p.max_stage_cell_updates>100000000||
       (!rk&&p.integrator!=ScalarTransportTime1D::ForwardEuler)||
       (p.flux!=ScalarTransportFlux1D::Upwind&&p.flux!=ScalarTransportFlux1D::ExponentialFitted)||
       !std::all_of(p.initial_concentration.begin(),p.initial_concentration.end(),
            [](double x){return std::isfinite(x)&&x>=0&&x<=1;}))
        throw std::invalid_argument("Invalid periodic transient scalar transport problem.");
    const W h=static_cast<W>(p.length_m)/static_cast<W>(n);
    const auto [l,r]=coefficients(p.velocity_m_s,p.diffusivity_m2_s,h,p.flux);
    const W rate=(l+r)/h;
    const W budget=std::ceil(static_cast<W>(p.duration_s)*rate/p.max_cfl);
    const auto work_steps=p.max_stage_cell_updates/n/(rk?2u:1u);
    const auto cap=std::min(p.max_steps,work_steps);
    if(!std::isfinite(budget)||budget>static_cast<W>(cap)||!(rate>0)||!cap)
        throw std::range_error("Scalar transport CFL/work budget exceeded.");
    std::size_t steps=std::max<std::size_t>(1,static_cast<std::size_t>(budget));
    W dt=static_cast<W>(p.duration_s)/steps;
    W wl=dt*l/h,wr=dt*r/h;
    // Guard upward rounding in step-count computation. Equal substeps end at
    // the prescribed duration rather than accumulating a drifting time grid.
    if(wl+wr>p.max_cfl) {
        if(steps==cap)throw std::range_error("Scalar transport CFL/work budget exceeded.");
        ++steps;dt=static_cast<W>(p.duration_s)/steps;wl=dt*l/h;wr=dt*r/h;
    }
    const W center=1-(wl+wr);
    if(!(wl>=0&&wr>=0&&center>=0&&wl+wr<=p.max_cfl)||!(narrow(dt)>0))
        throw std::range_error("Scalar transport CFL or timestep not representable.");
    TransientScalarTransport1DResult out;
    out.steps=steps;out.dt_s=narrow(dt);out.actual_cfl=narrow(wl+wr);
    out.concentration=p.initial_concentration;
    std::vector<double> stage(n),next(n);
    std::vector<W> integral(n);
    const auto prev=[&](std::size_t i){return i?i-1:n-1;};
    const auto forward=[&](std::size_t i){return i+1<n?i+1:0;};
    const auto convex_step=[&](const std::vector<double>& v,std::size_t i){
        return wl*v[prev(i)]+center*v[i]+wr*v[forward(i)];
    };
    const auto face=[&](const std::vector<double>& v,std::size_t i){
        // F=a*c_upwind + min(L,R)*(c_left-c_right), stable for constants.
        const W left=v[i],right=v[forward(i)];
        return static_cast<W>(p.velocity_m_s)*(p.velocity_m_s<0?right:left)+std::min(l,r)*(left-right);
    };
    for(std::size_t k=0;k<steps;++k){
        const auto& u=out.concentration;
        for(std::size_t i=0;i<n;++i)stage[i]=narrow(convex_step(u,i));
        if(rk){
            for(std::size_t i=0;i<n;++i){
                next[i]=narrow((static_cast<W>(u[i])+convex_step(stage,i))/2);
                integral[i]+=dt*(face(u,i)+face(stage,i))/2;
            }
            out.concentration.swap(next);
        } else {
            for(std::size_t i=0;i<n;++i)integral[i]+=dt*face(u,i);
            out.concentration.swap(stage);
        }
    }
    out.integrated_face_transport_m.resize(n);
    W initial=0,final=0,drift=0,max_defect=0;
    for(std::size_t i=0;i<n;++i){
        if(!(out.concentration[i]>=0&&out.concentration[i]<=1))
            throw std::runtime_error("Scalar transport final concentration outside declared bounds.");
        initial+=p.initial_concentration[i];final+=out.concentration[i];
        drift+=static_cast<W>(out.concentration[i])-p.initial_concentration[i];
        out.integrated_face_transport_m[i]=narrow(integral[i]);
    }
    for(std::size_t i=0;i<n;++i){
        const W defect=h*(static_cast<W>(out.concentration[i])-p.initial_concentration[i])+
            static_cast<W>(out.integrated_face_transport_m[i])-out.integrated_face_transport_m[prev(i)];
        max_defect=std::max(max_defect,std::abs(defect));
    }
    out.initial_integrated_concentration_m=narrow(h*initial);
    out.final_integrated_concentration_m=narrow(h*final);
    out.mass_drift_m=narrow(h*drift);
    out.max_cell_balance_defect_m=narrow(max_defect);
    return out;
}
} // namespace toxal::fvm
