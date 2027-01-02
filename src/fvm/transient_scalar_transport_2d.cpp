#include "toxal/fvm/transient_scalar_transport_2d.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace toxal::fvm {
namespace {
using W=long double;
struct Axis { W l,r,a,h,face_length; };
Axis prepare_axis(W a,W D,W h,W face_length,ScalarTransportFlux1D flux) {
    const W speed=std::abs(a),k=D/h;
    if(!(k>0)||!std::isfinite(k))throw std::range_error("2D scalar diffusion outside working range.");
    W back=k;
    if(speed>0&&flux==ScalarTransportFlux1D::ExponentialFitted) {
        const W pe=speed/k;
        if(!(pe>0)||!std::isfinite(pe))throw std::range_error("2D scalar Peclet outside working range.");
        back=speed*std::exp(-pe)/(-std::expm1(-pe));
    }
    const W front=speed+back;
    if(!(front>0)||!std::isfinite(front)||!(back>=0)||!std::isfinite(back))
        throw std::range_error("2D scalar face coefficient outside working range.");
    return a<0?Axis{back,front,a,h,face_length}:Axis{front,back,a,h,face_length};
}
double narrow(W x) {
    const auto d=static_cast<double>(x);
    if(!std::isfinite(x)||!std::isfinite(d))throw std::range_error("2D scalar output outside binary64 range.");
    return d;
}
W flux(const Axis& ax,W left,W right) {
    return ax.face_length*(ax.a*(ax.a<0?right:left)+std::min(ax.l,ax.r)*(left-right));
}
} // namespace

TransientScalarTransport2DResult solve_transient_scalar_transport_2d(
    const TransientScalarTransport2DProblem& p) {
    const auto nx=p.nx,ny=p.ny;
    const bool rk=p.integrator==ScalarTransportTime1D::SSPRK2;
    const auto positive=[](double x){return std::isfinite(x)&&x>0;};
    if(nx<3||ny<3||nx>1000000/ny||!positive(p.width_m)||!positive(p.height_m)||
       !std::isfinite(p.velocity_x_m_s)||!std::isfinite(p.velocity_y_m_s)||
       !positive(p.diffusivity_x_m2_s)||!positive(p.diffusivity_y_m2_s)||!positive(p.duration_s)||
       !positive(p.max_cfl)||p.max_cfl>1||!p.max_steps||p.max_steps>1000000||
       !p.max_stage_cell_updates||p.max_stage_cell_updates>100000000||
       (!rk&&p.integrator!=ScalarTransportTime1D::ForwardEuler)||
       (p.flux!=ScalarTransportFlux1D::Upwind&&p.flux!=ScalarTransportFlux1D::ExponentialFitted))
        throw std::invalid_argument("Invalid 2D periodic passive scalar transport.");
    const auto n=nx*ny;
    if(p.initial_concentration.size()!=n||
       !std::all_of(p.initial_concentration.begin(),p.initial_concentration.end(),
          [](double v){return std::isfinite(v)&&v>=0&&v<=1;}))
        throw std::invalid_argument("Invalid 2D scalar initial concentration.");
    const W hx=static_cast<W>(p.width_m)/nx,hy=static_cast<W>(p.height_m)/ny,area=hx*hy;
    if(!(area>0)||!std::isfinite(area))throw std::range_error("2D scalar cell area outside working range.");
    const auto x=prepare_axis(p.velocity_x_m_s,p.diffusivity_x_m2_s,hx,hy,p.flux);
    const auto y=prepare_axis(p.velocity_y_m_s,p.diffusivity_y_m2_s,hy,hx,p.flux);
    const W rate=(x.l+x.r)/hx+(y.l+y.r)/hy;
    const W budget=std::ceil(static_cast<W>(p.duration_s)*rate/p.max_cfl);
    const auto cap=std::min(p.max_steps,p.max_stage_cell_updates/n/(rk?2u:1u));
    if(!(rate>0)||!std::isfinite(budget)||budget>static_cast<W>(cap)||!cap)
        throw std::range_error("2D scalar CFL/work budget exceeded.");
    std::size_t steps=std::max<std::size_t>(1,static_cast<std::size_t>(budget));
    W dt,wx_l,wx_r,wy_l,wy_r,cfl;
    const auto weights=[&]{
        dt=static_cast<W>(p.duration_s)/steps;
        wx_l=dt*x.l/hx;wx_r=dt*x.r/hx;wy_l=dt*y.l/hy;wy_r=dt*y.r/hy;
        cfl=(wx_l+wx_r)+(wy_l+wy_r);
    };
    weights();
    if(cfl>p.max_cfl){
        if(steps==cap)throw std::range_error("2D scalar CFL/work budget exceeded.");
        ++steps;weights();
    }
    const W center=1-cfl;
    if(!(wx_l>=0&&wx_r>=0&&wy_l>=0&&wy_r>=0&&center>=0&&cfl<=p.max_cfl)||!(narrow(dt)>0))
        throw std::range_error("2D scalar unsplit CFL or timestep not representable.");
    TransientScalarTransport2DResult out;
    out.steps=steps;out.dt_s=narrow(dt);out.actual_cfl=narrow(cfl);
    out.concentration=p.initial_concentration;
    std::vector<double> stage(n),next(n);
    std::vector<W> ix(n),iy(n);
    // The physical face index is the left/bottom cell index. Every stencil
    // uses the same wrapped indices as the separately evaluated face ledger.
    const auto visit=[&](auto f) {
        for(std::size_t j=0;j<ny;++j){
            const auto south=(j?j-1:ny-1)*nx,north=(j+1==ny?0:j+1)*nx,row=j*nx;
            for(std::size_t i=0;i<nx;++i)
                f(row+i,row+(i?i-1:nx-1),row+(i+1==nx?0:i+1),south+i,north+i);
        }
    };
    for(std::size_t k=0;k<steps;++k){
        const auto& u=out.concentration;
        const auto update=[&](const auto& v,auto c,auto w,auto e,auto s,auto ncell){
            return wx_l*v[w]+wx_r*v[e]+wy_l*v[s]+wy_r*v[ncell]+center*v[c];
        };
        visit([&](auto c,auto w,auto e,auto s,auto ncell){
            stage[c]=narrow(update(u,c,w,e,s,ncell));
        });
        visit([&](auto c,auto w,auto e,auto s,auto ncell){
            if(rk){
                next[c]=narrow((u[c]+update(stage,c,w,e,s,ncell))/2);
                ix[c]+=dt*(flux(x,u[c],u[e])+flux(x,stage[c],stage[e]))/2;
                iy[c]+=dt*(flux(y,u[c],u[ncell])+flux(y,stage[c],stage[ncell]))/2;
            }else{
                ix[c]+=dt*flux(x,u[c],u[e]);iy[c]+=dt*flux(y,u[c],u[ncell]);
            }
        });
        out.concentration.swap(rk?next:stage);
    }
    W initial=0,final=0,drift=0,maximum=0;
    out.x_face_transport_m2.resize(n);out.y_face_transport_m2.resize(n);
    for(std::size_t i=0;i<n;++i){
        if(!(out.concentration[i]>=0&&out.concentration[i]<=1))
            throw std::runtime_error("2D scalar final concentration outside declared bounds.");
        initial+=p.initial_concentration[i];final+=out.concentration[i];
        drift+=static_cast<W>(out.concentration[i])-p.initial_concentration[i];
        out.x_face_transport_m2[i]=narrow(ix[i]);out.y_face_transport_m2[i]=narrow(iy[i]);
    }
    visit([&](auto c,auto w,auto,auto s,auto){
        const W defect=area*(static_cast<W>(out.concentration[c])-p.initial_concentration[c])+
            static_cast<W>(out.x_face_transport_m2[c])-out.x_face_transport_m2[w]+
            static_cast<W>(out.y_face_transport_m2[c])-out.y_face_transport_m2[s];
        maximum=std::max(maximum,std::abs(defect));
    });
    out.initial_integrated_concentration_m2=narrow(area*initial);
    out.final_integrated_concentration_m2=narrow(area*final);
    out.mass_drift_m2=narrow(area*drift);out.max_cell_balance_defect_m2=narrow(maximum);
    return out;
}
} // namespace toxal::fvm
