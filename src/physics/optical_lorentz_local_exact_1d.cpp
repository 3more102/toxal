#include "toxal/physics/optical_lorentz_local_exact_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;
double checked(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("local Lorentz result exceeds binary64 range");
    return static_cast<double>(x);
}
bool nonnegative(double x){return std::isfinite(x)&&x>=0;}
}
LocalLorentzExactResult1D advance_local_lorentz_fixed_displacement_1d(
    const LorentzDielectric1D&m,double dt,double E,double P,double v,
    const LocalLorentzExactOptions1D&o){
    if(!std::isfinite(m.epsilon_infinity)||m.epsilon_infinity<=0||
       !nonnegative(m.strength)||!nonnegative(m.resonance_rad_s)||!nonnegative(m.damping_rad_s)||
       (m.strength>0&&m.resonance_rad_s<=0)||!nonnegative(dt)||
       !std::isfinite(E)||!std::isfinite(P)||!std::isfinite(v)||
       !std::isfinite(o.maximum_phase_argument)||o.maximum_phase_argument<=0)
        throw std::invalid_argument("invalid passive local Lorentz state/options");
    const W eps=m.epsilon_infinity,delta=m.strength,D=eps*E+P;
    LocalLorentzExactResult1D out;out.displacement=checked(D);
    if(delta==0){
        if(P!=0||v!=0)throw std::invalid_argument("zero pole requires zero polarization state");
        out.electric=E;out.centered_propagator={1,0,0,1};out.minimum_energy_factor=out.maximum_energy_factor=1;
        out.computed=out.numerical_envelope_pass=true;return out;
    }
    const W alpha=1+delta/eps,root=std::sqrt(alpha),beta=delta/(eps+delta);
    const W a=static_cast<W>(m.resonance_rad_s)*dt*root,b=static_cast<W>(m.damping_rad_s)*dt/2;
    if(!std::isfinite(a)||!std::isfinite(b)||!std::isfinite(root))
        throw std::overflow_error("local Lorentz coefficient range exceeded");
    W p11=1,p12=0,p21=0,p22=1;
    // Classify the continuous pole even for a zero-length step.
    const W omega=static_cast<W>(m.resonance_rad_s)*root,half_gamma=static_cast<W>(m.damping_rad_s)/2;
    if(omega>half_gamma)out.regime=LocalLorentzRegime1D::Underdamped;
    else if(omega<half_gamma)out.regime=LocalLorentzRegime1D::Overdamped;
    else out.regime=LocalLorentzRegime1D::Critical;
    if(dt!=0){
        if(a>b){
            const W phase=std::sqrt(a-b)*std::sqrt(a+b);
            out.phase_argument=checked(phase);
            if(phase>o.maximum_phase_argument)return out;
            const W decay=std::exp(-b),t=decay*std::cos(phase);
            const W u=decay*(phase==0?1:std::sin(phase)/phase);
            p11=t+b*u;p22=t-b*u;p12=a*u;p21=-p12;
        }else if(a==b){
            const W decay=std::exp(-b);
            p11=decay*(1+b);p22=decay*(1-b);p12=decay*a;p21=-p12;
        }else{
            const W c=std::sqrt(b-a)*std::sqrt(b+a);
            // Slow exponent evaluated without b-c cancellation; fast exponent
            // and difference stable when c is near zero or very large.
            const W slow=-a*(a/(b+c)),fast=-(b+c);
            const W es=std::exp(slow),ef=std::exp(fast);
            const W diff=es*(-std::expm1(-2*c));
            const W u=c==0?std::exp(-b):diff/(2*c);
            const W small=a*(a/(b+c));
            // b/c-1=(b-c)/c; avoid subtracting nearly equal terms in
            // the highly overdamped diagonal whose magnitude may be tiny.
            p11=es+small*u;p22=ef-small*u;p12=a*u;p21=-p12;
        }
    }
    out.centered_propagator={checked(p11),checked(p12),checked(p21),checked(p22)};
    // Centered dynamic energy (z²+v²)/(2 Delta), with z=sqrt(alpha)(P-Peq).
    // Compute centers without forming P-beta*D by subtracting huge terms.
    // P-beta*D = (eps/(eps+Delta))*(P-Delta*E).
    const W z=root*(eps/(eps+delta))*(static_cast<W>(P)-delta*E);
    const W q=p11*z+p12*v,w=p21*z+p22*v;
    const W peq=beta*D,newp=peq+q/root;
    out.polarization=dt==0?P:checked(newp);
    out.scaled_polarization_velocity=dt==0?v:checked(w);
    out.electric=dt==0?E:checked(D/(eps+delta)-q/(root*eps));
    const W n0=std::hypot(z,static_cast<W>(v)),n1=std::hypot(q,w);
    out.initial_centered_energy=checked((n0*n0)/(2*delta));
    out.final_centered_energy=checked((n1*n1)/(2*delta));
    out.centered_energy_ratio=n0==0?0:checked((n1/n0)*(n1/n0));
    const W rz=root*(eps/(eps+delta))*(static_cast<W>(out.polarization)-delta*out.electric);
    const W rn=std::hypot(rz,static_cast<W>(out.scaled_polarization_velocity));
    out.returned_centered_energy=checked(rn*rn/(2*delta));
    const W nscale=std::max({n0,n1,rn});
    out.returned_energy_relative_error=nscale==0?0:checked(std::abs((rn/nscale)*(rn/nscale)-(n1/nscale)*(n1/nscale)));
    // Largest squared singular value from the 2x2 Gram; smallest from
    // determinant(exp(A))=exp(-2*b). Long-double, not rigorous enclosure.
    const W g11=p11*p11+p21*p21,g22=p12*p12+p22*p22,g12=p11*p12+p21*p22;
    const W maxfactor=(g11+g22+std::hypot(g11-g22,2*g12))/2;
    const W minfactor=maxfactor==0?0:std::exp(-4*b)/maxfactor;
    out.minimum_energy_factor=checked(minfactor);out.maximum_energy_factor=checked(maxfactor);
    const W actualD=eps*out.electric+out.polarization;
    const W scale=std::max({std::abs(D),std::abs(eps*E),std::abs(static_cast<W>(P)),std::abs(eps*out.electric),std::abs(static_cast<W>(out.polarization))});
    out.relative_displacement_drift=scale==0?0:checked(std::abs(actualD-D)/scale);
    const W tol=128*std::numeric_limits<double>::epsilon();
    out.numerical_envelope_pass=maxfactor<=1+tol&&minfactor>=0&&
        (n0==0||(out.centered_energy_ratio<=maxfactor+tol&&out.centered_energy_ratio+tol>=minfactor))&&
        out.relative_displacement_drift<=tol;
    out.computed=true;
    return out;
}
}
