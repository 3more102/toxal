#include "toxal/physics/laminate_effective_medium.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace toxal::optics {
namespace {
using Wide = std::complex<long double>;
bool finite(Complex x){return std::isfinite(x.real())&&std::isfinite(x.imag());}
void passive_dielectric(Complex x){
    if(!finite(x)||x.real()<=0.||x.imag()<0.)
        throw std::invalid_argument("laminate epsilon must have finite positive real and nonnegative imaginary parts");
}
void validate_medium(const LaminateEffectiveMedium& m){
    passive_dielectric(m.epsilon_parallel);passive_dielectric(m.epsilon_normal);
}
void positive(double x){
    if(!std::isfinite(x)||x<=0.)throw std::invalid_argument("expected finite positive optical input");
}
Complex checked(Wide z){
    Complex x{static_cast<double>(z.real()),static_cast<double>(z.imag())};
    if(!finite(x))throw std::overflow_error("effective permittivity exceeds finite range");
    return x;
}
void check(Complex x){
    if(!finite(x))throw std::overflow_error("uniaxial optical state exceeds finite range");
}
Complex outgoing_root(Complex z){
    check(z);
    Complex q=std::sqrt(z);
    if(q.imag()<0.)q=-q;
    return q;
}
Complex small_expm1_over_z(Complex z){
    Complex sum=1.,term=1.;
    for(int j=1;j<=8;j++){term*=z/static_cast<double>(j+1);sum+=term;}
    return sum;
}
}

LaminateEffectiveMedium laminate_effective_permittivity(
    std::span<const LaminateConstituent> constituents){
    if(constituents.empty())throw std::invalid_argument("laminate requires at least one constituent");
    long double total=0.;
    long double scale=std::numeric_limits<long double>::infinity();
    for(const auto& c:constituents){
        passive_dielectric(c.relative_permittivity);
        if(!std::isfinite(c.thickness_fraction)||c.thickness_fraction<0.)
            throw std::invalid_argument("laminate fraction must be finite and nonnegative");
        total+=c.thickness_fraction;
        if(c.thickness_fraction>0.)
            scale=std::min(scale,static_cast<long double>(
                std::max(c.relative_permittivity.real(),c.relative_permittivity.imag())));
    }
    if(!std::isfinite(total)||std::abs(total-1.L)>1e-12L||!std::isfinite(scale))
        throw std::invalid_argument("laminate thickness fractions must sum to one");
    Wide arithmetic{},scaled_reciprocal{};
    for(const auto& c:constituents){
        if(c.thickness_fraction==0.)continue;
        const long double f=c.thickness_fraction/total;
        const Wide eps{c.relative_permittivity.real(),c.relative_permittivity.imag()};
        arithmetic+=f*eps;
        // Scale before reciprocal; avoids unnecessarily huge reciprocals.
        scaled_reciprocal+=f*(scale/eps);
    }
    if(scaled_reciprocal==Wide{})throw std::overflow_error("laminate harmonic average unresolved");
    LaminateEffectiveMedium result{checked(arithmetic),checked(scale/scaled_reciprocal)};
    if(result.epsilon_parallel.real()<=0.||result.epsilon_normal.real()<=0.||
       result.epsilon_parallel.imag()<0.||result.epsilon_normal.imag()<0.)
        throw std::overflow_error("laminate average not representable as a positive passive dielectric");
    return result;
}

std::array<Complex,6> laminate_permittivity_tensor(
    const LaminateEffectiveMedium& medium,std::array<double,3> n){
    validate_medium(medium);
    for(double v:n)if(!std::isfinite(v))throw std::invalid_argument("nonfinite laminate normal");
    const double scale=std::max({std::abs(n[0]),std::abs(n[1]),std::abs(n[2])});
    positive(scale);
    for(double& v:n)v/=scale;
    const double length=std::hypot(n[0],n[1],n[2]);
    for(double& v:n)v/=length;
    const Wide ep{medium.epsilon_parallel.real(),medium.epsilon_parallel.imag()};
    const Wide en{medium.epsilon_normal.real(),medium.epsilon_normal.imag()};
    std::array<Complex,6> t;
    const std::array<std::array<int,2>,6> pairs{{{{0,0}},{{1,1}},{{2,2}},{{0,1}},{{0,2}},{{1,2}}}};
    for(std::size_t k=0;k<pairs.size();k++){
        const auto i=pairs[k][0],j=pairs[k][1];
        const long double a=static_cast<long double>(n[i])*n[j];
        t[k]=checked(i==j?(1.L-a)*ep+a*en:a*(en-ep));
    }
    return t;
}

StackResult uniaxial_laminate_slab(double wavelength,double incident,double exit,
    double angle,Polarization pol,const LaminateEffectiveMedium& medium,double d){
    positive(wavelength);positive(incident);positive(exit);validate_medium(medium);
    if(!std::isfinite(angle)||angle<0.||angle>=std::numbers::pi/2||
       (pol!=Polarization::te&&pol!=Polarization::tm)||!std::isfinite(d)||d<0.)
        throw std::invalid_argument("invalid laminate incidence or thickness");
    const bool te=pol==Polarization::te;
    const double k=2.*std::numbers::pi/wavelength;
    positive(k);
    const double c=std::cos(angle),s=incident*std::sin(angle),s2=s*s;
    const double yi=te?incident*c:incident/c;
    positive(yi);
    const Complex qe=exit==incident?Complex{incident*c}:
        outgoing_root(Complex{(exit-s)*(exit+s),0.});
    // Finite outgoing tangential field seed, including exact TM critical exit.
    Complex E0=te?Complex{1.}:qe,H0=te?qe:Complex{exit*exit};
    check(E0);check(H0);
    double seed=std::max(std::abs(E0),std::abs(H0));
    positive(seed);E0/=seed;H0/=seed;
    const Complex ep=medium.epsilon_parallel,en=medium.epsilon_normal;
    Complex E=E0,H=H0,p=1.;
    if(d>0.){
        const Complex q2=te?ep-s2:ep*(1.-s2/en);
        const Complex q=outgoing_root(q2);
        const double u=k*d;
        if(!std::isfinite(u))throw std::overflow_error("uniaxial slab thickness phase overflow");
        const Complex phase=Complex{0.,1.}*q*u;
        check(phase);
        p=std::exp(phase);check(p);
        // Backward tangential E/H transfer multiplied by p; no growing
        // propagation exponent in passive material.
        const Complex p2=p*p,C=(1.+p2)*.5,S=(1.-p2)*.5;
        const Complex over_q=std::abs(phase)<5e-4
            ? Complex{0.,-u}*small_expm1_over_z(2.*phase)
            : S/q;
        const Complex times_q=S*q;
        const Complex B=te?over_q:times_q/ep;
        const Complex D=te?times_q:ep*over_q;
        E=C*E0+B*H0;H=D*E0+C*H0;
        check(E);check(H);
    }
    const Complex den=E+H/yi;
    if(den==Complex{})throw std::domain_error("singular uniaxial laminate state");
    const Complex r=(E-H/yi)/den,amp=2.*p/den,t=amp*E0;
    check(r);check(amp);check(t);
    const double R=std::norm(r),flux=std::real(E0*std::conj(H0));
    const double T=flux==0.?0.:flux/yi*std::norm(amp);
    const double A=1.-R-T;
    if(!std::isfinite(R)||!std::isfinite(T)||T<0.||A< -1e-9)
        throw std::runtime_error("uniaxial passive power balance failed");
    return {r,t,R,T,A};
}
} // namespace toxal::optics
