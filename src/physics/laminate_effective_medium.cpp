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
// Keep the exponent of each weighted tensor term separate until its
// magnitude is formed. The normal components can span the entire binary64
// range, so forming n_i*n_j or a normalized square first can underflow even
// when multiplying by epsilon yields a representable contribution.
struct ScaledTerm {
    long double mantissa{};
    int exponent{};
};
ScaledTerm weighted_term(long double epsilon,double ni,double nj,double scale,
                          long double denominator){
    if(epsilon==0.L||ni==0.||nj==0.)return {};
    int ee,ei,ej,es;
    const auto me=std::frexp(epsilon,&ee);
    const auto mi=std::frexp(static_cast<long double>(ni),&ei);
    const auto mj=std::frexp(static_cast<long double>(nj),&ej);
    const auto ms=std::frexp(static_cast<long double>(scale),&es);
    return {(me*mi*mj)/(ms*ms*denominator),ee+ei+ej-2*es};
}
long double evaluate(ScaledTerm term){
    return std::scalbn(term.mantissa,term.exponent);
}
long double sum_positive_terms(const std::array<ScaledTerm,3>& terms){
    int largest=std::numeric_limits<int>::min();
    for(auto t:terms)if(t.mantissa!=0.L)largest=std::max(largest,t.exponent);
    if(largest==std::numeric_limits<int>::min())return 0.L;
    long double sum=0.L;
    for(auto t:terms)if(t.mantissa!=0.L)
        sum+=std::scalbn(t.mantissa,t.exponent-largest);
    return std::scalbn(sum,largest);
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
    // The squared-norm denominator is well scaled (1 <= d <= 3);
    // tiny normalized components need not be represented for this step.
    // Do not compute the transverse weight as 1-n_i^2: near a principal
    // axis this loses a small but physically dominant high-contrast term.
    std::array<long double,3> q{};
    long double d=0.L;
    for(std::size_t i=0;i<q.size();++i){
        q[i]=static_cast<long double>(n[i])/scale;
        d+=q[i]*q[i];
    }
    // The smallest possible nonzero binary64 normal ratio is >2^-2098.
    // Its square times a binary64 subnormal is >2^-5270. On a genuinely
    // wide exponent format we can evaluate products directly and retain
    // that entire range; otherwise use the separate exponent fallback.
    constexpr bool wide_exponent=std::numeric_limits<long double>::min_exponent<=-5300
        && std::numeric_limits<long double>::max_exponent>=1028;

    const Wide ep{medium.epsilon_parallel.real(),medium.epsilon_parallel.imag()};
    const Wide en{medium.epsilon_normal.real(),medium.epsilon_normal.imag()};
    std::array<Complex,6> t;
    const std::array<std::array<int,2>,6> pairs{{{{0,0}},{{1,1}},{{2,2}},{{0,1}},{{0,2}},{{1,2}}}};
    for(std::size_t k=0;k<t.size();k++){
        const auto i=pairs[k][0],j=pairs[k][1];
        auto component=[&](long double parallel,long double normal){
            if(i==j&&parallel==normal)return parallel; // exact isotropic control
            if constexpr(wide_exponent){
                if(i!=j)return (normal-parallel)*(q[i]*q[j]/d);
                const auto a=(i+1)%3,b=(i+2)%3;
                return parallel*((q[a]*q[a]+q[b]*q[b])/d)+normal*(q[i]*q[i]/d);
            }else{
                if(i!=j)return evaluate(weighted_term(normal-parallel,n[i],n[j],scale,d));
                std::array<ScaledTerm,3> terms;
                for(int axis=0;axis<3;++axis)
                    terms[axis]=weighted_term(axis==i?normal:parallel,n[axis],n[axis],scale,d);
                return sum_positive_terms(terms);
            }
        };
        t[k]=checked(Wide{component(ep.real(),en.real()),component(ep.imag(),en.imag())});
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
