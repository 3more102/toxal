#include "toxal/physics/laminate_effective_medium.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
void close(Complex x,Complex y,double t,const char*m){require(std::isfinite(std::abs(x))&&std::abs(x-y)<t,m);}
template<class F>void invalid(F f){bool bad=false;try{f();}catch(const std::invalid_argument&){bad=true;}require(bad,"invalid argument not rejected");}
int main(){
    constexpr double lambda=650e-9;
    unsigned checks=0;
    try{
      std::array<LaminateConstituent,2> layers{{{{2.,0.},.25},{{8.,0.},.75}}};
      auto e=laminate_effective_permittivity(layers);
      close(e.epsilon_parallel,6.5,1e-14,"parallel arithmetic");
      close(e.epsilon_normal,1./(.25/2+.75/8),1e-14,"normal harmonic");checks+=2;
      auto T=laminate_permittivity_tensor(e,{3.,4.,0.});
      close(T[0],e.epsilon_parallel+(e.epsilon_normal-e.epsilon_parallel)*.36,1e-14,"rotated xx");
      close(T[1],e.epsilon_parallel+(e.epsilon_normal-e.epsilon_parallel)*.64,1e-14,"rotated yy");
      close(T[2],e.epsilon_parallel,1e-14,"rotated zz");
      close(T[3],(e.epsilon_normal-e.epsilon_parallel)*.48,1e-14,"rotated xy");
      close(T[4],0.,1e-14,"rotated xz");close(T[5],0.,1e-14,"rotated yz");checks+=6;
      layers[0].relative_permittivity={2.,.2};layers[1].relative_permittivity={8.,.9};
      e=laminate_effective_permittivity(layers);
      close(e.epsilon_parallel,.25*layers[0].relative_permittivity+.75*layers[1].relative_permittivity,1e-14,"complex parallel");
      close(e.epsilon_normal,1./(.25/layers[0].relative_permittivity+.75/layers[1].relative_permittivity),1e-14,"complex harmonic");checks+=2;
      require(e.epsilon_normal.imag()>0.&&e.epsilon_parallel.imag()>0.,"passive averages");checks++;
      std::array<LaminateConstituent,1> one{{{{2.25,.12},1.}}};
      auto iso=laminate_effective_permittivity(one);
      auto n=std::sqrt(one[0].relative_permittivity);
      for(auto pol:{Polarization::te,Polarization::tm})for(double angle:{0.,.3,.8}){
        auto a=uniaxial_laminate_slab(lambda,1.5,1.2,angle,pol,iso,lambda*.35);
        auto b=oblique_incidence_stack(lambda,1.5,1.2,angle,pol,std::array<Layer,1>{{{n,lambda*.35}}});
        close(a.reflection,b.reflection,1e-12,"isotropic r");close(a.transmission,b.transmission,1e-12,"isotropic t");
        close(a.transmittance,b.transmittance,1e-12,"isotropic T");
        auto z=uniaxial_laminate_slab(lambda,1.5,1.2,angle,pol,e,0.);
        auto z0=oblique_incidence_stack(lambda,1.5,1.2,angle,pol,{});
        close(z.reflection,z0.reflection,1e-12,"zero thickness");checks+=4;
        auto thick=uniaxial_laminate_slab(lambda,1.5,1.2,angle,pol,e,lambda*1e4);
        require(thick.transmittance<1e-15 && thick.absorptance>=0.,"thick loss");checks++;
      }
      for(auto pol:{Polarization::te,Polarization::tm}){
        double ai=.6,ni=2.,ne=ni*std::sin(ai);
        auto critical=uniaxial_laminate_slab(lambda,ni,ne,ai,pol,e,0.);
        close(critical.reflectance,1.,1e-12,"critical R");
        close(critical.transmittance,0.,1e-12,"critical T");
        close(critical.transmission,pol==Polarization::te?2.:0.,1e-12,"critical tangential t");checks+=3;
      }
      for(auto pol:{Polarization::te,Polarization::tm}){
        const double ni=2.,angle=.6,s=ni*std::sin(angle),q0=ni*std::cos(angle);
        const double yi=pol==Polarization::te?q0:ni*ni/q0;
        LaminateEffectiveMedium critical=pol==Polarization::te
            ?LaminateEffectiveMedium{{s*s,0.},{3.,0.}}
            :LaminateEffectiveMedium{{3.,0.},{s*s,0.}};
        const double u=2.*std::acos(-1.)*.25;
        Complex B=pol==Polarization::te?Complex{0.,-u}:Complex{};
        Complex D=pol==Polarization::tm?Complex{0.,-u*3.}:Complex{};
        Complex E=1.+B*yi,H=D+yi;
        auto r=uniaxial_laminate_slab(lambda,ni,ni,angle,pol,critical,lambda*.25);
        close(r.reflection,(E-H/yi)/(E+H/yi),2e-12,"internal critical R amplitude");
        close(r.transmission,2./(E+H/yi),2e-12,"internal critical T amplitude");
        close(r.reflectance+r.transmittance,1.,2e-12,"internal critical lossless balance");checks+=3;
      }
      // Near-axis and full-range tensor controls. The tiny transverse
      // weight must be multiplied by the large permittivity before it can
      // disappear; the expected terms follow from the exact two-component
      // outer product, not from subtracting 1 - n_x^2.
      LaminateEffectiveMedium high{{1e20,2e20},{1.,.5}};
      for(int axis=0;axis<3;++axis){
        const int transverse=(axis+1)%3;
        std::array<double,3> direction{};
        direction[axis]=1.;direction[transverse]=1e-10;
        const auto rotated=laminate_permittivity_tensor(high,direction);
        close(rotated[axis],Complex{2.,2.5},1e-13,"near-axis high contrast diagonal");
        const int off=axis==2?4:axis==1?5:3;
        close(rotated[off]/1e10,Complex{-1.,-2.},1e-13,"near-axis off diagonal");
        direction[transverse]*=-1.;
        const auto flipped=laminate_permittivity_tensor(high,direction);
        close(flipped[axis],rotated[axis],1e-14,"normal sign diagonal invariant");
        close(flipped[off]/1e10,-rotated[off]/1e10,1e-14,"normal sign off diagonal");
        for(double& v:direction)v=std::ldexp(v,900);
        const auto rescaled=laminate_permittivity_tensor(high,direction);
        close(rescaled[axis],flipped[axis],1e-14,"normal scale diagonal invariant");
        close(rescaled[off]/1e10,flipped[off]/1e10,1e-14,"normal scale off diagonal");checks+=6;
      }
      LaminateEffectiveMedium range{{1e308,0.},{1.,0.}};
      auto wide=laminate_permittivity_tensor(range,{1e308,1e-308,0.});
      close(wide[3]/1e-308,-1.,1e-13,"weighted product recovered from underflowed normal ratio");
      close(wide[0],1.,1e-14,"full-range near-axis diagonal");
      const auto exact_iso=laminate_permittivity_tensor({{1e308,1e300},{1e308,1e300}},
                                                        {1e308,1e-308,0.});
      require(exact_iso[0]==Complex{1e308,1e300}&&exact_iso[1]==exact_iso[0]&&exact_iso[2]==exact_iso[0]
              &&exact_iso[3]==Complex{}&&exact_iso[4]==Complex{}&&exact_iso[5]==Complex{},
              "exact isotropic tensor control");checks+=3;
      // Extreme but finite mathematical mixture controls, not material data.
      std::array<LaminateConstituent,2> extreme{{{{1e-250,0.},.5},{{1e250,0.},.5}}};
      auto ex=laminate_effective_permittivity(extreme);
      close(ex.epsilon_parallel/1e250,.5,1e-12,"extreme parallel");
      close(ex.epsilon_normal/1e-250,2.,1e-12,"extreme harmonic");checks+=2;
      invalid([&]{(void)laminate_effective_permittivity({});});
      layers[0].thickness_fraction=.3;
      invalid([&]{(void)laminate_effective_permittivity(layers);});
      layers[0].thickness_fraction=.25;layers[0].relative_permittivity={2.,-.1};
      invalid([&]{(void)laminate_effective_permittivity(layers);});
      invalid([&]{(void)laminate_permittivity_tensor(e,{0.,0.,0.});});
      invalid([&]{(void)uniaxial_laminate_slab(lambda,1.,1.,0.,Polarization::te,e,-1.);});checks+=5;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
    std::cout<<"Native laminate checks "<<checks<<" passed\n";
}
