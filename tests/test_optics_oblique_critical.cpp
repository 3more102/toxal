#include "toxal/physics/optics.hpp"
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void check(bool x,const char* m){if(!x)throw std::runtime_error(m);}
void near(Complex a,Complex b,double tol,const char*m){check(std::isfinite(std::abs(a))&&std::abs(a-b)<tol,m);}
int main(){
  constexpr double lambda=650e-9;
  constexpr double angle=.6,incident=2.,exit=2.;
  const double nc=incident*std::sin(angle);
  const double q0=incident*std::cos(angle);
  int fail=0,pass=0;
  auto run=[&](const char*name,auto f){try{f();++pass;}catch(const std::exception&e){++fail;std::cerr<<name<<": "<<e.what()<<"\n";}};
  for(auto pol:{Polarization::te,Polarization::tm}){
    run("critical internal", [&]{
      const double u=2*std::numbers::pi*.25;
      const double y=pol==Polarization::te?q0:incident*incident/q0;
      const Complex B=pol==Polarization::te?Complex{0.,-u}:Complex{};
      const Complex C=pol==Polarization::tm?Complex{0.,-u*nc*nc}:Complex{};
      const Complex E=1.+B*y,H=C+y;
      const auto r=oblique_incidence_stack(lambda,incident,exit,angle,pol,
        std::array<Layer,1>{{{{nc,0.},lambda*.25}}});
      near(r.reflection,(E-H/y)/(E+H/y),2e-12,"critical r");
      near(r.transmission,2./(E+H/y),2e-12,"critical t");
      near(r.reflectance+r.transmittance,1.,2e-12,"critical lossless balance");
    });
    run("critical exit", [&]{
      auto r=oblique_incidence_stack(lambda,incident,nc,angle,pol,{});
      near(r.reflection,pol==Polarization::te?1.:-1.,2e-12,"exit r");
      near(r.transmission,pol==Polarization::te?2.:0.,2e-12,"exit tangential t");
      near(r.transmittance,0.,2e-12,"exit power");
    });
    run("critical multilayer continuous", [&]{
      std::vector<Layer> stack{{{1.2,.04},lambda*.13},{{nc,0.},lambda*.3},{{1.8,0.},lambda*.7}};
      auto exact=oblique_incidence_stack(lambda,incident,exit,angle,pol,stack);
      for(double e:{-1e-9,1e-9}){
        stack[1].index=nc*(1+e);
        auto near_c=oblique_incidence_stack(lambda,incident,exit,angle,pol,stack);
        near(near_c.reflection,exact.reflection,2e-8,"continuous r");
        near(near_c.transmission,exact.transmission,2e-8,"continuous t");
      }
      check(exact.absorptance>=0.,"passivity");
    });
    run("near grazing identical medium",[&]{
      const double grazing=std::numbers::pi/2-1e-10;
      const std::array<Layer,1> layer{{{{incident,0.},lambda*.25}}};
      auto r=oblique_incidence_stack(lambda,incident,incident,grazing,pol,layer);
      near(r.reflectance,0.,2e-12,"matched grazing R");
      near(r.transmittance,1.,2e-12,"matched grazing T");
      near(r.transmission,std::exp(Complex{0.,2*std::numbers::pi*.25*incident*std::cos(grazing)}),
           2e-12,"matched grazing phase");
    });
    run("critical subdivision invariant",[&]{
      std::array<Layer,1> one{{{{nc,0.},lambda*.25}}};
      std::vector<Layer> many(32,{{nc,0.},lambda*.25/32});
      auto single=oblique_incidence_stack(lambda,incident,exit,angle,pol,one);
      auto split=oblique_incidence_stack(lambda,incident,exit,angle,pol,many);
      near(single.reflection,split.reflection,2e-12,"subdivision r");
      near(single.transmission,split.transmission,2e-12,"subdivision t");
    });
    run("critical zero-width unchanged",[&]{
      auto r=oblique_incidence_stack(lambda,incident,exit,angle,pol,
         std::array<Layer,1>{{{{nc,0.},0.}}});
      near(r.reflectance,0.,2e-12,"zero width R");
      near(r.transmittance,1.,2e-12,"zero width T");
    });
  }
  std::cout<<"critical optic checks: "<<pass<<" passed, "<<fail<<" failed\n";
  return fail?1:0;
}
