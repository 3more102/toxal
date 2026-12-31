#pragma once
#include "toxal/physics/semiconductor_drift_diffusion_1d.hpp"
#include <cmath>
namespace fixture {
using namespace toxal::physics;
constexpr double q=1.602176634e-19;
inline SemiconductorDriftDiffusion1DProblem problem(size_t n,int kind,double left,double right){
 SemiconductorDriftDiffusion1DProblem p{1e-5,11.7,300,1e16,.135,.048,std::vector<double>(n),left,right};
 for(size_t i=0;i<n;i++){double x=double(i)/(n-1);if(kind==1)p.net_doping_per_m3[i]=1e18*(x<.5?-1:1);else if(kind==2)p.net_doping_per_m3[i]=1e18;else p.net_doping_per_m3[i]=0;}
 return p;
}
inline std::vector<SemiconductorFixedSheetCharge1D> sheets(SemiconductorDriftDiffusion1DProblem& p,int kind,double magnitude){
 size_t n=p.net_doping_per_m3.size();double Q=q*p.intrinsic_density_per_m3*p.length_m;
 if(kind==0)return {{n/2,Q*magnitude}};
 if(kind==1)return {{n/4,-Q*magnitude},{n/2,Q*magnitude*.5},{3*n/4,Q*magnitude*.5}};
 if(kind==2)return {{n/2,0}};
 p.net_doping_per_m3[n/2]=1e20;
 return {{n/2,-q*p.length_m/(n-1)*1e20}};
}
inline SemiconductorDriftDiffusion1DOptions options(){SemiconductorDriftDiffusion1DOptions o;o.relative_tolerance=1e-10;o.max_gummel_iterations=300;return o;}
}
