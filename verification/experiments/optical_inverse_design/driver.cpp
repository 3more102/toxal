#include "toxal/physics/optical_inverse_design.hpp"
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace toxal::optics;namespace fs=std::filesystem;
constexpr double scale=600e-9;
std::vector<Layer> layers(std::span<const double> n,std::span<const double>d){
 std::vector<Layer> v;for(std::size_t i=0;i<n.size();++i)v.push_back({n[i],d[i]});return v;
}
const char* status(StackDesignStatus s){
 switch(s){case StackDesignStatus::projected_stationary:return "stationary";case StackDesignStatus::iteration_limit:return "capped";case StackDesignStatus::line_search_failed:return "line_search_failed";}return "unknown";
}
int main(int argc,char**argv){
 if(argc!=2)return 2;fs::path out=argv[1];fs::create_directories(out);
 std::ofstream summary(out/"summary.csv"),design(out/"design.csv"),hist(out/"history.csv"),spectrum(out/"spectrum.csv"),bench(out/"benchmark.csv"),timing(out/"timing.csv");
 for(auto* f:{&summary,&design,&hist,&spectrum,&bench,&timing})*f<<std::setprecision(17);
 summary<<"case,family,band,seed,substrate,lower_nm,upper_nm,initial_train,final_train,status,iterations,evaluations,initial_holdout,final_holdout,initial_dense,final_dense,initial_worst,final_worst,projected_inf\n";
 design<<"case,layer,index,lo_m,hi_m,initial_m,final_m,initial_gradient,final_gradient\n";
 hist<<"case,accepted_iteration,objective,projected_inf,step,slope,evaluations\n";
 spectrum<<"case,kind,wavelength_m,weight,initial_R,final_R,initial_T,final_T\n";
 bench<<"layers,repeats,analytic_s,finite_diff_s,checksum_analytic,checksum_fd,max_abs_error\n";
 timing<<"case,seconds,evaluations\n";
 unsigned id=0;
 for(unsigned fam:{0u,1u,2u})for(unsigned band_id:{0u,1u})for(unsigned seed:{0u,1u,2u}){
  ++id;StackDesignBand b;b.length_scale_m=scale;b.incident_index=1;b.exit_index=fam==1?2.25:2.4;
  if(fam==0)b.indices={1.3,1.78};
  if(fam==1)b.indices={1.22,1.4,1.62,1.88};
  if(fam==2)b.indices={1.28,1.58,1.35,1.75,1.52,2.};
  const auto N=b.indices.size();b.min_thickness_m.assign(N,25e-9);b.max_thickness_m.assign(N,200e-9);
  const double lo=band_id?500e-9:450e-9,hi=band_id?700e-9:750e-9;
  for(unsigned i=0;i<=10;++i){b.wavelengths_m.push_back(lo+(hi-lo)*i/10);b.weights.push_back(fam==2?1.+.7*(1-std::abs(2.*i/10-1.)):1.);}
  std::vector<double> start(N);
  for(std::size_t i=0;i<N;++i)start[i]=seed==0?50e-9:seed==1?scale/(4*b.indices[i]):(90+15*(i%3))*1e-9;
  const auto initial=evaluate_stack_design(b,start);
  StackDesignOptions o;o.max_iterations=500;o.projected_gradient_tolerance=1e-8;o.initial_step=.1;o.max_step=10;
  auto t=std::chrono::steady_clock::now();auto r=optimize_transparent_stack(b,start,o);
  const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  auto a=layers(b.indices,start),z=layers(b.indices,r.thickness_m);
  double hi0=0,hi1=0,d0=0,d1=0,max0=0,max1=0;
  const auto record=[&](const char* kind,double wl,double weight){
   auto x=normal_incidence_stack(wl,1,b.exit_index,a),y=normal_incidence_stack(wl,1,b.exit_index,z);
   spectrum<<id<<','<<kind<<','<<wl<<','<<weight<<','<<x.reflectance<<','<<y.reflectance<<','<<x.transmittance<<','<<y.transmittance<<'\n';
   return std::pair{x.reflectance,y.reflectance};
  };
  for(unsigned k=0;k<=10;++k)record("train",b.wavelengths_m[k],b.weights[k]);
  for(unsigned k=0;k<10;++k){auto [x,y]=record("heldout",lo+(hi-lo)*(k+.5)/10,1.);hi0+=x/10;hi1+=y/10;}
  for(unsigned k=0;k<=120;++k){auto [x,y]=record("dense",lo+(hi-lo)*k/120,1.);d0+=x/121;d1+=y/121;max0=std::max(max0,x);max1=std::max(max1,y);}
  summary<<id<<','<<fam<<','<<band_id<<','<<seed<<','<<b.exit_index<<','<<lo*1e9<<','<<hi*1e9<<','<<initial.weighted_mean_reflectance<<','<<r.objective.weighted_mean_reflectance<<','<<status(r.status)<<','<<r.history.back().accepted_iteration<<','<<r.objective_evaluations<<','<<hi0<<','<<hi1<<','<<d0<<','<<d1<<','<<max0<<','<<max1<<','<<r.history.back().projected_gradient_inf<<'\n';
  timing<<id<<','<<elapsed<<','<<r.objective_evaluations<<'\n';
  for(std::size_t i=0;i<N;++i)design<<id<<','<<i<<','<<b.indices[i]<<','<<b.min_thickness_m[i]<<','<<b.max_thickness_m[i]<<','<<start[i]<<','<<r.thickness_m[i]<<','<<initial.gradient[i]<<','<<r.objective.gradient[i]<<'\n';
  for(auto q:r.history)hist<<id<<','<<q.accepted_iteration<<','<<q.objective<<','<<q.projected_gradient_inf<<','<<q.accepted_step<<','<<q.accepted_directional_derivative<<','<<q.objective_evaluations<<'\n';
 }
 // Scaling/cost of full gradient vs central finite differences of native
 // forward solver: benign transparent film sequences, fixed wavelength.
 for(std::size_t N:{8u,32u,128u,512u}){
  std::vector<double> n(N),d(N);for(std::size_t j=0;j<N;++j){n[j]=1.33+.05*(j%5);d[j]=(35.+3.*(j%13))*1e-9;}
  const auto base=layers(n,d);constexpr int reps=12;double gsum=0,fsum=0,error=0;
  auto t=std::chrono::steady_clock::now();
  for(int k=0;k<reps;++k){auto g=normal_transparent_stack_thickness_gradient(scale,1,1.55,n,d,scale);for(double x:g.reflectance_gradient)gsum+=x;}
  double analytic=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  auto ref=normal_transparent_stack_thickness_gradient(scale,1,1.55,n,d,scale);
  t=std::chrono::steady_clock::now();
  for(int k=0;k<reps;++k){
   auto l=base;for(std::size_t j=0;j<N;++j){
    const double h=1e-6*scale;l[j].thickness_m=d[j]+h;double plus=normal_incidence_stack(scale,1,1.55,l).reflectance;
    l[j].thickness_m=d[j]-h;double minus=normal_incidence_stack(scale,1,1.55,l).reflectance;l[j].thickness_m=d[j];
    double g=(plus-minus)/2e-6;fsum+=g;error=std::max(error,std::abs(g-ref.reflectance_gradient[j]));
   }
  }
  double fd=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
  bench<<N<<','<<reps<<','<<analytic<<','<<fd<<','<<gsum<<','<<fsum<<','<<error<<'\n';
 }
 std::cout<<id<<" independently bounded broadband local optimization configurations\n";
}
