#include "scalar_diffusion_uq_fixture.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::physics;
void check(bool v,const char* msg){if(!v)throw std::runtime_error(msg);}
int main(){try{
 auto p=fixture::problem();
 DiffusionUQOptions2D o; o.samples=12;o.conductivity={.5,2.};o.source={.1,2.};o.coarse_subdivisions=4;o.exceedance_threshold=.03;
 auto r=solve_scalar_diffusion_uq_2d(p,o,fixture::solver()),s=solve_scalar_diffusion_uq_2d(p,o,fixture::solver());
 std::vector<size_t> strata;
 for(size_t i=0;i<o.samples;i++){const auto a=r.samples[i],b=s.samples[i];check(a.source_multiplier==b.source_multiplier&&a.fine_maximum==b.fine_maximum,"repeat");
 check(a.conductivity_stratum==i,"conductivity stratum");strata.push_back(a.source_stratum);
 check(a.conductivity_multiplier>=.5+1.5*i/o.samples&&a.conductivity_multiplier<=.5+1.5*(i+1)/o.samples,"conductivity bounds");
 check(a.source_multiplier>=.1+1.9*a.source_stratum/o.samples&&a.source_multiplier<=.1+1.9*(a.source_stratum+1)/o.samples,"source bounds");}
 std::sort(strata.begin(),strata.end());for(size_t i=0;i<o.samples;i++)check(strata[i]==i,"source unique strata");
 check(r.fine_area_mean.p05<=r.fine_area_mean.p50&&r.fine_area_mean.p50<=r.fine_area_mean.p95,"quantile ordering");
 check(r.area_mean_change_rms>0&&r.fine_area_mean.sample_standard_deviation>0,"distinct spread and mesh effect");
 o.seed++;auto t=solve_scalar_diffusion_uq_2d(p,o,fixture::solver());check(t.samples[0].conductivity_multiplier!=r.samples[0].conductivity_multiplier,"seed changes points");
 o.conductivity={1,1};o.source={1,1};o.samples=3;auto d=solve_scalar_diffusion_uq_2d(p,o,fixture::solver());check(d.fine_area_mean.sample_standard_deviation==0&&d.area_mean_change_rms>0,"deterministic control");
 o.samples=1;auto e=solve_scalar_diffusion_uq_2d(p,o,fixture::solver());check(e.fine_maximum.p05==e.fine_maximum.p95&&e.fine_maximum.sample_standard_deviation==0,"singleton");
 auto rejects=[&](DiffusionUQOptions2D bad){bool yes=false;try{(void)solve_scalar_diffusion_uq_2d(p,bad);}catch(const std::invalid_argument&){yes=true;}check(yes,"rejected invalid option");};
 auto bad=o;bad.conductivity.lower=0;rejects(bad);bad=o;bad.source.upper=-1;rejects(bad);bad=o;bad.samples=0;rejects(bad);bad=o;bad.samples=4096;bad.coarse_subdivisions=64;rejects(bad);bad=o;bad.refinement_factor=1;rejects(bad);
 bool failed=false;auto solver=fixture::solver();solver.max_iterations=1;try{(void)solve_scalar_diffusion_uq_2d(p,o,solver);}catch(const std::runtime_error&){failed=true;}check(failed,"no dropped solver failures");
 std::cout<<"Native UQ seed, strata, quantiles, mesh separation, deterministic controls and invalid/failure controls passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
