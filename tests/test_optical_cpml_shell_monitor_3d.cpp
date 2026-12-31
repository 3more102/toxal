#include "toxal/physics/optical_fdtd_cpml_3d.hpp"
#include "toxal/physics/optical_fdtd_1d.hpp"
#include <cmath>
#include <numeric>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void req(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){try{
 OpticalFdtd3DGrid g{{9,8,7},{1e-6,1.2e-6,.9e-6},1.7};double dt=.4e-6/optical_speed_of_light;
 OpticalCpml3DProfile p{{2,2,2},{.4/dt,.5/dt,.3/dt},{.02/dt,.08/dt,.1/dt},{2,1.5,3},3};
 OpticalFdtd3DState f;size_t n=9*8*7;
 for(size_t a=0;a<3;a++){f.electric[a].resize(n);f.scaled_magnetic_half[a].resize(n);for(size_t i=0;i<n;i++){f.electric[a][i]=std::sin(.21*i+.8*a);f.scaled_magnetic_half[a][i]=.3*std::cos(.17*i-a);}}
 auto q=initialize_optical_cpml_3d(f);
 auto old=solve_optical_fdtd_cpml_3d(g,dt,p,q,41);auto r=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,41,{5,36,7});
 req(r.simulation.state.field.electric==old.state.field.electric&&r.simulation.state.field.scaled_magnetic_half==old.state.field.scaled_magnetic_half&&r.simulation.state.electric_memory==old.state.electric_memory&&r.simulation.state.magnetic_memory_half==old.state.magnetic_memory_half,"monitor bitwise stepping invariant");
 req(r.snapshots.size()==6&&r.snapshots.front().step==5&&r.snapshots.back().step==36,"window snapshot contract");
 req(std::accumulate(r.counts.electric_samples.begin(),r.counts.electric_samples.end(),size_t{})==3*n,"E count");
 req(std::accumulate(r.counts.magnetic_samples.begin(),r.counts.magnetic_samples.end(),size_t{})==3*n,"H count");
 req(r.counts.electric_samples[3]>0&&r.counts.magnetic_samples[3]>0,"corner samples");
 auto dense=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,41,{5,36,1});
 for(size_t k=0;k<4;k++){req(r.discrete_integral[k]==dense.discrete_integral[k],"stride invariant integral");
 req(r.sampling_difference[k]<=r.sampling_error_bound[k],"range bound");
 req(dense.sampling_difference[k]==0,"every sample integration identical");}
 auto whole=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,41,{0,41,20});
 auto sum=[](auto a){return std::accumulate(a.begin(),a.end(),0.);};
 req(std::abs(sum(whole.snapshots.front().field_energy_proxy)-old.initial_energy_proxy)<1e-28,"initial shell partition");
 req(std::abs(sum(whole.snapshots.back().field_energy_proxy)-old.final_energy_proxy)<1e-28,"final shell partition");
 auto single=solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,0,{0,0,9});
 req(single.snapshots.size()==1&&sum(single.discrete_integral)==0,"zero-duration window");
 auto no=p;no.thickness_cells={0,0,0};no.peak_rate_per_s={0,0,0};no.alpha_rate_per_s={0,0,0};no.peak_kappa={1,1,1};
 auto z=solve_monitored_optical_fdtd_cpml_3d(g,dt,no,q,3,{0,3,1});
 req(z.counts.electric_samples[0]==3*n&&z.counts.magnetic_samples[0]==3*n&&z.counts.active_histories[0]==0,"zero collars");
 auto geometric=p;geometric.peak_rate_per_s={0,0,0};geometric.alpha_rate_per_s={0,0,0};geometric.peak_kappa={1,1,1};
 auto no_damping=solve_monitored_optical_fdtd_cpml_3d(g,dt,geometric,q,3,{0,3,2});
 req(no_damping.counts.electric_samples==r.counts.electric_samples&&std::accumulate(no_damping.counts.active_histories.begin(),no_damping.counts.active_histories.end(),size_t{})==0,"geometric not active support");
 auto bad=[&](auto w){try{(void)solve_monitored_optical_fdtd_cpml_3d(g,dt,p,q,41,w);return false;}catch(const std::invalid_argument&){return true;}};
 req(bad(OpticalCpmlShellWindow3D{9,8,1})&&bad(OpticalCpmlShellWindow3D{0,42,1})&&bad(OpticalCpmlShellWindow3D{0,41,0}),"invalid windows");
 std::cout<<"Native CPML shell partition, staggered counts, stride bound, window and unchanged stepping controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
