// Standalone Linux benchmark. stdout: deterministic diagnostics and nodal bytes.
// stderr: solver seconds and peak process RSS (KiB). See verification notes.
#include "toxal/fem/adaptive_nonlinear_heat_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <sys/resource.h>
int main(int argc,char** argv) {
    using namespace toxal::fem;
    using Clock=std::chrono::steady_clock;
    const std::string_view size=argc==2 ? argv[1] : "";
    const unsigned n=size=="16" ? 16 : size=="32" ? 32 : size=="48" ? 48 : size=="64" ? 64 : 0;
    if (n==0) {
        std::cerr<<"usage: benchmark_nonlinear_adaptive_field_3d <16|32|48|64>\n";
        return 64;
    }
    TransientHeat3DProblem problem;
    problem.diffusion.mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
    problem.initial_temperature={-1.};
    problem.time_dependent_source=[](double,double,double,double){return 16.;};
    const NonlinearHeatMaterial3D material{[](double){return SymmetricTensor3D{2,2,2,0,0,0};},
                                          [](double,double){return 4.;}};
    NonlinearHeatControllerOptions3D options;
    options.end_time=.125;
    options.tolerance_kelvin=1e-5;
    options.step_options.max_abs_physical_balance_joules=1e-8;
    NonlinearHeatControllerState3D state{0.,.125,std::vector<double>(problem.diffusion.mesh.nodes.size(),300.),0,0};
    const auto start=Clock::now();
    const auto trial=advance_adaptive_nonlinear_heat_3d(problem,material,options,state);
    const double seconds=std::chrono::duration<double>(Clock::now()-start).count();
    rusage rss{};
    if (getrusage(RUSAGE_SELF,&rss)!=0 || !trial || trial->attempts.size()!=1 || state.time!=.125) return 1;
    double err{};
    for(double t:state.temperature) err=std::max(err,std::abs(t-300.5));
    if(err>1e-7 || problem.initial_temperature!=std::vector<double>{-1.}) return 2;
    std::cout<<std::setprecision(17)<<problem.diffusion.mesh.elements.size()<<' '<<state.temperature.size()<<' '<<err<<' '<<*trial->attempts.back().estimated_error_kelvin;
    for(const auto& b:trial->accepted_half_budgets)
        std::cout<<' '<<b.time<<' '<<b.source_energy<<' '<<b.heat_content<<' '<<b.balance_residual;
    std::cout<<'\n';
    std::cout.write(reinterpret_cast<const char*>(state.temperature.data()),state.temperature.size()*sizeof(double));
    std::cerr<<std::fixed<<std::setprecision(6)<<seconds<<' '<<rss.ru_maxrss<<'\n';
}
