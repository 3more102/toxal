#include "toxal/fem/p1_flux_3d.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
namespace toxal::fem {
std::vector<P1TetrahedralFlux3D> evaluate_p1_tetrahedral_flux_3d_baseline(
    const ScalarDiffusion3DProblem&,std::span<const double>);
}
using namespace toxal::fem;
using Clock=std::chrono::steady_clock;
int main(){
    std::cout<<std::setprecision(17)<<"n,cells,baseline_median_ms,exact_median_ms,max_abs_difference\n";
    for(std::size_t n:{4,8,16}){
        ScalarDiffusion3DProblem p;
        p.mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        p.diffusivity_tensor=[](double x,double y,double z){return SymmetricTensor3D{2+x,3+y,4+z,0.25,0.125,0.5};};
        std::vector<double> u;
        for(auto x:p.mesh.nodes)u.push_back(2+x.x-2*x.y+3*x.z);
        std::vector<double> old_ms,new_ms;
        double err=0;
        for(int repeat=0;repeat<5;++repeat){
            std::vector<P1TetrahedralFlux3D> old,now;
            const auto timed=[&](bool exact){
                const auto start=Clock::now();
                if(exact)now=evaluate_p1_tetrahedral_flux_3d(p,u);else old=evaluate_p1_tetrahedral_flux_3d_baseline(p,u);
                return std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            };
            if(repeat%2){new_ms.push_back(timed(true));old_ms.push_back(timed(false));}
            else {old_ms.push_back(timed(false));new_ms.push_back(timed(true));}
            if(old.size()!=now.size())return 1;
            for(std::size_t j=0;j<old.size();++j)for(double d:{
                old[j].gradient.x-now[j].gradient.x,old[j].gradient.y-now[j].gradient.y,old[j].gradient.z-now[j].gradient.z,
                old[j].flux.x-now[j].flux.x,old[j].flux.y-now[j].flux.y,old[j].flux.z-now[j].flux.z})err=std::max(err,std::abs(d));
        }
        std::sort(old_ms.begin(),old_ms.end());std::sort(new_ms.begin(),new_ms.end());
        std::cout<<n<<','<<p.mesh.elements.size()<<','<<old_ms[2]<<','<<new_ms[2]<<','<<err<<'\n';
        if(err>1e-12)return 2;
    }
}
