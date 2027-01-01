#include "toxal/fem/error_norms_3d.hpp"
#include "toxal/fem/p1_discrepancy_3d.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
int main() {
    using namespace toxal::fem;
    using Clock=std::chrono::steady_clock;
    const ExactScalarField3D reference{
        [](double x,double y,double z){return 2+x-2*y+z;},
        [](double,double,double){return 1.;},
        [](double,double,double){return -2.;},
        [](double,double,double){return 1.;}};
    std::cout<<std::setprecision(17)<<"subdivisions,elements,repetitions,callback_l2,discrete_l2,callback_gradient,discrete_gradient,callback_median_ms,discrete_median_ms\n";
    for(std::size_t n:{2,4,8,12}) {
        const auto mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        std::vector<double> lhs,rhs;
        for(const auto& p:mesh.nodes) {
            lhs.push_back(p.x+p.y+p.z);
            rhs.push_back(reference.value(p.x,p.y,p.z));
        }
        std::array<double,5> old_ms{},new_ms{};
        ErrorNorms3D old;
        P1DiscrepancyNorms3D fresh;
        for(std::size_t j=0;j<old_ms.size();++j) {
            auto run_old=[&]{
                const auto t=Clock::now(); old=compute_error_norms_3d(mesh,lhs,reference);
                old_ms[j]=std::chrono::duration<double,std::milli>(Clock::now()-t).count();};
            auto run_new=[&]{
                const auto t=Clock::now();fresh=compute_p1_discrepancy_3d(mesh,lhs,rhs).total;
                new_ms[j]=std::chrono::duration<double,std::milli>(Clock::now()-t).count();};
            if(j%2==0) {run_old();run_new();} else {run_new();run_old();}
            if(std::abs(old.l2-fresh.l2)>1e-12 ||
                std::abs(old.h1_seminorm-fresh.gradient_l2)>1e-12)
                throw std::runtime_error("callback versus exact discrete disagreement");
        }
        std::sort(old_ms.begin(),old_ms.end()); std::sort(new_ms.begin(),new_ms.end());
        std::cout<<n<<','<<mesh.elements.size()<<','<<old_ms.size()<<','<<old.l2<<','<<fresh.l2<<','<<old.h1_seminorm<<','<<fresh.gradient_l2<<','<<old_ms[2]<<','<<new_ms[2]<<'\n';
    }
}
