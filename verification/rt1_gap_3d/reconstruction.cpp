#include "toxal/fem/rt1_constitutive_gap_3d.hpp"
#include <array>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace {
using namespace toxal::fem;
Point3D delta(Point3D a,Point3D b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
double det(Point3D a,Point3D b,Point3D c){return a.x*(b.y*c.z-b.z*c.y)-a.y*(b.x*c.z-b.z*c.x)+a.z*(b.x*c.y-b.y*c.x);}
double quadrature(const RT1FluxResult3D& r){
    constexpr std::array<double,5>x{.046910077030668,.230765344947158,.5,.769234655052842,.953089922969332};
    constexpr std::array<double,5>w{.118463442528095,.239314335249683,.284444444444444,.239314335249683,.118463442528095};
    long double sum=0;
    for(const auto& c:r.cells) {
        auto p=c.vertices;const auto jac=std::abs(det(delta(p[1],p[0]),delta(p[2],p[0]),delta(p[3],p[0])));
        for(unsigned i=0;i<5;++i)for(unsigned j=0;j<5;++j)for(unsigned k=0;k<5;++k){
            const double a=x[i],b=(1-a)*x[j],d=(1-a)*(1-x[j])*x[k];
            auto q=evaluate_rt1_flux_3d(c,{1-a-b-d,a,b,d});
            const long double sq=(static_cast<long double>(q.x)+2)*(q.x+2)/2 +
                static_cast<long double>(q.y)*q.y/3+static_cast<long double>(q.z)*q.z/5;
            sum+=static_cast<long double>(jac)*w[i]*w[j]*w[k]*(1-a)*(1-a)*(1-x[j])*sq;
        }
    }
    return static_cast<double>(std::sqrt(sum));
}
}
int main(){
    using namespace toxal::fem;
    using Clock=std::chrono::steady_clock;
    const double exact=std::sqrt(.1+2./3+2+1./27+1./45);
    std::cout<<std::setprecision(17)<<"subdivisions,cells,faces,actual,quadrature,analytic,max_cell_balance,max_divergence,max_trace,bernstein_ms,quadrature_ms\n";
    for(std::size_t n:{1,2,4,8}){
        auto mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        for(std::size_t i=0;i<mesh.elements.size();i+=2)std::swap(mesh.elements[i][1],mesh.elements[i][2]);
        auto faces=enumerate_rt1_flux_faces_3d(mesh);
        std::vector<std::array<double,3>> traces;
        for(const auto& f:faces){
            std::array<double,3> a{};
            for(unsigned j=0;j<3;++j){
                auto p=mesh.nodes[f.nodes[j]],normal=f.first_outward_unit_normal;
                a[j]=p.x*(p.x*normal.x+p.y*normal.y+p.z*normal.z);
            }
            traces.push_back(a);
        }
        std::vector<std::array<double,4>> src;
        for(const auto& c:mesh.elements){
            std::array<double,4>a{};for(unsigned j=0;j<4;++j)a[j]=4*mesh.nodes[c[j]].x;
            src.push_back(a);
        }
        const auto flux=reconstruct_rt1_flux_3d(mesh,traces,src);
        if(!flux.audit_pass)throw std::runtime_error("native reconstruction audit failed");
        const std::vector<SymmetricTensor3D> k(mesh.elements.size(),{2,3,5,0,0,0});
        std::vector<double> u;for(auto p:mesh.nodes)u.push_back(p.x);
        auto t=Clock::now();auto r=compute_rt1_constitutive_gap_3d(mesh,u,k,flux.cells);
        auto a=std::chrono::duration<double,std::milli>(Clock::now()-t).count();
        t=Clock::now();const auto numerical=quadrature(flux);
        auto b=std::chrono::duration<double,std::milli>(Clock::now()-t).count();
        if(std::abs(r.global_gap-exact)>1e-12 || std::abs(numerical-exact)>1e-12)
            throw std::runtime_error("gap versus independent analytic/quadrature disagreement");
        std::cout<<n<<','<<mesh.elements.size()<<','<<faces.size()<<','<<r.global_gap<<','<<numerical<<','<<exact<<','
            <<flux.maximum_cell_balance_defect_W<<','<<flux.maximum_divergence_defect_W_m3<<','<<flux.maximum_normal_trace_defect_W_m2<<','<<a<<','<<b<<'\n';
    }
}
