#include "toxal/fem/diffusion_2d.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>

using namespace toxal::fem;
using Field = std::function<double(double,double)>;
struct Case {
    const char* name;
    Field k, source, exact;
    bool full_boundary, robin;
    double limit;
};

int main() {
    constexpr double pi = std::numbers::pi;
    auto one = [](double,double){return 1.;};
    auto zero = [](double,double){return 0.;};
    auto hot = [](double x,double y){return std::sin(pi*x)*std::sin(pi*y);};
    const Case cases[] = {
        {"heated_plate", one, [=](double x,double y){return 2*pi*pi*hot(x,y);}, hot,true,false,.001},
        {"electrostatic",one,zero,[](double x,double y){
            return std::sin(pi*x)*std::sinh(pi*y)/std::sinh(pi);},true,false,.001},
        {"composite_wall",[](double x,double){return x<.5?1.:10.;},zero,
            [](double x,double){return x<.5?20*x/11.:(9+2*x)/11.;},false,false,1.e-9},
        {"convective_slab",one,zero,[](double x,double){return 1.-.75*x;},false,true,1.e-9},
        {"graded_diffusion",[](double x,double){return 1.+x;},zero,
            [](double x,double){return std::log1p(x)/std::log(2.);},false,false,.0002}
    };
    std::cout<<std::setprecision(12)<<"case,n,triangles,iterations,true_residual,centroid_rms,order\n";
    for(const auto& c:cases){
        double previous=0;
        for(unsigned n:{4,8,16,32,64}){
            auto domain=make_rectangle_mesh_2d(0,1,0,1,n,n);
            ScalarDiffusion2DProblem p;
            p.mesh=domain.mesh;
            p.diffusivity=c.k;
            p.source=c.source;
            for(auto edge:domain.boundary_edges){
                const auto a=p.mesh.nodes[edge[0]], b=p.mesh.nodes[edge[1]];
                if(c.robin && a.x==1 && b.x==1){
                    p.robin_conditions.push_back({edge,[](double,double){return 3.;},zero});
                }else if(a.x==b.x || c.full_boundary){
                    p.dirichlet_edges.push_back({edge,c.exact});
                }
            }
            auto r=solve_scalar_diffusion_2d(p,{3000,1e-13,1e-14,toxal::linalg::PreconditionerType::Jacobi});
            auto& solver=r.linear_solver;
            if(!solver.converged || !std::isfinite(solver.residual_norm)) throw std::runtime_error(c.name);
            double ss=0;
            for(const auto& tri:p.mesh.elements){
                double x=0,y=0,u=0;
                for(auto i:tri){x+=p.mesh.nodes[i].x;y+=p.mesh.nodes[i].y;u+=r.values.at(i);}
                double e=u/3-c.exact(x/3,y/3);
                ss+=e*e;
            }
            double rms=std::sqrt(ss/p.mesh.elements.size());
            if(n>=16 && c.limit>1e-9 && !(rms<previous/3.6)) throw std::runtime_error(c.name);
            if(!std::isfinite(rms) || (n==64 && rms>c.limit)) throw std::runtime_error(c.name);
            std::cout<<c.name<<','<<n<<','<<p.mesh.elements.size()<<','<<solver.iterations<<','
                     <<solver.residual_norm<<','<<rms<<',';
            if(previous>1e-10 && rms>1e-10) std::cout<<std::log2(previous/rms);
            std::cout<<std::endl;
            previous=rms;
        }
    }
}
