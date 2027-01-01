#include "toxal/fem/p1_flux_3d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <random>
#include <cmath>
using namespace toxal::fem;
int main(){
    std::mt19937_64 rng(20270101);
    std::cout<<std::setprecision(17);
    std::cout<<"id,a,b,c,s,t,u,mode,n0,n1,n2,n3";
    for(int j=0;j<4;++j)for(const char* k:{"xx","yy","zz","xy","xz","yz"})std::cout<<",k"<<j<<k;
    std::cout<<",gx,gy,gz,qx,qy,qz\n";
    for(int i=0;i<160;++i){
        const bool variable=i%3==0;
        const double a=variable?1.:std::ldexp(1.,i%5-2);
        const double b=variable?1.:std::ldexp(1.,i%7-3);
        const double c=variable?1.:std::ldexp(1.,i%3-1);
        const double s=variable?0.:static_cast<double>(static_cast<int>(rng()%9)-4)/4;
        const double t=variable?0.:static_cast<double>(static_cast<int>(rng()%9)-4)/4;
        const double u=variable?0.:static_cast<double>(static_cast<int>(rng()%9)-4)/4;
        ScalarDiffusion3DProblem p;
        p.mesh={{{0,0,0},{a,0,0},{s,b,0},{t,u,c}},{{0,1,2,3}}};
        std::array<double,4> v{};
        for(auto& x:v)x=std::ldexp(static_cast<double>(static_cast<int>(rng()%17)-8)/8,static_cast<int>(rng()%1001)-500);
        std::array<SymmetricTensor3D,4> k{};
        for(auto& q:k){
            const auto x=std::ldexp(1.,static_cast<int>(rng()%201)-100);
            const auto y=std::ldexp(1.,static_cast<int>(rng()%201)-100);
            const auto z=std::ldexp(1.,static_cast<int>(rng()%201)-100);
            q={2*x*x,2*y*y,2*z*z,x*y/4,x*z/2,y*z/4};
        }
        if(variable) p.diffusivity_tensor=[&](double x,double y,double z){
            return k[x>0.5?1:y>0.5?2:z>0.5?3:0];};
        else p.cell_diffusivity_tensors={k[0]};
        const auto q=evaluate_p1_tetrahedral_flux_3d(p,v)[0];
        std::cout<<i<<','<<a<<','<<b<<','<<c<<','<<s<<','<<t<<','<<u<<','<<variable;
        for(const auto x:v)std::cout<<','<<x;
        for(const auto& x:k)std::cout<<','<<x.xx<<','<<x.yy<<','<<x.zz<<','<<x.xy<<','<<x.xz<<','<<x.yz;
        std::cout<<','<<q.gradient.x<<','<<q.gradient.y<<','<<q.gradient.z<<','<<q.flux.x<<','<<q.flux.y<<','<<q.flux.z<<'\n';
    }
}
