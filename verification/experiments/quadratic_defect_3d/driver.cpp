#include "toxal/fem/quadratic_defect_3d.hpp"
#include <iomanip>
#include <iostream>
#include <random>
#include <cmath>
using namespace toxal::fem;
int main() {
    std::cout<<std::setprecision(17);
    std::mt19937_64 rng(20270101);
    std::cout<<"id,a,b,c,s,t,u,orientation,d0,d1,d2,d3,e01,e02,e03,e12,e13,e23,l2,semi,h1\n";
    for(int k=0;k<128;++k) {
        const double a=std::ldexp(1.0,k%7-3), b=std::ldexp(1.0,k%5-2), c=std::ldexp(1.0,k%3-1);
        const double s=static_cast<double>(static_cast<int>(rng()%9)-4)/8,
                     t=static_cast<double>(static_cast<int>(rng()%9)-4)/8,
                     u=static_cast<double>(static_cast<int>(rng()%9)-4)/8;
        TetrahedralMesh3D m{{{0,0,0},{a,0,0},{s,b,0},{t,u,c}},{{0,1,2,3}}};
        if(k%2) m.elements[0]={2,0,3,1};
        std::vector<double>d(4),e(6);
        const int scale=(k%11-5)*20;
        for(auto& x:d)x=std::ldexp(static_cast<double>(static_cast<int>(rng()%33)-16)/8,scale);
        for(auto& x:e)x=std::ldexp(static_cast<double>(static_cast<int>(rng()%33)-16)/8,scale);
        if(k%16==0) {for(auto& x:d)x=std::ldexp(1.0,scale); for(auto& x:e)x=0;}
        const auto n=compute_quadratic_defect_norms_3d(m,d,e);
        std::cout<<k<<','<<a<<','<<b<<','<<c<<','<<s<<','<<t<<','<<u<<','<<(k%2);
        for(auto x:d)std::cout<<','<<x;
        for(auto x:e)std::cout<<','<<x;
        std::cout<<','<<n.l2<<','<<n.h1_seminorm<<','<<n.h1<<'\n';
    }
    std::cerr<<"n,tetrahedra,vertices,edges,l2,semi,h1\n";
    for(std::size_t n:{1,2,4,8,16}){
        const auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
        const auto edges=quadratic_defect_edges_3d(m);
        std::vector<double>d(m.nodes.size(),0),e;
        for(const auto p:edges){const auto x=m.nodes[p[0]].x-m.nodes[p[1]].x;e.push_back(-x*x/4);}
        const auto a=compute_quadratic_defect_norms_3d(m,d,e);
        std::cerr<<std::setprecision(17)<<n<<','<<m.elements.size()<<','<<m.nodes.size()<<','<<edges.size()<<','<<a.l2<<','<<a.h1_seminorm<<','<<a.h1<<'\n';
    }
}
