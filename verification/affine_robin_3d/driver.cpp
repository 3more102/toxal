#include "toxal/fem/affine_robin_operator_3d.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
int main(){
    using namespace toxal::fem;
    std::cout<<std::setprecision(17);
    std::string name;
    while(std::cin>>name){
        std::array<Point3D,3> p{};std::array<double,3> h{},a{},u{};
        for(auto& x:p)std::cin>>x.x>>x.y>>x.z;
        for(auto& x:h)std::cin>>x;
        for(auto& x:a)std::cin>>x;
        for(auto& x:u)std::cin>>x;
        if(!std::cin)throw std::runtime_error("bad affine Robin case");
        try{
            const auto r=integrate_affine_robin_face_3d(p,h,a,u);
            std::cout<<name<<",ok,"<<r.area;
            for(auto m:r.matrix)for(auto x:m)std::cout<<','<<x;
            for(auto x:r.ambient_load)std::cout<<','<<x;
            for(auto x:r.outward_nodal_heat)std::cout<<','<<x;
            std::cout<<','<<r.net_outward_heat<<','<<r.weighted_temperature_gap<<'\n';
        }catch(const std::invalid_argument&){std::cout<<name<<",invalid\n";}
        catch(const std::overflow_error&){std::cout<<name<<",overflow\n";}
    }
}
