#include "toxal/model/tabulated_thermal_material_3d.hpp"
#include <chrono>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
using namespace toxal::model;
int main(){
    using clock=std::chrono::steady_clock;
    std::cout<<"workload,method,repeat,queries,microseconds,scaled_checksum\n";
    for(bool extreme:{false,true}){
        std::ostringstream text;text<<std::setprecision(17)<<"TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
        const int n=extreme?64:1024;
        for(int i=0;i<n;++i)
            text<<(extreme?double(i+1):250.+.25*i)<<' '<<(extreme?(i<32?0x1p60:1.):1.e6+(i%7)*125000)
                <<" 1 1 1 0 0 0\n";
        if(extreme)text<<0x1p60<<" 1 1 1 1 0 0 0\n";
        for(bool grouped:{false,true}){
            std::istringstream s(text.str());
            auto f=grouped?read_tabulated_thermal_material_3d_grouped(s):read_tabulated_thermal_material_3d(s);
            for(int r=0;r<=5;++r){
                double checksum=0;
                const auto start=clock::now();
                constexpr int count=2000;
                for(int i=0;i<count;++i){
                    double a,b;
                    if(extreme){a=1+(i%17);b=0x1p60;}
                    else{a=250+.25*(i%64);b=500-.25*(i%64);}
                    checksum+=f.enthalpy_secant(a,b)/(extreme?1.:1.e6);
                }
                const double us=std::chrono::duration<double,std::micro>(clock::now()-start).count();
                if(!std::isfinite(checksum))return 1;
                if(r)std::cout<<(extreme?"extreme":"ordinary")<<','<<(grouped?"grouped":"sequential")<<','<<r<<','<<count<<','<<us<<','<<std::setprecision(17)<<checksum<<'\n';
            }
        }
    }
}
