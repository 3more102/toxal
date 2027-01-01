#include "toxal/model/tabulated_thermal_material_3d.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

using namespace toxal::model;
int main(int argc,char**argv){
    if(argc!=2)return 2;
    const std::string d=argv[1];
    std::ofstream tables(d+"/tables.csv"),queries(d+"/queries.csv");
    if(!tables||!queries)return 2;
    tables<<"table,kind,knot,temperature,capacity\n";
    queries<<"table,query,left,right,sequential,grouped,reverse_sequential,reverse_grouped\n";
    tables<<std::hexfloat;queries<<std::hexfloat;
    std::size_t ti=0,qi=0;
    const auto table=[&](std::string type,std::vector<double> t,std::vector<double> c,std::vector<std::pair<double,double>> extra={}){
        std::ostringstream text;
        text<<std::setprecision(std::numeric_limits<double>::max_digits10)<<"TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
        for(std::size_t i=0;i<t.size();++i){
            text<<t[i]<<' '<<c[i]<<" 1 1 1 0 0 0\n";
            tables<<ti<<','<<type<<','<<i<<','<<t[i]<<','<<c[i]<<'\n';
        }
        std::istringstream a(text.str()),b(text.str());
        auto seq=read_tabulated_thermal_material_3d(a),grp=read_tabulated_thermal_material_3d_grouped(b);
        extra.emplace_back(t.front(),t.back());
        extra.emplace_back(t.front(),t.front());
        extra.emplace_back(t.back(),t.back());
        extra.emplace_back(t[t.size()/2],t.back());
        extra.emplace_back(t.front(),t[t.size()/2]);
        for(std::size_t i:{std::size_t(1),t.size()/2,t.size()-1}){
            const auto lo=t[i-1],hi=t[i],p=std::nextafter(lo,hi),q=std::nextafter(hi,lo);
            extra.emplace_back(p,p);extra.emplace_back(q,q);
            extra.emplace_back(p,hi);extra.emplace_back(lo,q);
        }
        for(auto [u,v]:extra){
            queries<<ti<<','<<qi++<<','<<u<<','<<v<<','<<seq.enthalpy_secant(u,v)<<','
            <<grp.enthalpy_secant(u,v)<<','<<seq.enthalpy_secant(v,u)<<','<<grp.enthalpy_secant(v,u)<<'\n';
        }
        ++ti;
    };
    table("ordinary",{300,310,330,400},{100,200,240,380},{{300,320},{305,375}});
    for(int n:{17,33,65}){
        std::vector<double>t,c;
        for(int i=0;i<n;++i){t.push_back(250+2.5*i);c.push_back(1.e6+(i%7)*125000);}
        table("ordinary",t,c);
    }
    for(int e:{20,40,60,100,300,500,900,1000}){
        const auto h=std::scalbn(1.,e);
        for(int n:{3,17,33,65}){
            std::vector<double>t,c;
            for(int i=1;i<=n;++i){t.push_back(i);c.push_back(i<=(n+1)/2?h:1.);}
            t.push_back(h);c.push_back(1.);
            table("long_plateau",t,c);
            // Reversed magnitude contrast tests the opposite interpolant tail.
            for(double&v:c)v=(v==h?1.:h);
            table("reverse_plateau",t,c);
        }
        table("point_tail",{1,h},{h,1});
        table("point_rise",{1,h},{1,h});
    }
    for(int e:{512,700,900,1000,1020}){
        const double small=std::scalbn(1.,-e),large=std::scalbn(1.,e);
        table("tiny_weight",{small,2*small,4*small,large},{large,large,small,small});
        table("tiny_rise",{small,large},{small,large},{{2*small,2*small},{4*small,4*small}});
        std::vector<double>t,c;
        for(int i=1;i<=33;++i){t.push_back(i*small);c.push_back(i<=16?large:small);}
        t.push_back(large);c.push_back(small);
        table("tiny_grouped",t,c);
    }
    // Finite capacity near DBL_MAX, where direct unscaled integral risks overflow.
    const double high=std::numeric_limits<double>::max();
    table("max_capacity",{300,310,400},{high,high/2,high});
    std::cout<<ti<<" tables, "<<qi<<" queries\n";
    return !(tables&&queries);
}
