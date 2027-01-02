#include "toxal/physics/optics.hpp"
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
int main() {
    std::string o,e,p,g;
    while(std::cin>>o>>e>>p>>g) {
        try {
            auto z=toxal::optics::drude_permittivity(std::strtod(o.c_str(),nullptr),
                std::strtod(e.c_str(),nullptr),std::strtod(p.c_str(),nullptr),std::strtod(g.c_str(),nullptr));
            std::cout<<"ok "<<std::hexfloat<<z.real()<<' '<<z.imag()<<'\n';
        } catch(const std::invalid_argument&) { std::cout<<"invalid\n"; }
          catch(const std::overflow_error&) { std::cout<<"overflow\n"; }
    }
}
