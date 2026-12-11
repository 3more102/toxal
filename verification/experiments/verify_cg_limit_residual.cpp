#include "toxal/linalg/conjugate_gradient.hpp"

#include <array>
#include <cmath>
#include <iostream>

int main() {
    using namespace toxal::linalg;
    const auto a=CsrMatrix::from_triplets(2,2,{{0,0,4.25},{0,1,.75},{1,0,.75},{1,1,5.5}});
    const std::array rhs{1.0,2.0};
    const auto result=solve_conjugate_gradient(a,rhs,{1,0.0,1e-16,PreconditionerType::None});
    if (result.converged || result.iterations!=1) return 1;
    const auto ax=a.multiply(result.solution);
    const double x=rhs[0]-ax[0], y=rhs[1]-ax[1];
    const double actual=std::sqrt(x*x+y*y);
    std::cout<<std::hexfloat<<result.residual_norm<<','<<actual<<'\n';
    return result.residual_norm==actual ? 0 : 2;
}
