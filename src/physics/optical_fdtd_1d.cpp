#include "toxal/physics/optical_fdtd_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
void positive(double value) {
    if (!(value>0.0)||!std::isfinite(value))
        throw std::invalid_argument("expected finite positive FDTD input");
}
void finite_field(double value) {
    if (!std::isfinite(value))
        throw std::overflow_error("nonfinite FDTD state");
}
// Conserved staggered quadratic, written as a sum of positive terms
// for strict CFL. Equivalent on a periodic grid to
// dx/2 sum(eps E^2 + H^- (H^- - s D E)).
double modified_energy(double dx,double s,std::span<const double> eps,
                       std::span<const double> electric,std::span<const double> magnetic) {
    long double total=0;
    const long double wide_s=s;
    for (std::size_t i=0;i<electric.size();++i) {
        const auto j=i+1==electric.size()?0:i+1;
        const long double a=electric[i],b=electric[j];
        const long double mid=static_cast<long double>(magnetic[i])-wide_s*(b-a)/2;
        const long double plus=wide_s*(a+b)/2;
        const long double residual=static_cast<long double>(eps[i])-wide_s*wide_s;
        total+=mid*mid+plus*plus+residual*a*a;
    }
    const long double result=static_cast<long double>(dx)*total/2;
    if (!std::isfinite(result)||result>std::numeric_limits<double>::max())
        throw std::overflow_error("unrepresentable FDTD modified energy");
    return static_cast<double>(result);
}
}
OpticalFdtd1DResult solve_optical_fdtd_1d_periodic(
    double dx,double dt,std::span<const double> eps,std::span<const double> input_e,
    std::span<const double> input_h,std::size_t steps) {
    positive(dx);positive(dt);
    const auto n=eps.size();
    if (n<2||input_e.size()!=n||input_h.size()!=n)
        throw std::invalid_argument("FDTD periodic grid requires equal spans of at least two nodes");
    double minimum=std::numeric_limits<double>::infinity();
    for (std::size_t i=0;i<n;++i) {
        positive(eps[i]);
        if (!std::isfinite(input_e[i])||!std::isfinite(input_h[i]))
            throw std::invalid_argument("nonfinite initial FDTD field");
        minimum=std::min(minimum,eps[i]);
    }
    const long double wide_s=static_cast<long double>(optical_speed_of_light)*dt/dx;
    const double s=static_cast<double>(wide_s);
    const long double ratio=static_cast<long double>(s)/std::sqrt(static_cast<long double>(minimum));
    constexpr long double limit=1-8*std::numeric_limits<double>::epsilon();
    if (!(s>0.0)||!std::isfinite(s)||!(ratio<limit))
        throw std::invalid_argument("FDTD Courant ratio must be strictly below one (roundoff margin)");
    std::vector<double> e(input_e.begin(),input_e.end()),h(input_h.begin(),input_h.end());
    const double initial=modified_energy(dx,s,eps,e,h);
    std::vector<double> inv(n);
    for (std::size_t i=0;i<n;++i) inv[i]=s/eps[i];
    for (std::size_t step=0;step<steps;++step) {
        for (std::size_t i=0;i+1<n;++i) {
            h[i]-=s*(e[i+1]-e[i]);
            finite_field(h[i]);
        }
        h.back()-=s*(e.front()-e.back());finite_field(h.back());
        e.front()-=inv.front()*(h.front()-h.back());finite_field(e.front());
        for (std::size_t i=1;i<n;++i) {
            e[i]-=inv[i]*(h[i]-h[i-1]);
            finite_field(e[i]);
        }
    }
    const double final=modified_energy(dx,s,eps,e,h);
    return {std::move(e),std::move(h),static_cast<double>(ratio),initial,final};
}
}
