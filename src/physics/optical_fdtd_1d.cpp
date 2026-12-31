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
namespace {
// Positive modified energy with half electric mass at the ends, no wrap edge.
double open_energy(double dx,double s,std::span<const double> eps,
                   std::span<const double> e,std::span<const double> h) {
    long double total=0;
    const long double sw=s;
    for(std::size_t i=0;i<h.size();++i) {
        const long double a=e[i],b=e[i+1];
        const long double mid=static_cast<long double>(h[i])-sw*(b-a)/2;
        const long double plus=sw*(a+b)/2;
        total+=mid*mid+plus*plus;
    }
    for(std::size_t i=0;i<e.size();++i) {
        const long double weight=(i==0||i+1==e.size())?.5L:1.L;
        total+=weight*(static_cast<long double>(eps[i])-sw*sw)*e[i]*e[i];
    }
    const long double result=static_cast<long double>(dx)*total/2;
    if(!std::isfinite(result)||result>std::numeric_limits<double>::max())
        throw std::overflow_error("unrepresentable open FDTD modified energy");
    return static_cast<double>(result);
}

double checked_removed(long double quantity) {
    if(!std::isfinite(quantity)||quantity>std::numeric_limits<double>::max())
        throw std::overflow_error("unrepresentable open FDTD removed energy");
    return static_cast<double>(quantity);
}
}

OpticalFdtd1DOpenResult solve_optical_fdtd_1d_open(
    double dx,double dt,std::span<const double> eps,std::span<const double> input_e,
    std::span<const double> input_h,double left_y,double right_y,std::size_t steps) {
    positive(dx);positive(dt);
    const auto n=eps.size();
    if(n<2||input_e.size()!=n||input_h.size()!=n-1)
        throw std::invalid_argument("open FDTD requires N electric nodes and N-1 magnetic edges");
    if(!(left_y>=0&&right_y>=0)||!std::isfinite(left_y)||!std::isfinite(right_y))
        throw std::invalid_argument("open FDTD admittances must be finite and nonnegative");
    double minimum=std::numeric_limits<double>::infinity();
    for(std::size_t i=0;i<n;++i) {
        positive(eps[i]);
        if(!std::isfinite(input_e[i]))
            throw std::invalid_argument("nonfinite initial FDTD electric field");
        minimum=std::min(minimum,eps[i]);
    }
    for(double value:input_h)
        if(!std::isfinite(value))
            throw std::invalid_argument("nonfinite initial FDTD magnetic field");
    const double s=static_cast<double>(static_cast<long double>(optical_speed_of_light)*dt/dx);
    const long double ratio=static_cast<long double>(s)/std::sqrt(static_cast<long double>(minimum));
    constexpr long double limit=1-8*std::numeric_limits<double>::epsilon();
    if(!(s>0)||!std::isfinite(s)||!(ratio<limit))
        throw std::invalid_argument("open FDTD Courant ratio must be strictly below one");
    std::vector<double> e(input_e.begin(),input_e.end()),h(input_h.begin(),input_h.end());
    const double initial=open_energy(dx,s,eps,e,h);
    std::vector<double> inv(n);
    for(std::size_t i=1;i+1<n;++i) inv[i]=s/eps[i];
    const long double sw=s;
    const long double denom_l=static_cast<long double>(eps.front())+sw*left_y;
    const long double denom_r=static_cast<long double>(eps.back())+sw*right_y;
    if(!std::isfinite(denom_l)||!std::isfinite(denom_r))
        throw std::overflow_error("open FDTD termination denominator exceeds range");
    long double removed_l=0,removed_r=0;
    const long double dxs=static_cast<long double>(dx)*sw;
    // Endpoint time-centered electric average is found directly from the
    // half-cell update plus passive outward admittance law. This retains
    // small averages accurately even when the end nearly reflects.
    for(std::size_t step=0;step<steps;++step) {
        for(std::size_t i=0;i<h.size();++i) {
            h[i]-=s*(e[i+1]-e[i]);finite_field(h[i]);
        }
        const long double avg_l=(static_cast<long double>(eps.front())*e.front()-sw*h.front())/denom_l;
        const long double avg_r=(static_cast<long double>(eps.back())*e.back()+sw*h.back())/denom_r;
        const double next_l=static_cast<double>(2*avg_l-e.front());
        const double next_r=static_cast<double>(2*avg_r-e.back());
        finite_field(next_l);finite_field(next_r);
        if(left_y>0) removed_l+=((dxs*left_y)*avg_l)*avg_l;
        if(right_y>0) removed_r+=((dxs*right_y)*avg_r)*avg_r;
        for(std::size_t i=1;i+1<n;++i) {
            e[i]-=inv[i]*(h[i]-h[i-1]);finite_field(e[i]);
        }
        e.front()=next_l;e.back()=next_r;
    }
    const double final=open_energy(dx,s,eps,e,h);
    return {std::move(e),std::move(h),static_cast<double>(ratio),initial,final,
        checked_removed(removed_l),checked_removed(removed_r)};
}
}
