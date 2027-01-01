#include "toxal/physics/optical_repeated_stack_log.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace toxal::optics {
namespace {
using W=std::complex<long double>;
constexpr long double pi=std::numbers::pi_v<long double>;
constexpr long double eps=std::numeric_limits<long double>::epsilon();
W widen(Complex z){return {z.real(),z.imag()};}
bool finite(W z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
struct S {
    W l{},r{};
    long double logt{},phase{},re{},te{}; // two heuristic uncertainty diagnostics
};
long double wrap(long double x){return std::remainder(x,2*pi);}
double narrow(long double x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("repeated stack result range");
    return static_cast<double>(x);
}
struct Abort {RepeatedStackStatus status;};
S star(const S&a,const S&b){
    const W den=1.L-a.r*b.l;
    const long double mag=std::abs(den);
    if(!finite(den)||!(mag>1e-12L))throw Abort{RepeatedStackStatus::CavityUnresolved};
    const long double denerr=(std::abs(a.r)*b.re+std::abs(b.l)*a.re+a.re*b.re+32*eps)/mag;
    if(!(denerr<1e-7L))throw Abort{RepeatedStackStatus::CavityUnresolved};
    const long double ld=std::log(mag),arg=std::arg(den);
    const long double ga=std::exp(2*a.logt-ld),gb=std::exp(2*b.logt-ld);
    S out;
    // Reflection correction contains two transmissions from first block.
    // Only exponentiate attenuated round-trip magnitude, never invert t.
    out.l=a.l+std::polar(ga,wrap(2*a.phase-arg))*b.l;
    out.r=b.r+std::polar(gb,wrap(2*b.phase-arg))*a.r;
    out.logt=a.logt+b.logt-ld;out.phase=wrap(a.phase+b.phase-arg);
    out.te=a.te+b.te+denerr+64*eps*(1+std::abs(ld));
    out.re=std::max(a.re+ga*(b.re+std::abs(b.l)*(2*a.te+denerr)),
                   b.re+gb*(a.re+std::abs(a.r)*(2*b.te+denerr)))+64*eps;
    if(!finite(out.l)||!finite(out.r)||!std::isfinite(out.logt)||!std::isfinite(out.phase))
        throw Abort{RepeatedStackStatus::ArithmeticRange};
    if(!(out.re<1e-7L&&out.te<1e-4L))throw Abort{RepeatedStackStatus::DiagnosticUnresolved};
    const auto T=std::exp(2*out.logt);
    if(std::norm(out.l)+T>1.L+1e-8L||std::norm(out.r)+T>1.L+1e-8L)
        throw Abort{RepeatedStackStatus::DiagnosticUnresolved};
    return out;
}
LogStackResult response(W r,const S&s){
    return {{narrow(r.real()),narrow(r.imag())},narrow(std::norm(r)),narrow(2*s.logt),
        narrow(s.phase),narrow(std::exp(2*s.logt))};
}
}
RepeatedStackLogResult normal_incidence_repeated_stack_log(double lambda,double index,
    std::span<const Layer> cell,std::uint64_t repetitions){
    if(repetitions==0)throw std::invalid_argument("repeated stack requires positive repetition count");
    RepeatedStackLogResult out;out.repetitions=repetitions;
    // The nominal scalar log-stack validation remains authoritative.
    const auto f=normal_incidence_log_stack(lambda,index,index,cell);
    const std::vector<Layer> rev(cell.rbegin(),cell.rend());
    const auto r=normal_incidence_log_stack(lambda,index,index,rev);
    long double phase_budget=1;
    for(const auto& l:cell)
        phase_budget+=2*pi/static_cast<long double>(lambda)*l.thickness_m*std::abs(static_cast<long double>(l.index.real()));
    const long double nominal=64*std::numeric_limits<double>::epsilon()*phase_budget;
    const long double mismatch=std::max(std::abs(static_cast<long double>(f.log_transmittance)-r.log_transmittance)/2,
        std::abs(wrap(static_cast<long double>(f.transmission_phase_rad)-r.transmission_phase_rad)));
    S power{widen(f.reflection),widen(r.reflection),static_cast<long double>(f.log_transmittance)/2,
        f.transmission_phase_rad,nominal,nominal+mismatch};
    S result;bool initialized=false;
    try{
        if(!(power.re<1e-7L&&power.te<1e-4L))throw Abort{RepeatedStackStatus::DiagnosticUnresolved};
        auto remaining=repetitions;
        while(remaining){
            if(remaining&1U){
                if(!initialized){result=power;initialized=true;}
                else{++out.compositions;result=star(result,power);}
            }
            remaining>>=1U;
            if(remaining){++out.compositions;power=star(power,power);}
        }
        out.left=response(result.l,result);out.right=response(result.r,result);
        out.reflection_roundoff_diagnostic=narrow(result.re);
        out.log_amplitude_phase_roundoff_diagnostic=narrow(result.te);
        out.status=RepeatedStackStatus::Resolved;
    }catch(const Abort& e){
        out.status=e.status;out.left.reset();out.right.reset();
    }catch(const std::overflow_error&){
        out.status=RepeatedStackStatus::ArithmeticRange;out.left.reset();out.right.reset();
    }
    return out;
}
}
