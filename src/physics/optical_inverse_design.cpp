#include "toxal/physics/optical_inverse_design.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace toxal::optics {
namespace {
constexpr double two_pi=2*std::numbers::pi_v<double>;
void positive(double v) {
    if(!(v>0)||!std::isfinite(v))throw std::invalid_argument("expected finite positive optical design value");
}
void nonnegative(double v) {
    if(!(v>=0)||!std::isfinite(v))throw std::invalid_argument("expected finite nonnegative optical design value");
}
bool finite(Complex v){return std::isfinite(v.real())&&std::isfinite(v.imag());}
void check(Complex v) {
    if(!finite(v))throw std::overflow_error("nonfinite transparent stack derivative");
}
// Scale before subtraction/addition to avoid intermediate overflow.
// Reject an interface whose finite precision reflection rounds to +-1.
double interface_r(double a,double b) {
    const double scale=std::max(a,b);
    const double r=(a/scale-b/scale)/(a/scale+b/scale);
    if(!(std::abs(r)<1))throw std::range_error("transparent interface outside numerical resolution");
    return r;
}
void validate_layers(double incident,double exit,std::span<const double> n,std::span<const double> d,double scale){
    positive(incident);positive(exit);positive(scale);
    if(n.size()!=d.size())throw std::invalid_argument("transparent stack dimension mismatch");
    for(std::size_t i=0;i<n.size();++i){positive(n[i]);nonnegative(d[i]);}
}
TransparentStackGradient gradient_impl(double wavelength,double incident,double exit,
    std::span<const double> n,std::span<const double> d,double scale) {
    const auto count=n.size();
    const double k=two_pi/wavelength;
    positive(k);
    std::vector<Complex> local(count),chain(count);
    Complex r=0;
    double right=exit;
    // Same reflection cascade as the forward optics solver. Retain zero-width
    // layers in this differentiable calculation, since their one-sided
    // thickness derivatives may be nonzero even though their value cancels.
    for(std::size_t j=count;j>0;--j){
        const auto i=j-1;
        const double ri=interface_r(n[i],right);
        const Complex den=1.+ri*r;
        if(den==Complex{})throw std::domain_error("singular transparent stack");
        const double phase=n[i]*(k*d[i]);
        const double derivative=2*n[i]*(k*scale);
        if(!std::isfinite(phase)||!std::isfinite(derivative))
            throw std::overflow_error("transparent optical phase/gradient out of range");
        const auto p=std::exp(Complex{0,phase});
        r=p*p*(ri+r)/den;
        local[i]=Complex{0,derivative}*r;
        chain[i]=p*p*((1.-ri)*(1.+ri))/(den*den);
        check(r);check(local[i]);check(chain[i]);
        right=n[i];
    }
    const double ri=interface_r(incident,right);
    const Complex den=1.+ri*r;
    if(den==Complex{})throw std::domain_error("singular transparent entrance");
    r=(ri+r)/den;
    check(r);
    const double R=std::norm(r);
    if(!std::isfinite(R)||R>1.+1e-10)
        throw std::range_error("transparent reflection power outside numeric resolution");
    TransparentStackGradient out{r,R,std::vector<double>(count)};
    Complex multiplier=((1.-ri)*(1.+ri))/(den*den);
    for(std::size_t i=0;i<count;++i){
        const Complex dr=multiplier*local[i];
        check(dr);
        out.reflectance_gradient[i]=2*std::real(std::conj(r)*dr);
        if(!std::isfinite(out.reflectance_gradient[i]))
            throw std::overflow_error("transparent reflectance gradient out of range");
        if(i+1<count){multiplier*=chain[i];check(multiplier);}
    }
    return out;
}
struct BandData {std::vector<long double> weights;std::vector<double> lo,hi;};
BandData validate_band(const StackDesignBand& b,std::span<const double> d){
    validate_layers(b.incident_index,b.exit_index,b.indices,d,b.length_scale_m);
    if(b.wavelengths_m.empty()||(!b.weights.empty()&&b.weights.size()!=b.wavelengths_m.size())||
       b.min_thickness_m.size()!=d.size()||b.max_thickness_m.size()!=d.size())
        throw std::invalid_argument("optical design band dimensions mismatch");
    BandData v;
    long double total=0;
    for(std::size_t i=0;i<b.wavelengths_m.size();++i){
        positive(b.wavelengths_m[i]);
        const double w=b.weights.empty()?1.:b.weights[i];nonnegative(w);
        v.weights.push_back(w);total+=w;
    }
    if(!(total>0)||!std::isfinite(total))
        throw std::invalid_argument("optical design weights must have finite positive sum");
    for(auto& w:v.weights)w/=total;
    for(std::size_t i=0;i<d.size();++i){
        nonnegative(b.min_thickness_m[i]);nonnegative(b.max_thickness_m[i]);
        if(b.min_thickness_m[i]>b.max_thickness_m[i]||d[i]<b.min_thickness_m[i]||d[i]>b.max_thickness_m[i])
            throw std::invalid_argument("infeasible optical design thickness");
        const double lo=b.min_thickness_m[i]/b.length_scale_m,hi=b.max_thickness_m[i]/b.length_scale_m;
        if(!std::isfinite(lo)||!std::isfinite(hi)||(hi==lo&&b.min_thickness_m[i]!=b.max_thickness_m[i])||
           (lo==0&&b.min_thickness_m[i]>0)||(hi==0&&b.max_thickness_m[i]>0))
            throw std::range_error("scaled optical bounds outside numerical resolution");
        v.lo.push_back(lo);v.hi.push_back(hi);
    }
    return v;
}
StackDesignObjective evaluate(const StackDesignBand& b,const BandData& v,std::span<const double> d){
    long double objective=0;std::vector<long double> grad(d.size());
    for(std::size_t i=0;i<b.wavelengths_m.size();++i){
        if(v.weights[i]==0)continue;
        auto r=gradient_impl(b.wavelengths_m[i],b.incident_index,b.exit_index,b.indices,d,b.length_scale_m);
        objective+=v.weights[i]*r.reflectance;
        for(std::size_t j=0;j<d.size();++j)grad[j]+=v.weights[i]*r.reflectance_gradient[j];
    }
    StackDesignObjective out{static_cast<double>(objective),std::vector<double>(d.size())};
    for(std::size_t i=0;i<d.size();++i){
        out.gradient[i]=static_cast<double>(grad[i]);
        if(!std::isfinite(out.gradient[i]))throw std::overflow_error("band gradient exceeds numeric range");
    }
    return out;
}
std::vector<double> physical(const StackDesignBand& b,std::span<const double> x){
    std::vector<double> d(x.size());
    for(std::size_t i=0;i<x.size();++i)
        d[i]=std::clamp(x[i]*b.length_scale_m,b.min_thickness_m[i],b.max_thickness_m[i]);
    return d;
}
double projected_inf(std::span<const double> x,std::span<const double> g,const BandData& v){
    double m=0;
    for(std::size_t i=0;i<x.size();++i)
        m=std::max(m,std::abs(std::clamp(x[i]-g[i],v.lo[i],v.hi[i])-x[i]));
    return m;
}
}
TransparentStackGradient normal_transparent_stack_thickness_gradient(double wavelength,double incident,double exit,
    std::span<const double> n,std::span<const double> thickness,double scale){
    positive(wavelength);validate_layers(incident,exit,n,thickness,scale);
    return gradient_impl(wavelength,incident,exit,n,thickness,scale);
}
StackDesignObjective evaluate_stack_design(const StackDesignBand& band,std::span<const double> thickness){
    const auto v=validate_band(band,thickness);
    return evaluate(band,v,thickness);
}
StackDesignResult optimize_transparent_stack(const StackDesignBand& band,std::span<const double> initial,
    const StackDesignOptions& options){
    const auto v=validate_band(band,initial);
    positive(options.projected_gradient_tolerance);positive(options.initial_step);positive(options.max_step);
    if(options.max_backtracks==0||options.max_iterations==0||options.initial_step>options.max_step||
       !(options.armijo>0&&options.armijo<1)||!std::isfinite(options.armijo))
        throw std::invalid_argument("invalid optical design optimizer settings");
    std::vector<double> x(initial.size());
    for(std::size_t i=0;i<x.size();++i)
        x[i]=std::clamp(initial[i]/band.length_scale_m,v.lo[i],v.hi[i]);
    auto d=std::vector<double>(initial.begin(),initial.end());
    auto result=evaluate(band,v,d);
    std::size_t evaluations=1;
    double step=options.initial_step;
    StackDesignResult out;
    out.status=StackDesignStatus::iteration_limit;
    out.history.push_back({0,result.weighted_mean_reflectance,projected_inf(x,result.gradient,v),0,0,evaluations});
    for(std::size_t iteration=0;iteration<options.max_iterations;++iteration){
        const double pg=out.history.back().projected_gradient_inf;
        if(pg<=options.projected_gradient_tolerance){out.status=StackDesignStatus::projected_stationary;break;}
        bool accepted=false;
        for(std::size_t t=0;t<options.max_backtracks;++t){
            std::vector<double> trial(x.size());
            long double slope=0;
            for(std::size_t i=0;i<x.size();++i){
                trial[i]=std::clamp(x[i]-step*result.gradient[i],v.lo[i],v.hi[i]);
                slope+=static_cast<long double>(result.gradient[i])*(trial[i]-x[i]);
            }
            if(slope<0){
                auto trial_d=physical(band,trial);
                auto proposed=evaluate(band,v,trial_d);
                ++evaluations;
                const long double armijo=static_cast<long double>(result.weighted_mean_reflectance)+options.armijo*slope;
                if(proposed.weighted_mean_reflectance<result.weighted_mean_reflectance&&
                   proposed.weighted_mean_reflectance<=armijo){
                    x=std::move(trial);d=std::move(trial_d);result=std::move(proposed);
                    out.history.push_back({iteration+1,result.weighted_mean_reflectance,
                        projected_inf(x,result.gradient,v),step,static_cast<double>(slope),evaluations});
                    step=std::min(options.max_step,step*1.5);
                    accepted=true;break;
                }
            }
            step*=.5;
            if(step==0)break;
        }
        if(!accepted){out.status=StackDesignStatus::line_search_failed;break;}
    }
    if(out.history.back().projected_gradient_inf<=options.projected_gradient_tolerance)
        out.status=StackDesignStatus::projected_stationary;
    out.thickness_m=std::move(d);out.objective=std::move(result);out.objective_evaluations=evaluations;
    return out;
}
}
