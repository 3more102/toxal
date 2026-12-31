#include "toxal/physics/optical_bloch_scan_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <queue>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;
constexpr W inf=std::numeric_limits<W>::infinity();
constexpr W pi=std::numbers::pi_v<W>;
W log_width(double lo,double hi) {
    const W a=lo,b=hi;
    const W r=(b-a)/a;
    return std::isfinite(r) ? std::log1p(r) : std::log(b)-std::log(a);
}
struct Bounds {
    W log_norm_product{};
    W optical_length{};
    std::pair<W,W> derivatives(double lo)const {
        const W d=2*pi*(optical_length/static_cast<W>(lo));
        const W p=std::exp(log_norm_product);
        // Similarity-normalized layer matrix has ||L||_2, ||dL/ddelta||_2
        // <= max(n/n0,n0/n). Product differentiation gives these bounds.
        // The small inflation covers ordinary floating computation but is
        // not directed-rounding certification.
        const W u=1+128*std::numeric_limits<W>::epsilon();
        return {p*d*u,p*(d+d*d)*u};
    }
};
struct Pending {double lo,hi;W width;};
struct Wider {
    bool operator()(const Pending&a,const Pending&b)const {
        return a.width==b.width ? a.lo>b.lo : a.width<b.width;
    }
};
bool positive(double v){return std::isfinite(v)&&v>0;}
std::optional<double> enclosing_double(W x,bool lower){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())return {};
    double v=static_cast<double>(x);
    if((lower&&static_cast<W>(v)>x)||(!lower&&static_cast<W>(v)<x))
        v=std::nextafter(v,lower?-std::numeric_limits<double>::infinity():
                                     std::numeric_limits<double>::infinity());
    if(std::isfinite(v))return v;
    return {};
}
}
BlochScan1D scan_optical_bloch_1d(double lo,double hi,
    std::span<const BlochLayer1D> layers,const BlochScanOptions1D& options) {
    if(!positive(lo)||!positive(hi)||!(lo<hi)||
       !positive(options.maximum_unresolved_log_width)||
       !positive(options.edge_tolerance)||options.edge_tolerance>=0.1||
       options.maximum_evaluations<3||options.maximum_evaluations>1000000)
        throw std::invalid_argument("invalid Bloch adaptive scan bounds/options");
    W nmin=inf,nmax=-inf,period=0,optical_length=0;
    for(auto layer:layers){
        if(!positive(layer.refractive_index)||!std::isfinite(layer.thickness_m)||layer.thickness_m<0)
            throw std::invalid_argument("invalid Bloch scan layer");
        if(layer.thickness_m==0)continue;
        const W n=std::log(static_cast<W>(layer.refractive_index));
        nmin=std::min(nmin,n);nmax=std::max(nmax,n);
        period+=layer.thickness_m;
        optical_length+=static_cast<W>(layer.refractive_index)*layer.thickness_m;
    }
    if(!(period>0)||period>std::numeric_limits<double>::max())
        throw std::invalid_argument("Bloch scan requires positive representable period");
    const W n0=(nmin+nmax)/2;
    Bounds bounds{0,optical_length};
    for(auto l:layers)if(l.thickness_m!=0)bounds.log_norm_product+=std::abs(std::log(static_cast<W>(l.refractive_index))-n0);
    BlochScan1D out{};
    auto evaluate=[&](double w) {
        BlochScanSample1D sample{w,{}};
        try {sample.result=solve_optical_bloch_slope_1d(w,layers,options.edge_tolerance);}
        catch(const std::overflow_error&) { /* explicit unsupported numerical point */ }
        out.samples.push_back(sample);
        return sample.result;
    };
    (void)evaluate(lo);(void)evaluate(hi);
    std::priority_queue<Pending,std::vector<Pending>,Wider> pending;
    pending.push({lo,hi,log_width(lo,hi)});
    while(!pending.empty()){
        const auto p=pending.top();pending.pop();
        BlochScanInterval1D leaf{p.lo,p.hi,BlochIntervalClass1D::unresolved,
            BlochIntervalReason1D::evaluation_limit,{},{}};
        if(out.samples.size()>=options.maximum_evaluations){
            out.intervals.push_back(leaf);continue;
        }
        const double mid=static_cast<double>(std::exp(std::log(static_cast<W>(p.lo))+p.width/2));
        if(!(p.lo<mid&&mid<p.hi)){
            leaf.reason=BlochIntervalReason1D::floating_point_limit;
            out.intervals.push_back(leaf);continue;
        }
        const auto sample=evaluate(mid);
        if(sample&&sample->dispersion.half_trace){
            const W d=*sample->dispersion.half_trace;
            const W radius=std::max(log_width(p.lo,mid),log_width(mid,p.hi));
            const auto [b1,b2]=bounds.derivatives(p.lo);
            W variation=b1*radius;
            if(sample->d_half_trace_d_log_wavelength){
                const W de=std::exp(static_cast<W>(sample->log_derivative_roundoff_estimate));
                const W derivative=std::abs(static_cast<W>(*sample->d_half_trace_d_log_wavelength));
                const W taylor=(derivative+de)*radius+b2*radius*radius/2;
                if(std::isfinite(taylor))variation=std::min(variation,taylor);
            }
            const W diag=std::exp(static_cast<W>(sample->dispersion.log_trace_roundoff_estimate));
            const W error=diag+variation+16*std::numeric_limits<double>::epsilon()*(1+std::abs(d)+variation);
            if(std::isfinite(error)){
                leaf.estimated_lower_trace=enclosing_double(d-error,true);
                leaf.estimated_upper_trace=enclosing_double(d+error,false);
                const W threshold=options.edge_tolerance;
                if(std::abs(d)+error<1-threshold)leaf.classification=BlochIntervalClass1D::propagating;
                else if(d-error>1+threshold)leaf.classification=BlochIntervalClass1D::positive_gap;
                else if(d+error<-(1+threshold))leaf.classification=BlochIntervalClass1D::negative_gap;
            }
        }
        if(leaf.classification!=BlochIntervalClass1D::unresolved){
            leaf.reason=BlochIntervalReason1D::screened;
            out.intervals.push_back(leaf);
        }else if(p.width<=options.maximum_unresolved_log_width){
            leaf.reason=BlochIntervalReason1D::width_limit;
            out.intervals.push_back(leaf);
        }else{
            pending.push({p.lo,mid,log_width(p.lo,mid)});
            pending.push({mid,p.hi,log_width(mid,p.hi)});
        }
    }
    std::sort(out.intervals.begin(),out.intervals.end(),[](auto&a,auto&b){return a.lower_wavelength_m<b.lower_wavelength_m;});
    std::sort(out.samples.begin(),out.samples.end(),[](auto&a,auto&b){return a.wavelength_m<b.wavelength_m;});
    W unresolved=0;
    for(auto& v:out.intervals)if(v.classification==BlochIntervalClass1D::unresolved)
        unresolved+=log_width(v.lower_wavelength_m,v.upper_wavelength_m);
    out.unresolved_log_width=static_cast<double>(unresolved);
    out.evaluation_count=out.samples.size();
    const BlochScanSample1D* previous=nullptr;
    for(const auto& s:out.samples){
        if(!s.result)continue;
        const auto b=s.result->dispersion.band;
        if(b!=BlochBand1D::propagating&&b!=BlochBand1D::stop_band)continue;
        if(previous){
            const auto& a=previous->result->dispersion;
            if(b!=a.band){
                const bool lower_gap=a.band==BlochBand1D::stop_band;
                const int sign=lower_gap?a.trace_sign:s.result->dispersion.trace_sign;
                out.edge_brackets.push_back({previous->wavelength_m,s.wavelength_m,sign,lower_gap});
            }
        }
        previous=&s;
    }
    return out;
}
}
