#include "toxal/physics/optical_spectral_band.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace toxal::optics {
namespace {
using W=long double;
constexpr W N=-std::numeric_limits<W>::infinity(),pi=std::numbers::pi_v<W>;
using Logs=std::vector<W>;
constexpr std::array<W,4> x8{.1834346424956498049394761L,.5255324099163289858177390L,.7966664774136267395915539L,.9602898564975362316835609L};
constexpr std::array<W,4> w8{.3626837833783619829651504L,.3137066458778872873379622L,.2223810344533744705443560L,.1012285362903762591525314L};
constexpr std::array<W,8> x16{.0950125098376374401853193L,.2816035507792589132304609L,.4580167776572273863424194L,.6178762444026437484466718L,.7554044083550030338951012L,.8656312023878317438804679L,.9445750230732325760779884L,.9894009349916499325961542L};
constexpr std::array<W,8> w16{.1894506104550684962853967L,.1826034150449235888667637L,.1691565193950025381893121L,.1495959888165767320815017L,.1246289712555338720524763L,.0951585116824927848099251L,.0622535239386478928628438L,.0271524594117540948517806L};
W add(W a,W b){
    if(a==N)return b;
    if(b==N)return a;
    return std::max(a,b)+std::log1p(std::exp(std::min(a,b)-std::max(a,b)));
}
W difference(W a,W b){
    if(a==b)return N;
    if(a==N)return b;
    if(b==N)return a;
    const W high=std::max(a,b),low=std::min(a,b);
    return high+std::log(-std::expm1(low-high));
}
double narrow(W x){
    if(x==N)return -std::numeric_limits<double>::infinity();
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("spectral band output range");
    return static_cast<double>(x);
}
struct Panel{W a,b,left,right,lo,hi;unsigned depth;Logs value,error;};
struct Context {
    double ni,ne;std::span<const Layer> layers;std::size_t evaluations{};
    std::size_t channels()const{return layers.size()+2;}
    Logs node(W a,W b,W left,W right,W t){
        const W k=a+(b-a)*t,rho=(1-t)*left+t*right;
        const W wavelength=1/k;
        if(wavelength<std::numeric_limits<double>::denorm_min() ||
            wavelength>std::numeric_limits<double>::max())
            throw std::overflow_error("spectral wavelength range");
        const auto r=normal_incidence_layer_absorption_log(static_cast<double>(wavelength),ni,ne,layers);
        ++evaluations;
        const W lw=std::log(rho)+std::log(b-a),lk=std::log(k);
        Logs out(2*channels(),N);
        // The layer response exposes a representable complex amplitude
        // even when its squared magnitude rounds to a subnormal or zero
        // binary64 power. Recover the log from the amplitude in that regime;
        // do not turn an underflowed power into an absent spectral channel.
        if(r.response.reflectance>=std::numeric_limits<double>::min())
            out[0]=std::log(static_cast<W>(r.response.reflectance))+lw;
        else{
            const W amplitude=std::hypot(static_cast<W>(r.response.reflection.real()),
                                         static_cast<W>(r.response.reflection.imag()));
            if(amplitude>0)out[0]=2*std::log(amplitude)+lw;
        }
        out[1]=static_cast<W>(r.response.log_transmittance)+lw;
        for(std::size_t j=0;j<layers.size();++j)out[j+2]=r.layers[j].log_absorbed_fraction+lw;
        for(std::size_t j=0;j<channels();++j)out[channels()+j]=out[j]+lk;
        return out;
    }
    template<std::size_t K>
    Logs rule(W a,W b,W left,W right,W lo,W hi,const std::array<W,K>&xs,const std::array<W,K>&ws){
        Logs out(2*channels(),N);const W mid=(lo+hi)/2,half=(hi-lo)/2;
        for(std::size_t i=0;i<K;++i)for(int sign:{-1,1}){
            const auto v=node(a,b,left,right,mid+sign*half*xs[i]);
            const W lw=std::log(half*ws[i]);
            for(std::size_t j=0;j<out.size();++j)out[j]=add(out[j],v[j]+lw);
        }
        return out;
    }
    Panel panel(W a,W b,W left,W right,W lo,W hi,unsigned depth){
        const auto coarse=rule(a,b,left,right,lo,hi,x8,w8),fine=rule(a,b,left,right,lo,hi,x16,w16);
        Logs err(fine.size(),N);for(std::size_t j=0;j<fine.size();++j)err[j]=difference(coarse[j],fine[j]);
        return {a,b,left,right,lo,hi,depth,fine,err};
    }
};
}
SpectralBandResult integrate_optical_spectral_band(double ni,double ne,
    std::span<const Layer> layers,std::span<const SpectralKnot> spectrum,const SpectralBandOptions&o){
    if(!(ni>0)||!std::isfinite(ni)||!(ne>0)||!std::isfinite(ne)||
       !(o.relative_tolerance>0&&o.relative_tolerance<.1)||!std::isfinite(o.relative_tolerance)||
       !(o.maximum_initial_phase_span_rad>0&&o.maximum_initial_phase_span_rad<=pi)||
       o.maximum_depth>30||spectrum.size()<2||o.maximum_evaluations<24)
        throw std::invalid_argument("invalid spectral band or quadrature options");
    W optical_length=0;
    for(const auto&l:layers){
        if(!std::isfinite(l.index.real())||!std::isfinite(l.index.imag())||l.index.real()<0||
            l.index.imag()<0||l.index==Complex{}||!(l.thickness_m>=0)||!std::isfinite(l.thickness_m))
            throw std::invalid_argument("invalid spectral layer");
        optical_length+=std::abs(std::complex<W>(l.index))*static_cast<W>(l.thickness_m);
    }
    for(std::size_t j=0;j<spectrum.size();++j){
        const auto k=spectrum[j];
        if(!(k.inverse_wavelength>0)||!std::isfinite(k.inverse_wavelength)||
            !(k.density>=0)||!std::isfinite(k.density)||
            (j&&k.inverse_wavelength<=spectrum[j-1].inverse_wavelength))
            throw std::invalid_argument("spectral knots must be finite, positive and strictly increasing");
    }
    W logmass=N;std::size_t initial=0;
    std::vector<std::size_t> counts(spectrum.size()-1,0);
    for(std::size_t j=0;j+1<spectrum.size();++j){
        const W a=spectrum[j].inverse_wavelength,b=spectrum[j+1].inverse_wavelength;
        const W left=spectrum[j].density,right=spectrum[j+1].density;
        if(left==0&&right==0)continue;
        logmass=add(logmass,std::log(b-a)+std::log((left+right)/2));
        const W needed=std::max(W(1),std::ceil(2*pi*optical_length*(b-a)/o.maximum_initial_phase_span_rad));
        if(!std::isfinite(needed)||needed>static_cast<W>(o.maximum_evaluations/24-initial))
            throw std::invalid_argument("spectral budget too small for mandatory phase panels");
        counts[j]=static_cast<std::size_t>(needed);initial+=counts[j];
    }
    if(logmass==N)throw std::invalid_argument("spectral density has zero mass");
    Context c{ni,ne,layers};std::vector<Panel> panels;panels.reserve(initial);
    for(std::size_t j=0;j<counts.size();++j){
        const W a=spectrum[j].inverse_wavelength,b=spectrum[j+1].inverse_wavelength;
        for(std::size_t k=0;k<counts[j];++k)
            panels.push_back(c.panel(a,b,spectrum[j].density,spectrum[j+1].density,
                static_cast<W>(k)/counts[j],static_cast<W>(k+1)/counts[j],0));
    }
    const W logtol=std::log(static_cast<W>(o.relative_tolerance));
    Logs total(2*c.channels(),N),err(total.size(),N);W worst=N;
    auto status=SpectralBandStatus::BudgetLimit;
    while(true){
        std::fill(total.begin(),total.end(),N);std::fill(err.begin(),err.end(),N);
        for(const auto&p:panels)for(std::size_t j=0;j<total.size();++j){
            total[j]=add(total[j],p.value[j]);err[j]=add(err[j],p.error[j]);}
        worst=N;for(std::size_t j=0;j<total.size();++j)if(err[j]!=N)worst=std::max(worst,err[j]-total[j]);
        if(worst<=logtol){status=SpectralBandStatus::ConvergenceEstimate;break;}
        if(o.maximum_evaluations-c.evaluations<48)break;
        std::size_t best=panels.size();W score=N;
        for(std::size_t i=0;i<panels.size();++i){
            if(panels[i].depth>=o.maximum_depth)continue;
            W local=N;
            for(std::size_t j=0;j<total.size();++j)
                if(panels[i].error[j]!=N)local=std::max(local,panels[i].error[j]-total[j]);
            if(local>score){score=local;best=i;}
        }
        if(best==panels.size())break;
        const auto p=panels[best];const W mid=(p.lo+p.hi)/2;
        auto lower=c.panel(p.a,p.b,p.left,p.right,p.lo,mid,p.depth+1);
        auto upper=c.panel(p.a,p.b,p.left,p.right,mid,p.hi,p.depth+1);
        panels[best]=std::move(lower);panels.push_back(std::move(upper));
    }
    const auto value=[&](std::size_t j){
        const W v=total[j]-logmass;
        return SpectralBandValue{narrow(std::exp(v)),narrow(v),
            total[j]==N?std::numeric_limits<double>::quiet_NaN():narrow(std::exp(total[c.channels()+j]-total[j]))};
    };
    W sum=N;for(std::size_t j=0;j<c.channels();++j)sum=add(sum,total[j]);
    const W ledger=-std::expm1(sum-logmass);
    if(std::abs(ledger)>1e-8L)throw std::runtime_error("spectral integrated power ledger failed");
    SpectralBandResult result{value(0),value(1),{},narrow(logmass),
        narrow(std::exp(worst)),narrow(ledger),c.evaluations,initial,panels.size(),status};
    for(std::size_t j=2;j<c.channels();++j)result.absorption.push_back(value(j));
    return result;
}
}
