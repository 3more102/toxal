#include "toxal/linalg/nonlinear_graph_time_residual.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
namespace {
using LD=long double;
bool finite(LD x){return std::isfinite(x);}
bool nonnegative(LD x){return finite(x)&&x>=0;}
bool positive(LD x){return finite(x)&&x>0;}
}
NonlinearTimeResidualAudit audit_nonlinear_graph_time_residual(
    std::span<const double> c,std::span<const NonlinearTimeStep> steps,
    std::span<const double> ep,double initial_error,std::size_t maximum_work){
    const std::size_t n=c.size();
    if(!n||!nonnegative(initial_error)||steps.size()==std::numeric_limits<std::size_t>::max()||
       steps.size()+1>std::numeric_limits<std::size_t>::max()/n||ep.size()!=(steps.size()+1)*n)
       throw std::invalid_argument("time residual trajectory shape");
    for(double x:c)if(!positive(x))throw std::invalid_argument("time residual capacity");
    for(double x:ep)if(!finite(x))throw std::invalid_argument("time residual endpoint");
    for(const auto& step:steps){
        if(!positive(step.duration)||step.source.size()!=n||step.sinks.size()!=n)throw std::invalid_argument("time residual step");
        for(std::size_t i=0;i<n;++i){
            const auto& s=step.sinks[i];
            if(!finite(step.source[i])||!nonnegative(s.baseline)||!nonnegative(s.activated)||!finite(s.threshold))
                throw std::invalid_argument("time residual passive coefficients");
        }
        for(const auto& e:step.links)
            if(e.a>=n||e.b>=n||e.a==e.b||!nonnegative(e.conductance))throw std::invalid_argument("time residual invalid edge");
    }
    NonlinearTimeResidualAudit r;
    std::vector<NonlinearTimeResidualStep> rows;rows.reserve(steps.size());
    LD accumulation=initial_error;
    std::vector<LD> u(n),du(n),rate(n);
    for(std::size_t k=0;k<steps.size();++k){
        const auto& step=steps[k];const LD dt=step.duration;
        const auto a=ep.subspan(k*n,n),b=ep.subspan((k+1)*n,n);
        std::vector<LD> split{0,1};split.reserve(n+2);
        for(std::size_t i=0;i<n;++i){
            du[i]=LD(b[i])-LD(a[i]);
            if(!finite(du[i]))return r;
            if(step.sinks[i].activated>0&&du[i]!=0){
                const LD t=(LD(step.sinks[i].threshold)-LD(a[i]))/du[i];
                if(!finite(t))return r;
                if(t>0&&t<1)split.push_back(t);
            }
        }
        std::sort(split.begin(),split.end());split.erase(std::unique(split.begin(),split.end()),split.end());
        // Per evaluation: n states/sinks, n normalized rows, one edge flux
        // per edge. Count two rows and one link to bound actual traversal.
        if(n>std::numeric_limits<std::size_t>::max()/2||step.links.size()>std::numeric_limits<std::size_t>::max()-2*n){
            r.status=TimeResidualStatus::WorkBudget;return r;
        }
        const std::size_t work=2*n+step.links.size();
        if(work>maximum_work-r.row_work||split.size()>(maximum_work-r.row_work)/work){
            r.status=TimeResidualStatus::WorkBudget;return r;
        }
        r.row_work+=work*split.size();
        auto evaluate=[&](LD t,LD& mx){
            for(std::size_t i=0;i<n;++i){
                // Linear reconstruction; force exact endpoint values.
                u[i]=t==0?LD(a[i]):t==1?LD(b[i]):std::fma(t,du[i],LD(a[i]));
                const auto& s=step.sinks[i];
                const LD derivative=du[i]/dt;
                const LD hinge=std::max(LD(0),u[i]-LD(s.threshold));
                rate[i]=LD(c[i])*derivative+LD(s.baseline)*u[i]+LD(s.activated)*hinge-LD(step.source[i]);
                if(!finite(u[i])||!finite(rate[i]))return false;
            }
            for(const auto& e:step.links){
                const LD f=LD(e.conductance)*(u[e.a]-u[e.b]);
                if(!finite(f))return false;
                rate[e.a]+=f;rate[e.b]-=f;
            }
            mx=0;
            for(std::size_t i=0;i<n;++i){
                const LD v=std::abs(rate[i]/LD(c[i]));
                if(!nonnegative(v))return false;
                mx=std::max(mx,v);
            }
            return true;
        };
        LD prev=0,sup=0,integral=0;
        if(!evaluate(split.front(),prev))return r;
        sup=prev;
        for(std::size_t j=1;j<split.size();++j){
            LD next=0;if(!evaluate(split[j],next))return r;
            sup=std::max(sup,next);
            integral+=dt*(split[j]-split[j-1])*(prev/2+next/2);
            if(!nonnegative(integral))return r;
            prev=next;
        }
        const LD rectangle=dt*sup;
        accumulation+=integral;
        if(!nonnegative(rectangle)||!nonnegative(accumulation))return r;
        rows.push_back({split.size()-1,sup,rectangle,integral,accumulation});
    }
    r.status=TimeResidualStatus::Available;r.steps=std::move(rows);r.final_error_estimate=accumulation;return r;
}
}
