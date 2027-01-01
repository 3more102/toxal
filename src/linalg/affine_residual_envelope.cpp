#include "toxal/linalg/affine_residual_envelope.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::linalg {
namespace {
using LD=long double;
struct Line{LD b,m;};
struct Hull{Line line;LD start;};
bool finite(LD v){return std::isfinite(v);}
}
AffineEnvelopeIntegral integrate_absolute_affine_envelope(
    std::span<const AffineEndpointLine> rows,std::size_t maximum_lines){
    if(rows.empty())throw std::invalid_argument("affine envelope requires rows");
    for(const auto& r:rows)if(!finite(r.left)||!finite(r.right))throw std::invalid_argument("affine envelope nonfinite endpoint");
    AffineEnvelopeIntegral result;
    if(rows.size()>maximum_lines/2){result.status=TimeResidualStatus::WorkBudget;return result;}
    std::vector<Line> lines;lines.reserve(2*rows.size());
    LD left=0,right=0;
    for(const auto& r:rows){
        const LD m=r.right-r.left;if(!finite(m))return result;
        lines.push_back({r.left,m});lines.push_back({-r.left,-m});
        left=std::max(left,std::abs(r.left));right=std::max(right,std::abs(r.right));
    }
    std::sort(lines.begin(),lines.end(),[](const Line& a,const Line& b){
        return a.m!=b.m?a.m<b.m:a.b>b.b;
    });
    std::vector<Hull> hull;hull.reserve(lines.size());
    const LD neg_inf=-std::numeric_limits<LD>::infinity();
    for(const auto& line:lines){
        if(!hull.empty()&&line.m==hull.back().line.m)continue; // lower intercept at same slope
        LD start=neg_inf;
        while(!hull.empty()){
            const auto& h=hull.back();
            const LD db=h.line.b-line.b,dm=line.m-h.line.m;
            if(!finite(db)||!finite(dm)||!(dm>0))return result;
            start=db/dm;
            if(std::isnan(start))return result;
            if(start>h.start)break;
            hull.pop_back();
        }
        if(hull.empty())start=neg_inf;
        hull.push_back({line,start});
    }
    LD integral=0;std::size_t active=0;
    for(std::size_t k=0;k<hull.size();++k){
        const LD lo=std::max(LD(0),hull[k].start);
        const LD hi=std::min(LD(1),k+1<hull.size()?hull[k+1].start:LD(1));
        if(!(hi>lo))continue;
        const auto& l=hull[k].line;
        const LD a=std::fma(l.m,lo,l.b),b=std::fma(l.m,hi,l.b);
        if(!finite(a)||!finite(b))return result;
        // In exact arithmetic this active signed envelope is nonnegative.
        // Do not hide a substantial negative active segment.
        const LD allowance=8*std::numeric_limits<LD>::epsilon()*std::max(left,right);
        if(a < -allowance||b < -allowance)return result;
        integral+=(hi-lo)*(std::max(LD(0),a)/2+std::max(LD(0),b)/2);
        if(!finite(integral))return result;
        ++active;
    }
    const LD trap=left/2+right/2;
    if(!active||!finite(trap)||integral<0)return result;
    result={TimeResidualStatus::Available,integral,trap,active};return result;
}

NonlinearTimeEnvelopeAudit audit_nonlinear_graph_time_envelope(
    std::span<const double> c,std::span<const NonlinearTimeStep> steps,
    std::span<const double> endpoints,double initial_error,
    std::size_t maximum_work,std::size_t maximum_lines){
    NonlinearTimeEnvelopeAudit r;
    const auto baseline=audit_nonlinear_graph_time_residual(c,steps,endpoints,initial_error,maximum_work);
    if(baseline.status!=TimeResidualStatus::Available){r.status=baseline.status;return r;}
    r.row_work=baseline.row_work;
    const std::size_t n=c.size();
    if(n>maximum_lines/2){r.status=TimeResidualStatus::WorkBudget;return r;}
    std::vector<NonlinearTimeEnvelopeStep> record;record.reserve(steps.size());
    std::vector<LD> du(n),u(n),rates(n),previous(n);
    std::vector<AffineEndpointLine> lines(n);
    LD accumulated=initial_error;
    for(std::size_t k=0;k<steps.size();++k){
        const auto& step=steps[k];const LD dt=step.duration;
        const auto a=endpoints.subspan(k*n,n),b=endpoints.subspan((k+1)*n,n);
        std::vector<LD> split{0,1};split.reserve(n+2);
        for(std::size_t i=0;i<n;++i){
            du[i]=LD(b[i])-a[i];
            if(!finite(du[i]))return r;
            if(step.sinks[i].activated>0&&du[i]!=0){
                const LD t=(LD(step.sinks[i].threshold)-a[i])/du[i];
                if(!finite(t))return r;
                if(t>0&&t<1)split.push_back(t);
            }
        }
        std::sort(split.begin(),split.end());split.erase(std::unique(split.begin(),split.end()),split.end());
        if(split.size()-1!=baseline.steps[k].intervals)return r;
        const auto work=2*n+step.links.size();
        if(work>maximum_work-r.row_work||split.size()>(maximum_work-r.row_work)/work){r.status=TimeResidualStatus::WorkBudget;return r;}
        r.row_work+=work*split.size();
        auto evaluate=[&](LD t,std::vector<LD>& q){
            for(std::size_t i=0;i<n;++i){
                u[i]=t==0?LD(a[i]):t==1?LD(b[i]):std::fma(t,du[i],LD(a[i]));
                const auto& s=step.sinks[i];
                q[i]=LD(c[i])*(du[i]/dt)+LD(s.baseline)*u[i]+LD(s.activated)*std::max(LD(0),u[i]-LD(s.threshold))-LD(step.source[i]);
                if(!finite(q[i]))return false;
            }
            for(const auto& e:step.links){
                const LD f=LD(e.conductance)*(u[e.a]-u[e.b]);
                if(!finite(f))return false;
                q[e.a]+=f;q[e.b]-=f;
            }
            for(std::size_t i=0;i<n;++i){q[i]/=LD(c[i]);if(!finite(q[i]))return false;}
            return true;
        };
        if(!evaluate(split.front(),previous))return r;
        LD total=0;std::size_t segments=0;
        for(std::size_t j=1;j<split.size();++j){
            if(!evaluate(split[j],rates))return r;
            for(std::size_t i=0;i<n;++i)lines[i]={previous[i],rates[i]};
            const auto cell=integrate_absolute_affine_envelope(lines,maximum_lines);
            if(cell.status!=TimeResidualStatus::Available){r.status=cell.status;return r;}
            total+=dt*(split[j]-split[j-1])*cell.integral;
            if(!finite(total)||cell.active_segments>std::numeric_limits<std::size_t>::max()-segments)return r;
            segments+=cell.active_segments;previous.swap(rates);
        }
        accumulated+=total;if(!finite(accumulated))return r;
        record.push_back({split.size()-1,segments,total,baseline.steps[k].trapezoid_estimate,accumulated});
    }
    r.status=TimeResidualStatus::Available;r.steps=std::move(record);r.final_estimate=accumulated;return r;
}
}
