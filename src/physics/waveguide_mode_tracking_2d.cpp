#include "toxal/physics/waveguide_mode_tracking_2d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {
using Vector=std::vector<long double>;
struct Pair { Vector x, mx; };
long double inner(const Vector& a,const Vector& b) {
    long double s=0;
    for(std::size_t i=0;i<a.size();++i)s+=a[i]*b[i];
    return s;
}
struct MassMetric {
    const fem::TriangleMesh2D& mesh;
    Vector weights;
    explicit MassMetric(const fem::TriangleMesh2D& m):mesh(m) {
        m.validate();
        long double max_area=0;
        for(const auto& t:m.elements){
            const auto& a=m.nodes[t[0]];const auto& b=m.nodes[t[1]];const auto& c=m.nodes[t[2]];
            const long double abx=static_cast<long double>(b.x)-a.x, aby=static_cast<long double>(b.y)-a.y;
            const long double acx=static_cast<long double>(c.x)-a.x, acy=static_cast<long double>(c.y)-a.y;
            const long double area=std::abs(abx*acy-aby*acx)/2;
            if(!std::isfinite(area)||!(area>0))throw std::invalid_argument("Invalid modal overlap triangle area.");
            weights.push_back(area);max_area=std::max(max_area,area);
        }
        for(auto& w:weights)w/=12*max_area;
    }
    Vector apply(const Vector& x)const {
        Vector y(mesh.nodes.size(),0);
        for(std::size_t i=0;i<mesh.elements.size();++i){
            const auto& t=mesh.elements[i];const long double sum=x[t[0]]+x[t[1]]+x[t[2]];
            for(auto j:t)y[j]+=weights[i]*(sum+x[j]);
        }
        return y;
    }
};
void require_same_space(const WaveguideModeProblem2D& a,const WaveguideModeProblem2D& b){
    if(a.polarization!=b.polarization ||
       (a.polarization!=WaveguidePolarization2D::TE_Ez&&a.polarization!=WaveguidePolarization2D::TM_Hz) ||
       a.mesh.nodes.size()!=b.mesh.nodes.size() || a.mesh.elements!=b.mesh.elements)
        throw std::invalid_argument("Waveguide tracking requires the same scalar finite-element space.");
    for(std::size_t i=0;i<a.mesh.nodes.size();++i)
        if(a.mesh.nodes[i].x!=b.mesh.nodes[i].x||a.mesh.nodes[i].y!=b.mesh.nodes[i].y)
            throw std::invalid_argument("Waveguide tracking requires identical coordinates.");
    auto x=a.dirichlet_boundary_nodes,y=b.dirichlet_boundary_nodes;
    std::sort(x.begin(),x.end());std::sort(y.begin(),y.end());
    if(x!=y || std::adjacent_find(x.begin(),x.end())!=x.end() ||
       (!x.empty()&&x.back()>=a.mesh.nodes.size()))
        throw std::invalid_argument("Waveguide tracking requires identical valid Dirichlet node sets.");
}
std::vector<WaveguideTrackingGroup2D> groups(const WaveguideModesResult2D& r,double gap_tolerance){
    struct Interval{std::size_t i;long double lo,hi;};
    std::vector<Interval> intervals;
    for(std::size_t i=0;i<r.modes.size();++i){
        const auto& m=r.modes[i];const long double g=m.light_line_index_squared_gap,b=m.light_line_gap_residual_bound;
        if(!std::isfinite(g)||!std::isfinite(b)||b<0||!(g>b))
            throw std::invalid_argument("Waveguide tracking requires finite strictly bound mode intervals.");
        const long double radius=b+static_cast<long double>(gap_tolerance)/2;
        intervals.push_back({i,g-radius,g+radius});
    }
    std::sort(intervals.begin(),intervals.end(),[](const auto& a,const auto& b){
        return a.lo<b.lo||(a.lo==b.lo&&a.i<b.i);
    });
    std::vector<WaveguideTrackingGroup2D> out;long double last_upper=0;
    for(const auto& v:intervals){
        if(out.empty()||v.lo>last_upper){out.push_back({{v.i}});last_upper=v.hi;}
        else {out.back().modes.push_back(v.i);last_upper=std::max(last_upper,v.hi);}
    }
    for(auto& g:out)std::sort(g.modes.begin(),g.modes.end());
    std::sort(out.begin(),out.end(),[](const auto& a,const auto& b){return a.modes.front()<b.modes.front();});
    return out;
}
std::vector<Pair> basis(const MassMetric& metric,const WaveguideModesResult2D& r,const WaveguideTrackingGroup2D& group){
    std::vector<Pair> out;
    for(auto i:group.modes){
        const auto& v=r.modes[i].scalar_field;
        if(v.size()!=metric.mesh.nodes.size())throw std::invalid_argument("Waveguide tracking field size mismatch.");
        double scale=0;
        for(double x:v){if(!std::isfinite(x))throw std::invalid_argument("Non-finite modal field.");scale=std::max(scale,std::abs(x));}
        if(!(scale>0))throw std::invalid_argument("Zero modal field.");
        Pair a;
        for(double x:v)a.x.push_back(static_cast<long double>(x)/scale);
        a.mx=metric.apply(a.x);
        const long double initial=inner(a.x,a.mx);
        if(!(initial>0)||!std::isfinite(initial))throw std::invalid_argument("Non-positive modal mass norm.");
        for(int pass=0;pass<2;++pass){
            for(const auto& q:out){
                const long double c=inner(q.x,a.mx);
                for(std::size_t j=0;j<a.x.size();++j){a.x[j]-=c*q.x[j];a.mx[j]-=c*q.mx[j];}
            }
        }
        const long double squared=inner(a.x,a.mx);
        if(!std::isfinite(squared)||!(squared>initial*1e-24L))
            throw std::invalid_argument("Numerically dependent degenerate modal group.");
        const long double norm=std::sqrt(squared);
        for(std::size_t j=0;j<a.x.size();++j){a.x[j]/=norm;a.mx[j]/=norm;}
        out.push_back(std::move(a));
    }
    return out;
}
long double overlap_sum(const std::vector<Pair>& a,const std::vector<Pair>& b){
    long double frobenius_squared=0;
    for(const auto& x:a)for(const auto& y:b){const long double c=inner(x.x,y.mx);frobenius_squared+=c*c;}
    return frobenius_squared;
}
double score(long double frobenius_squared,std::size_t size){
    // For exact orthonormal bases, each squared principal cosine is <=1.
    // Thus min sigma² >= sum sigma² - (d-1). Deliberately conservative;
    // no assertion that this is the actual smallest principal cosine.
    return static_cast<double>(std::clamp(frobenius_squared-static_cast<long double>(size-1),0.L,1.L));
}
struct Best{std::size_t i{std::numeric_limits<std::size_t>::max()};double first{-1},second{-1};};
void offer(Best& b,std::size_t i,double s){
    if(s>b.first){b.second=b.first;b.first=s;b.i=i;}
    else if(s>b.second)b.second=s;
}
} // namespace

WaveguideTrackingResult2D track_waveguide_modes_2d(
    const WaveguideModeProblem2D& a,const WaveguideModesResult2D& previous,
    const WaveguideModeProblem2D& b,const WaveguideModesResult2D& current,
    const WaveguideTrackingOptions2D& opt){
    if(!std::isfinite(opt.minimum_squared_overlap)||opt.minimum_squared_overlap<=0||opt.minimum_squared_overlap>1||
       !std::isfinite(opt.ambiguity_margin)||opt.ambiguity_margin<0||opt.ambiguity_margin>1||
       !std::isfinite(opt.degeneracy_gap_tolerance)||opt.degeneracy_gap_tolerance<0)
        throw std::invalid_argument("Invalid waveguide tracking thresholds.");
    require_same_space(a,b);
    if(previous.modes.size()>64||current.modes.size()>64)
        throw std::invalid_argument("Waveguide tracking mode count exceeds 64.");
    WaveguideTrackingResult2D r;
    if(!previous.converged||!current.converged||previous.unresolved_light_line_candidates||
       current.unresolved_light_line_candidates)return r;
    r.inputs_resolved=true;
    const MassMetric metric(a.mesh);
    r.previous_groups=groups(previous,opt.degeneracy_gap_tolerance);
    r.current_groups=groups(current,opt.degeneracy_gap_tolerance);
    std::vector<std::vector<Pair>> bases_a,bases_b;
    for(const auto& g:r.previous_groups)bases_a.push_back(basis(metric,previous,g));
    for(const auto& g:r.current_groups)bases_b.push_back(basis(metric,current,g));
    std::vector<Best> forward(bases_a.size()),backward(bases_b.size());
    std::vector<bool> cross_dimension_a(bases_a.size(),false),cross_dimension_b(bases_b.size(),false);
    for(std::size_t i=0;i<bases_a.size();++i)for(std::size_t j=0;j<bases_b.size();++j){
        const long double overlap=overlap_sum(bases_a[i],bases_b[j]);
        if(bases_a[i].size()!=bases_b[j].size()){
            // A significant overlap with a differently sized group could
            // represent a split or merge. Conservatively withhold affected
            // groups even if an equal-dimension candidate also exists.
            if(overlap>=opt.minimum_squared_overlap){cross_dimension_a[i]=true;cross_dimension_b[j]=true;}
            continue;
        }
        const double s=score(overlap,bases_a[i].size());offer(forward[i],j,s);offer(backward[j],i,s);
    }
    std::vector<bool> matched(bases_b.size(),false);
    for(std::size_t i=0;i<forward.size();++i){
        const auto& f=forward[i];
        if(!cross_dimension_a[i]&&f.first>=opt.minimum_squared_overlap&&!cross_dimension_b[f.i]&&f.first-f.second>opt.ambiguity_margin&&
           backward[f.i].i==i&&backward[f.i].first-backward[f.i].second>opt.ambiguity_margin){
            r.matches.push_back({i,f.i,f.first});matched[f.i]=true;
        } else r.unmatched_previous.push_back(i);
    }
    for(std::size_t j=0;j<matched.size();++j)if(!matched[j])r.unmatched_current.push_back(j);
    return r;
}
} // namespace toxal::physics
