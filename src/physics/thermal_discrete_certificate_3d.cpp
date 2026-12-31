#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <map>
#include <queue>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {
// Each correctly rounded binary64 basic operation is bracketed by its
// adjacent representable values. Reject overflow rather than guessing.
struct Uncertifiable:std::runtime_error{using std::runtime_error::runtime_error;};
double down(double x){
    if(!std::isfinite(x))throw Uncertifiable("Interval arithmetic overflow.");
    const double y=std::nextafter(x,-std::numeric_limits<double>::infinity());
    if(!std::isfinite(y))throw Uncertifiable("Interval endpoint overflow.");
    return y;
}
double up(double x){
    if(!std::isfinite(x))throw Uncertifiable("Interval arithmetic overflow.");
    const double y=std::nextafter(x,std::numeric_limits<double>::infinity());
    if(!std::isfinite(y))throw Uncertifiable("Interval endpoint overflow.");
    return y;
}
struct I{double lo{},hi{};};
I point(double x){if(!std::isfinite(x))throw Uncertifiable("Nonfinite interval input.");return {x,x};}
bool zero(I x){return x.lo==0&&x.hi==0;}
I add(I a,I b){if(zero(a))return b;if(zero(b))return a;return {down(a.lo+b.lo),up(a.hi+b.hi)};}
I neg(I a){return {-a.hi,-a.lo};}
I sub(I a,I b){return add(a,neg(b));}
I mul(I a,I b){
    if(zero(a)||zero(b))return {};
    const std::array<double,4> v{a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi};
    for(auto x:v)if(!std::isfinite(x))throw Uncertifiable("Interval product overflow.");
    return {down(*std::min_element(v.begin(),v.end())),up(*std::max_element(v.begin(),v.end()))};
}
I div(I a,I b){
    if(b.lo<=0&&b.hi>=0)throw Uncertifiable("Interval division includes zero.");
    if(zero(a))return {};
    const std::array<double,4> v{a.lo/b.lo,a.lo/b.hi,a.hi/b.lo,a.hi/b.hi};
    for(auto x:v)if(!std::isfinite(x))throw Uncertifiable("Interval quotient overflow.");
    return {down(*std::min_element(v.begin(),v.end())),up(*std::max_element(v.begin(),v.end()))};
}
I abs_interval(I x){
    if(x.lo>=0)return x;
    if(x.hi<=0)return neg(x);
    return {0.,std::max(-x.lo,x.hi)};
}
I square(I x){
    const auto y=abs_interval(x);
    if(zero(y))return {};
    return {std::max(0.,down(y.lo*y.lo)),up(y.hi*y.hi)};
}
using V=std::array<I,3>;
V delta(const fem::Point3D& a,const fem::Point3D& b){
    return {sub(point(a.x),point(b.x)),sub(point(a.y),point(b.y)),sub(point(a.z),point(b.z))};
}
V cross(const V& a,const V& b){
    return {sub(mul(a[1],b[2]),mul(a[2],b[1])),
            sub(mul(a[2],b[0]),mul(a[0],b[2])),
            sub(mul(a[0],b[1]),mul(a[1],b[0]))};
}
I dot(const V& a,const V& b){
    I r;for(std::size_t k=0;k<3;++k)r=add(r,mul(a[k],b[k]));return r;
}
double sqrt_upper(double x){
    if(x==0)return 0;
    double y=std::sqrt(x);
    // Verify the enclosure without assuming sqrt is correctly rounded.
    for(int i=0;i<8;++i){
        if(down(y*y)>=x)return y;
        y=up(y);
    }
    // For x>=1, x>=sqrt(x); for 0<x<1 use 1.
    return std::max(1.,x);
}
double sqrt_lower(double x){
    if(!(x>0))throw Uncertifiable("No positive coercivity square root.");
    double y=std::sqrt(x);
    for(int i=0;i<8;++i){
        if(up(y*y)<=x)return y;
        y=std::nextafter(y,0.);
    }
    return std::min(1.,x);
}
void require_environment(){
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0)
    throw Uncertifiable("Interval audit unavailable under unsafe floating-point compilation.");
#endif
    if(!std::numeric_limits<double>::is_iec559||std::numeric_limits<double>::radix!=2||
       std::numeric_limits<double>::digits!=53||std::fegetround()!=FE_TONEAREST)
        throw Uncertifiable("Interval audit requires IEEE binary64 round-to-nearest.");
    // Refuse flush-to-zero or denormals-are-zero modes: the adjacent-value
    // enclosure otherwise cannot be trusted for subnormal intermediate terms.
    volatile double minimum=std::numeric_limits<double>::min();
    volatile double half=minimum*.5;
    volatile double tiny=std::numeric_limits<double>::denorm_min();
    volatile double twice=tiny+tiny;
    if(half==0||half*2!=minimum||twice==0||
       twice!=std::nextafter(std::numeric_limits<double>::denorm_min(),1.))
        throw Uncertifiable("Interval audit requires gradual underflow.");
}

using Edge=std::pair<std::size_t,std::size_t>;
using EdgeWeights=std::map<Edge,double>;
double lower_coercivity(const EdgeWeights& weights,const std::vector<bool>& fixed){
    const auto n=fixed.size();using Neighbor=std::pair<std::size_t,double>;
    std::vector<std::vector<Neighbor>> graph(n);
    for(const auto& [edge,w]:weights){
        if(!(w>0))throw Uncertifiable("Nonpositive enclosed edge conductivity.");
        const double resistance=up(1./w);
        graph[edge.first].emplace_back(edge.second,resistance);
        graph[edge.second].emplace_back(edge.first,resistance);
    }
    const double infinity=std::numeric_limits<double>::infinity();
    const auto absent=std::numeric_limits<std::size_t>::max();
    std::vector<double> path(n,infinity);
    std::vector<std::size_t> parent(n,absent),order;order.reserve(n);
    using Item=std::pair<double,std::size_t>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> queue;
    for(std::size_t i=0;i<n;++i)if(fixed[i]){path[i]=0;queue.emplace(0,i);}
    while(!queue.empty()){
        const auto [cost,v]=queue.top();queue.pop();
        if(cost!=path[v])continue;
        order.push_back(v);
        for(const auto& [u,resistance]:graph[v]){
            if(fixed[u])continue;
            const double next=up(cost+resistance);
            if(next<path[u]){path[u]=next;parent[u]=v;queue.emplace(next,u);}
        }
    }
    if(order.size()!=n)throw Uncertifiable("No finite anchor resistance path to every vertex.");
    std::vector<double> congestion=path;
    double max_congestion=0.;
    for(std::size_t i=order.size();i>0;--i){
        const auto u=order[i-1];
        if(fixed[u])continue;
        if(parent[u]==absent||!(path[parent[u]]<path[u]))
            throw Uncertifiable("Invalid anchor resistance forest.");
        max_congestion=std::max(max_congestion,congestion[u]);
        congestion[parent[u]]=up(congestion[parent[u]]+congestion[u]);
    }
    if(!(max_congestion>0))throw Uncertifiable("No positive resistance congestion.");
    const double lambda=down(1./max_congestion);
    if(!(lambda>0))throw Uncertifiable("Positive coercivity bound not representable.");
    return lambda;
}
} // namespace
ThermalDiscreteCertificate3D certify_thermal_trial_3d(
    const ThermalAffineCoupon3D& coupon,const ThermalAffineParameters3D& parameters,
    const std::span<const double> trial,double maximum_l2_error_K){
    if(!std::isfinite(maximum_l2_error_K)||maximum_l2_error_K<=0)
        throw std::invalid_argument("Certificate tolerance must be finite and positive.");
    ThermalDiscreteCertificate3D result;
    try{
        require_environment();
        const auto problem=make_affine_thermal_rise_problem_3d(coupon,parameters);
        const auto& mesh=problem.mesh;
        if(trial.size()!=mesh.nodes.size())throw std::invalid_argument("Thermal trial dimension mismatch.");
        std::vector<bool> fixed(mesh.nodes.size(),false);
        for(auto i:coupon.fixed_nodes)fixed[i]=true;
        for(std::size_t i=0;i<trial.size();++i)
            if(!std::isfinite(trial[i])||(fixed[i]&&trial[i]!=0))
                throw std::invalid_argument("Thermal trial must be finite with exact zero rise at anchors.");

        EdgeWeights weights;
        std::vector<I> residual(mesh.nodes.size());
        for(std::size_t e=0;e<mesh.elements.size();++e){
            const auto& t=mesh.elements[e];
            const auto a=delta(mesh.nodes[t[1]],mesh.nodes[t[0]]);
            const auto b=delta(mesh.nodes[t[2]],mesh.nodes[t[0]]);
            const auto c=delta(mesh.nodes[t[3]],mesh.nodes[t[0]]);
            const auto bc=cross(b,c),ca=cross(c,a),ab=cross(a,b);
            const I det=dot(a,bc);
            if(det.lo<=0&&det.hi>=0)throw Uncertifiable("Cannot enclose positive tetrahedral volume.");
            const I volume=div(abs_interval(det),point(6.));
            if(!(volume.lo>0))throw Uncertifiable("Tetrahedral volume lower bound is not positive.");
            std::array<V,4> g;
            for(std::size_t k=0;k<3;++k){
                g[1][k]=div(bc[k],det);g[2][k]=div(ca[k],det);g[3][k]=div(ab[k],det);
                g[0][k]=neg(add(add(g[1][k],g[2][k]),g[3][k]));
            }
            V grad{};
            for(std::size_t v=1;v<4;++v)for(std::size_t k=0;k<3;++k)
                grad[k]=add(grad[k],mul(sub(point(trial[t[v]]),point(trial[t[0]])),g[v][k]));
            const I kv=mul(point(problem.cell_diffusivity[e]),volume);
            const I source=div(mul(point(problem.cell_source[e]),volume),point(4.));
            for(std::size_t v=0;v<4;++v)
                residual[t[v]]=add(residual[t[v]],sub(mul(kv,dot(g[v],grad)),source));

            I sum_squared_edges{};
            for(std::size_t i=0;i<4;++i)for(std::size_t j=i+1;j<4;++j){
                const auto d=delta(mesh.nodes[t[i]],mesh.nodes[t[j]]);
                for(auto x:d)sum_squared_edges=add(sum_squared_edges,square(x));
            }
            const double w=div(kv,sum_squared_edges).lo;
            if(!(w>0))throw Uncertifiable("Tetrahedral edge energy lower bound is not positive.");
            for(std::size_t i=0;i<4;++i)for(std::size_t j=i+1;j<4;++j){
                const Edge edge=std::minmax(t[i],t[j]);
                auto [it,new_entry]=weights.emplace(edge,w);
                if(!new_entry)it->second=down(it->second+w);
            }
        }
        double squared=0.;
        for(std::size_t i=0;i<trial.size();++i)if(!fixed[i]){
            const double v=std::max(std::abs(residual[i].lo),std::abs(residual[i].hi));
            if(v>0)squared=up(squared+up(v*v));
        }
        const double rho=sqrt_upper(squared),lambda=lower_coercivity(weights,fixed);
        const double l2=rho==0?0.:up(rho/lambda);
        const double energy=rho==0?0.:up(rho/sqrt_lower(lambda));
        result.bounds=ThermalDiscreteErrorBounds3D{lambda,rho,l2,energy,weights.size()};
        result.status=l2<=maximum_l2_error_K?ThermalDiscreteCertificateStatus3D::WithinTolerance:ThermalDiscreteCertificateStatus3D::AboveTolerance;
        result.diagnostic="Conservative bound for the exact-real discrete P1 problem only.";
    }catch(const Uncertifiable& e){result.diagnostic=e.what();}
    return result;
}
} // namespace toxal::physics
