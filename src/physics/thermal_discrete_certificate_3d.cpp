#include "toxal/physics/thermal_discrete_certificate_3d.hpp"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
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
ThermalDiscreteCertificate3D certify_problem_trial(
    const fem::ScalarDiffusion3DProblem& problem,std::span<const std::size_t> anchors,
    std::span<const double> trial,std::span<const double> extra_load,double tolerance){
    ThermalDiscreteCertificate3D result;
    try{
        require_environment();
        const auto& mesh=problem.mesh;
        if(trial.size()!=mesh.nodes.size())throw std::invalid_argument("Thermal trial dimension mismatch.");
        std::vector<bool> fixed(mesh.nodes.size(),false);
        for(auto i:anchors)fixed[i]=true;
        if(!extra_load.empty()&&extra_load.size()!=trial.size())throw std::invalid_argument("Additional discrete thermal load dimension mismatch.");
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
            const I source=div(mul(point(problem.cell_source.empty()?0.:problem.cell_source[e]),volume),point(4.));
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
        if(!extra_load.empty())for(std::size_t i=0;i<trial.size();++i)residual[i]=sub(residual[i],point(extra_load[i]));
        double squared=0.;
        for(std::size_t i=0;i<trial.size();++i)if(!fixed[i]){
            const double v=std::max(std::abs(residual[i].lo),std::abs(residual[i].hi));
            if(v>0)squared=up(squared+up(v*v));
        }
        const double rho=sqrt_upper(squared),lambda=lower_coercivity(weights,fixed);
        const double l2=rho==0?0.:up(rho/lambda);
        const double energy=rho==0?0.:up(rho/sqrt_lower(lambda));
        result.bounds=ThermalDiscreteErrorBounds3D{lambda,rho,l2,energy,weights.size()};
        result.status=l2<=tolerance?ThermalDiscreteCertificateStatus3D::WithinTolerance:ThermalDiscreteCertificateStatus3D::AboveTolerance;
        result.diagnostic="Conservative bound for the exact-real discrete P1 problem only.";
    }catch(const Uncertifiable& e){result.diagnostic=e.what();}
    return result;
}

ThermalUncertaintyInterval3D interval(I x){return {x.lo,x.hi};}
I from_interval(ThermalUncertaintyInterval3D x){return {x.lower,x.upper};}
I intersect(I a,I b){
    I c{std::max(a.lo,b.lo),std::min(a.hi,b.hi)};
    if(c.lo>c.hi)throw Uncertifiable("Thermal functional enclosure intersection is empty.");
    return c;
}
double norm_upper(const std::vector<I>& x){
    I sum{};for(auto v:x)sum=add(sum,square(v));return sqrt_upper(sum.hi);
}
I dot_load(const std::vector<I>& load,std::span<const double> field){
    I sum{};for(std::size_t i=0;i<load.size();++i)sum=add(sum,mul(load[i],point(field[i])));return sum;
}
I widen(I x,double radius){return add(x,{-radius,radius});}
double width_upper(ThermalUncertaintyInterval3D x){return x.lower==x.upper?0.:up(x.upper-x.lower);}
} // namespace
ThermalDiscreteCertificate3D certify_thermal_trial_3d(
    const ThermalAffineCoupon3D& coupon,const ThermalAffineParameters3D& parameters,
    const std::span<const double> trial,double maximum_l2_error_K){
    if(!std::isfinite(maximum_l2_error_K)||maximum_l2_error_K<=0)
        throw std::invalid_argument("Certificate tolerance must be finite and positive.");
    try{require_environment();return certify_problem_trial(make_affine_thermal_rise_problem_3d(coupon,parameters),
        coupon.fixed_nodes,trial,{},maximum_l2_error_K);}
    catch(const Uncertifiable& e){return {ThermalDiscreteCertificateStatus3D::Unavailable,{},e.what()};}
}
ThermalConductivityBoxResult3D enclose_thermal_conductivity_box_3d(
    const ThermalAffineCoupon3D& coupon,std::span<const double> source,std::span<const double> nodal,
    std::span<const double> lower,std::span<const double> upper,const ThermalConductivityBoxOptions3D& o){
    if(!std::isfinite(o.maximum_leaf_width_K)||o.maximum_leaf_width_K<=0||!o.maximum_leaves||o.maximum_leaves>1024||
       o.maximum_native_solves<4||o.maximum_native_solves>4096||
       nodal.size()!=coupon.mesh.nodes.size()||lower.size()!=coupon.conductivity_modes_W_m_K.size()||upper.size()!=lower.size()||
       source.size()!=coupon.source_modes_W_m3.size()||lower.empty()||
       (o.retain_endpoint_coefficients&&coupon.mesh.elements.size()>o.maximum_retained_coefficients/(o.maximum_native_solves/2)))
        throw std::invalid_argument("Invalid thermal conductivity uncertainty box or budgets.");
    ThermalConductivityBoxResult3D out;
    using Key=std::pair<bool,std::vector<double>>;std::map<Key,std::size_t> cache;
    auto update=[&]{
        if(out.leaves.empty())return;
        auto c=out.leaves.front().compliance_W_K,j=out.leaves.front().functional_K;
        out.maximum_leaf_width_K=0;
        for(const auto& b:out.leaves){
            c.lower=std::min(c.lower,b.compliance_W_K.lower);c.upper=std::max(c.upper,b.compliance_W_K.upper);
            j.lower=std::min(j.lower,b.functional_K.lower);j.upper=std::max(j.upper,b.functional_K.upper);
            out.maximum_leaf_width_K=std::max(out.maximum_leaf_width_K,width_upper(b.functional_K));
        }
        out.compliance_W_K=c;out.functional_K=j;
    };
    try{
        require_environment();
        const auto base=make_affine_thermal_rise_problem_3d(coupon,{{lower.begin(),lower.end()},{source.begin(),source.end()}});
        (void)make_affine_thermal_rise_problem_3d(coupon,{{upper.begin(),upper.end()},{source.begin(),source.end()}});
        for(std::size_t j=0;j<lower.size();++j)if(lower[j]>upper[j])throw std::invalid_argument("Reversed thermal conductivity parameter interval.");
        const auto n=coupon.mesh.nodes.size();
        std::vector<bool> fixed(n);for(auto i:coupon.fixed_nodes)fixed[i]=true;
        std::vector<I> b(n),w(n);
        for(std::size_t i=0;i<n;++i){if(!std::isfinite(nodal[i]))throw std::invalid_argument("Nonfinite thermal nodal functional.");if(!fixed[i])w[i]=point(nodal[i]);}
        // The load is exactly the native rounded source density integrated
        // against each P1 basis. Zero anchors are omitted from free vectors.
        for(std::size_t e=0;e<base.mesh.elements.size();++e){
            const auto t=base.mesh.elements[e];const auto a=delta(base.mesh.nodes[t[1]],base.mesh.nodes[t[0]]);
            const auto q=delta(base.mesh.nodes[t[2]],base.mesh.nodes[t[0]]),c=delta(base.mesh.nodes[t[3]],base.mesh.nodes[t[0]]);
            const I v=div(abs_interval(dot(a,cross(q,c))),point(6.));
            if(!(v.lo>0))throw Uncertifiable("Thermal uncertainty source volume not enclosed.");
            const I qv=div(mul(point(base.cell_source[e]),v),point(4.));
            for(auto i:t)if(!fixed[i])b[i]=add(b[i],qv);
        }
        const double bn=norm_upper(b),wn=norm_upper(w);
        std::vector<double> extra(n);for(std::size_t i=0;i<n;++i)if(!fixed[i])extra[i]=nodal[i];
        auto endpoint=[&](const Key& key){
            if(auto it=cache.find(key);it!=cache.end()){++out.endpoint_cache_hits;return it->second;}
            auto p=base;
            for(std::size_t e=0;e<p.cell_diffusivity.size();++e){
                I k{};for(std::size_t j=0;j<key.second.size();++j)
                    k=add(k,mul(point(coupon.conductivity_modes_W_m_K[j][e]),point(key.second[j])));
                p.cell_diffusivity[e]=key.first?k.lo:k.hi;
                if(!(p.cell_diffusivity[e]>0))throw Uncertifiable("Thermal uncertainty corner has no positive coefficient enclosure.");
            }
            ++out.native_solve_attempts;
            auto t=fem::solve_scalar_diffusion_3d(p,o.endpoint_solver);
            if(!t.linear_solver.converged)throw Uncertifiable("Thermal uncertainty primal endpoint solve did not converge.");
            auto tc=certify_problem_trial(p,coupon.fixed_nodes,t.values,{},std::numeric_limits<double>::max());
            if(!tc.bounds)throw Uncertifiable(tc.diagnostic);
            auto dual=p;dual.cell_source.clear();
            ++out.native_solve_attempts;
            auto z=fem::solve_scalar_diffusion_3d_with_assembled_load(dual,extra,o.endpoint_solver);
            if(!z.linear_solver.converged)throw Uncertifiable("Thermal uncertainty dual endpoint solve did not converge.");
            auto zc=certify_problem_trial(dual,coupon.fixed_nodes,z.values,extra,std::numeric_limits<double>::max());
            if(!zc.bounds)throw Uncertifiable(zc.diagnostic);
            const auto te=tc.bounds->l2_temperature_error_upper_K,ze=zc.bounds->l2_temperature_error_upper_K;
            auto radius=[](double a,double b){return a==0||b==0?0.:up(a*b);};
            I cb=widen(dot_load(b,t.values),radius(bn,te)),cw=widen(dot_load(w,z.values),radius(wn,ze));
            cb=intersect(cb,{0.,std::numeric_limits<double>::max()});cw=intersect(cw,{0.,std::numeric_limits<double>::max()});
            const I j=intersect(widen(dot_load(w,t.values),radius(wn,te)),widen(dot_load(b,z.values),radius(bn,ze)));
            ThermalConductivityEndpoint3D r{key.second,key.first,{},interval(cb),interval(cw),interval(j),te,ze};
            if(o.retain_endpoint_coefficients)r.conductivity_W_m_K=std::move(p.cell_diffusivity);
            const auto id=out.endpoints.size();out.endpoints.push_back(std::move(r));cache.emplace(key,id);return id;
        };
        auto leaf=[&](std::size_t id,std::size_t depth,std::vector<double> lo,std::vector<double> hi){
            const auto l=endpoint({true,lo}),h=endpoint({false,hi});
            const auto& a=out.endpoints[l];const auto& c=out.endpoints[h];
            const I db=sub(from_interval(a.compliance_W_K),from_interval(c.compliance_W_K));
            const I dw=sub(from_interval(a.dual_compliance_K_W),from_interval(c.dual_compliance_K_W));
            if(db.hi<0||dw.hi<0||c.compliance_W_K.lower>a.compliance_W_K.upper)
                throw Uncertifiable("Thermal uncertainty endpoint monotonicity enclosure inconsistent.");
            const double radius=sqrt_upper(mul(point(db.hi),point(dw.hi)).hi);
            const I center=div(add(from_interval(a.functional_K),from_interval(c.functional_K)),point(2.));
            const double half=radius==0?0.:up(radius/2.);
            return ThermalConductivityLeaf3D{id,depth,l,h,std::move(lo),std::move(hi),
                {c.compliance_W_K.lower,a.compliance_W_K.upper},interval(widen(center,half))};
        };
        out.leaves.push_back(leaf(0,0,{lower.begin(),lower.end()},{upper.begin(),upper.end()}));
        std::size_t next_id=1;
        for(;;){
            update();
            if(out.maximum_leaf_width_K<=o.maximum_leaf_width_K){out.status=ThermalConductivityBoxStatus3D::LeafWidthsMet;break;}
            if(out.leaves.size()>=o.maximum_leaves){out.status=ThermalConductivityBoxStatus3D::LeafBudget;break;}
            auto it=std::max_element(out.leaves.begin(),out.leaves.end(),[](const auto& a,const auto& b){return width_upper(a.functional_K)<width_upper(b.functional_K);});
            const auto old=*it;const auto index=static_cast<std::size_t>(it-out.leaves.begin());
            std::optional<std::size_t> axis;long double longest=0;double midpoint=0;
            for(std::size_t j=0;j<lower.size();++j){
                const auto m=std::midpoint(old.lower_parameters[j],old.upper_parameters[j]);
                if(!(m>old.lower_parameters[j]&&m<old.upper_parameters[j]))continue;
                const auto ratio=(static_cast<long double>(old.upper_parameters[j])-old.lower_parameters[j])/(static_cast<long double>(upper[j])-lower[j]);
                if(ratio>longest){axis=j;midpoint=m;longest=ratio;}
            }
            if(!axis){out.status=ThermalConductivityBoxStatus3D::ResolutionLimit;break;}
            auto lh=old.upper_parameters,rl=old.lower_parameters;lh[*axis]=midpoint;rl[*axis]=midpoint;
            const std::set<Key> keys{{true,old.lower_parameters},{false,lh},{true,rl},{false,old.upper_parameters}};
            std::size_t misses=0;for(const auto& key:keys)if(cache.find(key)==cache.end())++misses;
            if(misses>(o.maximum_native_solves-out.native_solve_attempts)/2){out.status=ThermalConductivityBoxStatus3D::SolveBudget;break;}
            // Stage both children. Existing parent remains the active valid
            // cover if either child cannot obtain a qualified endpoint.
            auto left=leaf(next_id,old.depth+1,old.lower_parameters,lh);
            auto right=leaf(next_id+1,old.depth+1,rl,old.upper_parameters);
            // Intersect inherited valid parent functional/compliance bounds
            // to prevent any widening caused solely by numerical enclosures.
            for(auto* c:{&left,&right}){
                c->functional_K=interval(intersect(from_interval(c->functional_K),from_interval(old.functional_K)));
                c->compliance_W_K=interval(intersect(from_interval(c->compliance_W_K),from_interval(old.compliance_W_K)));
            }
            out.leaves[index]=std::move(left);out.leaves.push_back(std::move(right));
            out.splits.push_back({old.id,next_id,next_id+1,*axis,midpoint});next_id+=2;
        }
    }catch(const Uncertifiable& e){
        out.status=out.leaves.empty()?ThermalConductivityBoxStatus3D::Unavailable:ThermalConductivityBoxStatus3D::EndpointUnavailable;
        out.diagnostic=e.what();if(!out.leaves.empty())update();
    }
    return out;
}
} // namespace toxal::physics
