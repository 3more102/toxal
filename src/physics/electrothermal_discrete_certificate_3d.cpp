#include "toxal/physics/electrothermal_discrete_certificate_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <numeric>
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
// Same interval and anchor-forest method as the separate thermal-only
// certificate; new coupled source propagation below.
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
// Electrical nonzero Dirichlet values are checked exactly; the error,
// not the trial, has homogeneous anchors.
struct CoupledElementInterval {
    I volume,edge_squared;
    std::array<V,4> gradients;
};
CoupledElementInterval coupled_element(const fem::TetrahedralMesh3D& mesh,const fem::Tetrahedron3D&t){
    const auto a=delta(mesh.nodes[t[1]],mesh.nodes[t[0]]);
    const auto b=delta(mesh.nodes[t[2]],mesh.nodes[t[0]]);
    const auto c=delta(mesh.nodes[t[3]],mesh.nodes[t[0]]);
    const auto bc=cross(b,c),ca=cross(c,a),ab=cross(a,b);const auto det=dot(a,bc);
    if(det.lo<=0&&det.hi>=0)throw Uncertifiable("Cannot enclose coupled tetrahedron determinant.");
    CoupledElementInterval r;r.volume=div(abs_interval(det),point(6.));
    if(!(r.volume.lo>0))throw Uncertifiable("Coupled tetrahedron volume lower bound is not positive.");
    auto&g=r.gradients;
    for(std::size_t k=0;k<3;++k){g[1][k]=div(bc[k],det);g[2][k]=div(ca[k],det);g[3][k]=div(ab[k],det);g[0][k]=neg(add(add(g[1][k],g[2][k]),g[3][k]));}
    for(std::size_t i=0;i<4;++i)for(std::size_t j=i+1;j<4;++j)
        for(const auto&x:delta(mesh.nodes[t[i]],mesh.nodes[t[j]]))r.edge_squared=add(r.edge_squared,square(x));
    return r;
}
V coupled_gradient(const CoupledElementInterval& c,const fem::Tetrahedron3D&t,std::span<const double> u){
    V grad{};for(std::size_t v=1;v<4;++v)for(std::size_t k=0;k<3;++k)
        grad[k]=add(grad[k],mul(sub(point(u[t[v]]),point(u[t[0]])),c.gradients[v][k]));
    return grad;
}
void add_coupled_edges(EdgeWeights& weights,const fem::Tetrahedron3D&t,I weighted_volume,I edge_squared){
    const double w=div(weighted_volume,edge_squared).lo;if(!(w>0))throw Uncertifiable("Nonpositive coupled edge lower bound.");
    for(std::size_t i=0;i<4;++i)for(std::size_t j=i+1;j<4;++j){
        const Edge edge=std::minmax(t[i],t[j]);auto[it,new_entry]=weights.emplace(edge,w);if(!new_entry)it->second=down(it->second+w);
    }
}
double coupled_residual(const std::vector<I>&r,const std::vector<bool>&fixed){
    double squared=0.;for(std::size_t i=0;i<r.size();++i)if(!fixed[i]){
        const double v=std::max(std::abs(r[i].lo),std::abs(r[i].hi));if(v>0)squared=up(squared+up(v*v));
    }return sqrt_upper(squared);
}
double positive_div_upper(double a,double b){return a==0.?0.:up(a/b);}
double positive_add_upper(double a,double b){if(a==0.)return b;if(b==0.)return a;return up(a+b);}
double positive_mul_upper(double a,double b){return a==0.||b==0.?0.:up(a*b);}
}
ElectrothermalDiscreteCertificate3D certify_electrothermal_trial_3d(
    const ElectrothermalReducedCoupon3D&coupon,const ElectrothermalReducedParameters3D&parameters,
    std::span<const double> voltage,std::span<const double> temperature,double voltage_tolerance,double temperature_tolerance){
    if(!std::isfinite(voltage_tolerance)||voltage_tolerance<=0||!std::isfinite(temperature_tolerance)||temperature_tolerance<=0)
        throw std::invalid_argument("Coupled certificate tolerances must be finite and positive.");
    ElectrothermalDiscreteCertificate3D answer;
    try{
        require_environment();
        const auto problem=make_affine_electrothermal_problem_3d(coupon,parameters);
        const auto&mesh=problem.electrical.mesh;const std::size_t N=mesh.nodes.size();
        if(voltage.size()!=N||temperature.size()!=N)throw std::invalid_argument("Coupled certificate trial dimension mismatch.");
        std::vector<bool> ef(N,false),tf(N,false);
        for(const auto&c:problem.electrical.dirichlet_constraints){
            ef[c.node]=true;if(voltage[c.node]!=c.value)throw std::invalid_argument("Coupled voltage trial violates exact rounded Dirichlet value.");
        }
        for(const auto&c:problem.thermal.dirichlet_constraints){
            tf[c.node]=true;if(temperature[c.node]!=0.)throw std::invalid_argument("Coupled thermal trial violates exact zero-rise anchor.");
        }
        for(std::size_t i=0;i<N;++i)if(!std::isfinite(voltage[i])||!std::isfinite(temperature[i]))
            throw std::invalid_argument("Nonfinite coupled certificate trial.");
        EdgeWeights we,wt;std::vector<I> er(N),tr(N);I total_joule{};
        for(std::size_t e=0;e<mesh.elements.size();++e){
            const auto&t=mesh.elements[e];const auto geom=coupled_element(mesh,t);
            const auto ge=coupled_gradient(geom,t,voltage),gt=coupled_gradient(geom,t,temperature);
            const auto ev=mul(point(problem.electrical.cell_diffusivity[e]),geom.volume);
            const auto tv=mul(point(problem.thermal.cell_diffusivity[e]),geom.volume);
            I squaregrad{};for(auto a:ge)squaregrad=add(squaregrad,square(a));
            const I joule=mul(ev,squaregrad);total_joule=add(total_joule,joule);
            const double base=problem.thermal.cell_source.empty()?0.:problem.thermal.cell_source[e];
            const auto source=div(add(mul(point(base),geom.volume),joule),point(4.));
            for(std::size_t v=0;v<4;++v){
                er[t[v]]=add(er[t[v]],mul(ev,dot(geom.gradients[v],ge)));
                tr[t[v]]=add(tr[t[v]],sub(mul(tv,dot(geom.gradients[v],gt)),source));
            }
            add_coupled_edges(we,t,ev,geom.edge_squared);add_coupled_edges(wt,t,tv,geom.edge_squared);
        }
        ElectrothermalDiscreteErrorBounds3D b;
        b.electrical_coercivity_lower_S=lower_coercivity(we,ef);
        b.thermal_coercivity_lower_W_per_K=lower_coercivity(wt,tf);
        b.graph_edges=we.size();
        b.electrical_residual_upper_A=coupled_residual(er,ef);
        b.voltage_l2_error_upper_V=positive_div_upper(b.electrical_residual_upper_A,b.electrical_coercivity_lower_S);
        b.electrical_energy_error_upper_sqrt_W=positive_div_upper(b.electrical_residual_upper_A,sqrt_lower(b.electrical_coercivity_lower_S));
        b.trial_joule_power_upper_W=std::max(0.,total_joule.hi);
        // If cell integrated Joule powers P, sum |P(V)-P(Vhat)| <=
        // 2 ||Vhat||_Ae ||e||_Ae + ||e||_Ae^2 by weighted Cauchy.
        // Each P1 cell load distributes delta P/4 to four vertices;
        // its Euclidean norm is <= |delta P|/2, also after restriction.
        const double E=b.electrical_energy_error_upper_sqrt_W;
        b.coupled_joule_cell_l1_error_upper_W=positive_add_upper(
            positive_mul_upper(positive_mul_upper(2.,sqrt_upper(b.trial_joule_power_upper_W)),E),positive_mul_upper(E,E));
        b.coupled_joule_free_load_l2_error_upper_W=positive_mul_upper(.5,b.coupled_joule_cell_l1_error_upper_W);
        b.thermal_trial_residual_upper_W=coupled_residual(tr,tf);
        b.coupled_thermal_residual_upper_W=positive_add_upper(b.thermal_trial_residual_upper_W,b.coupled_joule_free_load_l2_error_upper_W);
        b.temperature_l2_error_upper_K=positive_div_upper(b.coupled_thermal_residual_upper_W,b.thermal_coercivity_lower_W_per_K);
        b.thermal_energy_error_upper_sqrt_W_K=positive_div_upper(b.coupled_thermal_residual_upper_W,sqrt_lower(b.thermal_coercivity_lower_W_per_K));
        answer.bounds=b;
        answer.status=b.voltage_l2_error_upper_V<=voltage_tolerance&&b.temperature_l2_error_upper_K<=temperature_tolerance?
            ElectrothermalDiscreteCertificateStatus3D::WithinBothTolerances:ElectrothermalDiscreteCertificateStatus3D::AboveTolerance;
        answer.diagnostic="Conservative exact-real coupled discrete P1 bounds under supported outward interval arithmetic only.";
    }catch(const Uncertifiable&e){answer.diagnostic=e.what();}
    return answer;
}
ElectrothermalFunctionalDuals3D solve_electrothermal_functional_duals_3d(
    const ElectrothermalReducedCoupon3D& coupon,const ElectrothermalReducedParameters3D& parameters,
    std::span<const double> voltage,std::span<const double> weights,
    const linalg::SolverOptions& electrical_options,const linalg::SolverOptions& thermal_options){
    auto p=make_affine_electrothermal_problem_3d(coupon,parameters);
    const auto& mesh=p.electrical.mesh;const auto n=mesh.nodes.size();
    if(voltage.size()!=n||weights.size()!=n)throw std::invalid_argument("Functional dual input dimension mismatch.");
    for(std::size_t i=0;i<n;++i)if(!std::isfinite(voltage[i])||!std::isfinite(weights[i]))
        throw std::invalid_argument("Nonfinite functional dual input.");
    for(auto c:p.electrical.dirichlet_constraints)if(voltage[c.node]!=c.value)
        throw std::invalid_argument("Functional dual voltage violates exact rounded boundary.");
    p.thermal.cell_source.clear();
    p.thermal.require_anchored_components=true;
    auto z=fem::solve_scalar_diffusion_3d_with_assembled_load(p.thermal,weights,thermal_options);
    if(!z.linear_solver.converged)throw std::runtime_error("Thermal functional dual solve did not converge.");
    std::vector<double> load(n);
    for(std::size_t c=0;c<mesh.elements.size();++c){
        const auto& t=mesh.elements[c];
        const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(mesh,c);
        std::array<long double,3> grad{};long double avg=0;
        for(std::size_t i=0;i<4;++i){
            avg+=static_cast<long double>(z.values[t[i]])/4;
            if(i)for(std::size_t k=0;k<3;++k)
                grad[k]+=(static_cast<long double>(voltage[t[i]])-voltage[t[0]])*g.gradients[i][k];
        }
        const long double ev=static_cast<long double>(p.electrical.cell_diffusivity[c])*std::abs(g.signed_jacobian_determinant)/6;
        for(std::size_t i=0;i<4;++i){
            long double q=0;for(std::size_t k=0;k<3;++k)q+=grad[k]*g.gradients[i][k];
            const auto v=static_cast<long double>(load[t[i]])+2*avg*ev*q;
            if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())throw std::overflow_error("Functional electrical dual load overflow.");
            load[t[i]]=static_cast<double>(v);
        }
    }
    for(auto& c:p.electrical.dirichlet_constraints)c.value=0.;
    p.electrical.require_anchored_components=true;
    auto y=fem::solve_scalar_diffusion_3d_with_assembled_load(p.electrical,load,electrical_options);
    if(!y.linear_solver.converged)throw std::runtime_error("Electrical functional dual solve did not converge.");
    return {std::move(z.values),std::move(y.values)};
}

ElectrothermalFunctionalCertificate3D certify_electrothermal_functional_trial_3d(
    const ElectrothermalReducedCoupon3D& coupon,const ElectrothermalReducedParameters3D& parameters,
    std::span<const double> voltage,std::span<const double> temperature,
    std::span<const double> weights,const ElectrothermalFunctionalDuals3D& duals,double tolerance){
    if(!std::isfinite(tolerance)||tolerance<=0)throw std::invalid_argument("Functional tolerance must be finite and positive.");
    ElectrothermalFunctionalCertificate3D out;
    auto state=certify_electrothermal_trial_3d(coupon,parameters,voltage,temperature,
        std::numeric_limits<double>::max(),std::numeric_limits<double>::max());
    if(!state.bounds){out.diagnostic=state.diagnostic;return out;}
    try{
        require_environment();
        const auto p=make_affine_electrothermal_problem_3d(coupon,parameters);
        const auto& mesh=p.electrical.mesh;const auto n=mesh.nodes.size();
        const auto& z=duals.thermal_dual_K_per_W;const auto& y=duals.electrical_dual_K_per_A;
        if(weights.size()!=n||z.size()!=n||y.size()!=n)throw std::invalid_argument("Functional weight/dual dimension mismatch.");
        std::vector<bool> ef(n),tf(n);
        for(const auto& c:p.electrical.dirichlet_constraints){ef[c.node]=true;if(y[c.node]!=0.)throw std::invalid_argument("Electrical functional dual boundary must be zero.");}
        for(const auto& c:p.thermal.dirichlet_constraints){tf[c.node]=true;if(z[c.node]!=0.)throw std::invalid_argument("Thermal functional dual boundary must be zero.");}
        std::vector<I> rE(n),rT(n),rY(n),rZ(n),weight_free(n);
        I trial{},weighted_power{};double max_avg_z=0;
        for(std::size_t i=0;i<n;++i){
            if(!std::isfinite(weights[i])||!std::isfinite(z[i])||!std::isfinite(y[i]))throw std::invalid_argument("Nonfinite functional weight/dual.");
            trial=add(trial,mul(point(weights[i]),point(temperature[i])));
            rZ[i]=neg(point(weights[i]));weight_free[i]=point(weights[i]);
        }
        for(std::size_t c=0;c<mesh.elements.size();++c){
            const auto& t=mesh.elements[c];const auto g=coupled_element(mesh,t);
            const auto gv=coupled_gradient(g,t,voltage),gt=coupled_gradient(g,t,temperature);
            const auto gz=coupled_gradient(g,t,z),gy=coupled_gradient(g,t,y);
            const auto ev=mul(point(p.electrical.cell_diffusivity[c]),g.volume);
            const auto tv=mul(point(p.thermal.cell_diffusivity[c]),g.volume);
            I power{},avg{};
            for(auto a:gv)power=add(power,square(a));
            power=mul(ev,power);
            for(auto node:t)avg=add(avg,div(point(z[node]),point(4.)));
            max_avg_z=std::max(max_avg_z,abs_interval(avg).hi);
            weighted_power=add(weighted_power,mul(square(avg),power));
            const auto base=p.thermal.cell_source.empty()?0.:p.thermal.cell_source[c];
            const auto source=div(add(mul(point(base),g.volume),power),point(4.));
            for(std::size_t i=0;i<4;++i){
                const auto v=t[i];
                const auto electrical=mul(ev,dot(g.gradients[i],gv));
                rE[v]=add(rE[v],electrical);
                rT[v]=add(rT[v],sub(mul(tv,dot(g.gradients[i],gt)),source));
                rZ[v]=add(rZ[v],mul(tv,dot(g.gradients[i],gz)));
                rY[v]=add(rY[v],sub(mul(ev,dot(g.gradients[i],gy)),mul(mul(point(2.),avg),electrical)));
            }
        }
        I corrT{},corrE{};
        for(std::size_t i=0;i<n;++i){
            if(!tf[i])corrT=sub(corrT,mul(point(z[i]),rT[i]));
            if(!ef[i])corrE=sub(corrE,mul(point(y[i]),rE[i]));
        }
        ElectrothermalFunctionalBounds3D b;b.state_bounds=*state.bounds;
        const auto& s=b.state_bounds;
        b.thermal_dual_residual_upper=coupled_residual(rZ,tf);
        b.electrical_dual_residual_upper=coupled_residual(rY,ef);
        b.thermal_dual_remainder_upper_K=positive_mul_upper(b.thermal_dual_residual_upper,s.temperature_l2_error_upper_K);
        b.linear_joule_remainder_upper_K=positive_mul_upper(b.electrical_dual_residual_upper,s.voltage_l2_error_upper_V);
        b.quadratic_joule_remainder_upper_K=positive_mul_upper(max_avg_z,
            positive_mul_upper(s.electrical_energy_error_upper_sqrt_W,s.electrical_energy_error_upper_sqrt_W));
        const auto thermal_only_linear=positive_mul_upper(positive_mul_upper(2.,sqrt_upper(std::max(0.,weighted_power.hi))),
                                                         s.electrical_energy_error_upper_sqrt_W);
        const auto thermal_plus_quad=positive_add_upper(b.thermal_dual_remainder_upper_K,b.quadratic_joule_remainder_upper_K);
        const auto naive_error=positive_mul_upper(coupled_residual(weight_free,tf),s.temperature_l2_error_upper_K);
        const auto widen=[](I a,double d){return add(a,{-d,d});};
        const auto naive=widen(trial,naive_error);
        const auto one=widen(add(trial,corrT),positive_add_upper(thermal_plus_quad,thermal_only_linear));
        const auto two=widen(add(add(trial,corrT),corrE),positive_add_upper(thermal_plus_quad,b.linear_joule_remainder_upper_K));
        const I intersect{std::max({naive.lo,one.lo,two.lo}),std::min({naive.hi,one.hi,two.hi})};
        if(intersect.lo>intersect.hi)throw Uncertifiable("Functional enclosure intersection is empty.");
        auto interval=[](I a){return ElectrothermalFunctionalInterval3D{a.lo,a.hi};};
        b.trial_functional=interval(trial);b.naive_state_interval=interval(naive);
        b.thermal_dual_interval=interval(one);b.coupled_dual_interval=interval(two);b.intersection=interval(intersect);
        b.corrected_value_K=std::midpoint(intersect.lo,intersect.hi);
        b.corrected_error_upper_K=std::max(abs_interval(sub(point(b.corrected_value_K),point(intersect.lo))).hi,
                                          abs_interval(sub(point(b.corrected_value_K),point(intersect.hi))).hi);
        out.bounds=std::move(b);
        out.status=out.bounds->corrected_error_upper_K<=tolerance?ElectrothermalFunctionalCertificateStatus3D::WithinTolerance:
            ElectrothermalFunctionalCertificateStatus3D::AboveTolerance;
        out.diagnostic="Exact-real discrete linear functional enclosure using primal and two independent dual residuals.";
    }catch(const Uncertifiable& e){out.diagnostic=e.what();}
    return out;
}

} // namespace toxal::physics
