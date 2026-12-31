#include "toxal/physics/scalar_diffusion_uq_2d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;
class SplitMix64 {
    std::uint64_t state;
public:
    explicit SplitMix64(std::uint64_t seed):state(seed){}
    std::uint64_t next(){
        auto z=(state+=UINT64_C(0x9e3779b97f4a7c15));
        z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
        z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
        return z^(z>>31);
    }
    std::size_t bounded(std::size_t n){
        const auto b=static_cast<std::uint64_t>(n),threshold=(UINT64_C(0)-b)%b;
        std::uint64_t r;
        do{r=next();}while(r<threshold);
        return static_cast<std::size_t>(r%b);
    }
    double unit(){return static_cast<double>(next()>>11)*0x1.0p-53;}
};
void validate_range(DiffusionUQRange2D r,bool strictly_positive){
    if(!std::isfinite(r.lower)||!std::isfinite(r.upper)||r.upper<r.lower||
       (strictly_positive?r.lower<=0:r.lower<0))
        throw std::invalid_argument("invalid uniform diffusion multiplier interval");
}
double finite_double(W v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("diffusion UQ result outside finite double range");
    return static_cast<double>(v);
}
double sample(DiffusionUQRange2D r,std::size_t stratum,std::size_t n,SplitMix64& gen){
    const W u=(static_cast<W>(stratum)+gen.unit())/n;
    return finite_double((1-u)*r.lower+u*r.upper);
}
DiffusionUQSummary2D summarize(std::vector<double> x,double threshold){
    W mean=0,m2=0;
    std::size_t count=0,exceed=0;
    for(double v:x){
        const W delta=static_cast<W>(v)-mean;
        mean+=delta/static_cast<W>(++count);
        m2+=delta*(static_cast<W>(v)-mean);
        if(v>threshold)++exceed;
    }
    std::sort(x.begin(),x.end());
    auto quantile=[&](W p){
        const W i=p*(x.size()-1);
        const auto a=static_cast<std::size_t>(i),b=std::min(a+1,x.size()-1);
        const W f=i-a;
        return finite_double((1-f)*x[a]+f*x[b]);
    };
    return {finite_double(mean),finite_double(count>1?std::sqrt(std::max(W{0},m2)/(count-1)):0),
            x.front(),x.back(),quantile(.05L),quantile(.5L),quantile(.95L),
            static_cast<double>(exceed)/static_cast<double>(count)};
}
double rms(const std::vector<double>& x){
    // scaled Euclidean norm avoids squaring large double values.
    W norm=0;
    for(double v:x)norm=std::hypot(norm,static_cast<W>(v));
    return finite_double(norm/std::sqrt(static_cast<W>(x.size())));
}
struct Metrics {double mean{},maximum{},residual{};};
Metrics run(const fem::ScalarDiffusion2DProblem& geometry,const DiffusionUQRectangle2D& p,
            double k,double f,const linalg::SolverOptions& options){
    auto problem=geometry;
    problem.diffusivity=[&](double x,double y){
        const double v=finite_double(static_cast<W>(k)*p.reference_conductivity(x,y));
        if(v<=0)throw std::invalid_argument("nonpositive sampled conductivity");
        return v;
    };
    problem.source=[&](double x,double y){
        return finite_double(static_cast<W>(f)*p.reference_source(x,y));
    };
    auto solution=fem::solve_scalar_diffusion_2d(problem,options);
    if(!solution.linear_solver.converged||solution.values.size()!=problem.mesh.nodes.size())
        throw std::runtime_error("diffusion UQ sample failed native convergence");
    W area=0,integral=0;
    double mx=-std::numeric_limits<double>::infinity();
    for(double v:solution.values){
        if(!std::isfinite(v))throw std::runtime_error("nonfinite diffusion UQ sample");
        mx=std::max(mx,v);
    }
    for(const auto& t:problem.mesh.elements){
        const auto& a=problem.mesh.nodes[t[0]],&b=problem.mesh.nodes[t[1]],&c=problem.mesh.nodes[t[2]];
        const W ar=std::abs((static_cast<W>(b.x)-a.x)*(static_cast<W>(c.y)-a.y)
                          -(static_cast<W>(b.y)-a.y)*(static_cast<W>(c.x)-a.x))/2;
        area+=ar;
        integral+=ar*(static_cast<W>(solution.values[t[0]])+solution.values[t[1]]+solution.values[t[2]])/3;
    }
    return {finite_double(integral/area),mx,solution.linear_solver.residual_norm};
}
}
DiffusionUQResult2D solve_scalar_diffusion_uq_2d(const DiffusionUQRectangle2D& p,
        const DiffusionUQOptions2D& o,const linalg::SolverOptions& solver){
    validate_range(o.conductivity,true);validate_range(o.source,false);
    if(!std::isfinite(p.width)||!std::isfinite(p.height)||p.width<=0||p.height<=0||
       !p.reference_conductivity||!p.reference_source||!p.dirichlet_value||
       !o.samples||o.samples>4096||o.coarse_subdivisions<2||o.coarse_subdivisions>128||
       o.refinement_factor<2||o.refinement_factor>8||
       o.coarse_subdivisions>128/o.refinement_factor||!std::isfinite(o.exceedance_threshold))
        throw std::invalid_argument("invalid bounded diffusion UQ options");
    const auto nf=o.coarse_subdivisions*o.refinement_factor,nc=o.coarse_subdivisions;
    if(o.samples*((nc+1)*(nc+1)+(nf+1)*(nf+1))>20000000)
        throw std::invalid_argument("diffusion UQ paired nodal solve budget exceeded");
    auto mesh=[&](std::size_t n){
        auto m=fem::make_rectangle_mesh_2d(0,p.width,0,p.height,n,n);
        fem::ScalarDiffusion2DProblem result;
        result.mesh=std::move(m.mesh);
        for(auto id:m.boundary_nodes){
            const auto& xy=result.mesh.nodes[id];
            double v=p.dirichlet_value(xy.x,xy.y);
            if(!std::isfinite(v))throw std::invalid_argument("nonfinite UQ boundary trace");
            result.dirichlet_constraints.push_back({id,v});
        }
        return result;
    };
    auto coarse=mesh(nc),fine=mesh(nf);
    SplitMix64 rng(o.seed);
    std::vector<std::size_t> strata(o.samples);
    std::iota(strata.begin(),strata.end(),0);
    for(std::size_t n=o.samples;n>1;--n)std::swap(strata[n-1],strata[rng.bounded(n)]);
    DiffusionUQResult2D result;
    result.coarse_nodes=coarse.mesh.nodes.size();result.fine_nodes=fine.mesh.nodes.size();
    std::vector<double> cm,fm,cx,fx,dm,dx;
    result.samples.reserve(o.samples);
    for(std::size_t i=0;i<o.samples;i++){
        double k=sample(o.conductivity,i,o.samples,rng),f=sample(o.source,strata[i],o.samples,rng);
        const auto a=run(coarse,p,k,f,solver),b=run(fine,p,k,f,solver);
        result.samples.push_back({i,strata[i],k,f,a.mean,b.mean,a.maximum,b.maximum,a.residual,b.residual});
        cm.push_back(a.mean);fm.push_back(b.mean);cx.push_back(a.maximum);fx.push_back(b.maximum);
        dm.push_back(finite_double(static_cast<W>(b.mean)-a.mean));dx.push_back(finite_double(static_cast<W>(b.maximum)-a.maximum));
    }
    result.coarse_area_mean=summarize(cm,o.exceedance_threshold);
    result.fine_area_mean=summarize(fm,o.exceedance_threshold);
    result.coarse_maximum=summarize(cx,o.exceedance_threshold);
    result.fine_maximum=summarize(fx,o.exceedance_threshold);
    result.paired_mean_change=summarize(dm,0);result.paired_maximum_change=summarize(dx,0);
    result.area_mean_change_rms=rms(dm);result.maximum_change_rms=rms(dx);
    return result;
}
}
