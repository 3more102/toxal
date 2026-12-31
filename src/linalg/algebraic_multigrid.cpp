#include "toxal/linalg/algebraic_multigrid.hpp"
#include "cg_preconditioner.hpp"
#include "csr_exact_dot.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace toxal::linalg {
namespace {

struct Edge { std::size_t to; double weight; }; // positive conductance
struct Link { std::size_t a,b; double weight; };
struct SmootherBlock {
    std::vector<std::size_t> nodes;
    std::vector<long double> factor,work;
};
struct Level {
    std::vector<std::size_t> offsets;
    std::vector<Edge> edges;
    std::vector<double> diagonal;
    std::vector<long double> anchor;
    std::vector<std::size_t> parent;
    std::vector<double> rhs, x;
    std::vector<long double> factor; // terminal lower Cholesky, bounded
    std::vector<long double> dense_work;
    std::vector<SmootherBlock> smoother;
    std::vector<std::size_t> smoother_owner;
    [[nodiscard]] std::size_t size() const {return diagonal.size();}
    [[nodiscard]] std::span<const Edge> neighbors(std::size_t i) const {
        return std::span(edges).subspan(offsets[i],offsets[i+1]-offsets[i]);
    }
};

double checked(long double x) {
    if (!std::isfinite(x) || std::abs(x)>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("AMG coefficient is outside binary64 range.");
    auto v=static_cast<double>(x);
    if (x!=0 && v==0) throw std::overflow_error("AMG coefficient underflow.");
    return v;
}

void verify(Level& l) {
    const auto n=l.size();
    std::vector<unsigned char> seen(n,0);
    std::vector<std::size_t> stack;
    // Certify the sign of every represented row sum using native exact
    // binary64 accumulators, not cancellation-prone floating subtraction.
    for(std::size_t i=0;i<n;++i) {
        if (!(l.diagonal[i]>0) || !std::isfinite(l.diagonal[i]))
            throw std::invalid_argument("AMG requires a positive finite diagonal.");
        detail::ExactAccumulator positive{},negative{};
        detail::add_exact_product(positive,negative,l.diagonal[i],1.);
        for(auto e:l.neighbors(i))detail::add_exact_product(positive,negative,-e.weight,1.);
        const auto end=detail::differing_limb_end(positive,negative);
        if(end&&positive[end-1]<negative[end-1])
            throw std::invalid_argument("AMG requires exact represented row diagonal dominance.");
        l.anchor[i]=end?detail::round_exact_accumulator(
            detail::subtract_accumulators(positive,negative,end),false,end):0.;
    }
    for(std::size_t i=0;i<n;++i)if(!seen[i]) {
        stack.push_back(i);seen[i]=1;bool anchored=false;
        while(!stack.empty()) {
            const auto j=stack.back();stack.pop_back();
            anchored=anchored||l.anchor[j]>0;
            for(auto e:l.neighbors(j))if(!seen[e.to]){seen[e.to]=1;stack.push_back(e.to);}
        }
        if(!anchored)throw std::invalid_argument("AMG requires an anchor in every connected component.");
    }
}

Level fine_level(const CsrMatrix& a) {
    if(a.rows()==0||a.columns()!=a.rows())throw std::invalid_argument("AMG requires a nonempty square matrix.");
    Level l;const auto n=a.rows();l.diagonal.resize(n);l.anchor.resize(n);l.offsets.resize(n+1);
    l.edges.reserve(a.non_zeros()>n?a.non_zeros()-n:0);
    a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
        if(!std::isfinite(v))throw std::invalid_argument("AMG requires finite entries.");
        if(i==j){l.diagonal[i]=v;return;}
        if(v==0)return;
        if(v>0||a.at(j,i)!=v)throw std::invalid_argument("AMG requires exact symmetry and nonpositive off-diagonals.");
        l.edges.push_back({j,-v});++l.offsets[i+1];
    });
    std::partial_sum(l.offsets.begin(),l.offsets.end(),l.offsets.begin());
    verify(l);return l;
}

std::size_t aggregate(Level& l,std::size_t max_size) {
    constexpr auto none=std::numeric_limits<std::size_t>::max();
    l.parent.assign(l.size(),none);
    std::size_t groups=0;
    // Deterministic graph-only seed order: expand through strongest
    // available conductance (ties by lowest vertex index).
    std::vector<std::size_t> cluster;
    for(std::size_t i=0;i<l.size();++i)if(l.parent[i]==none) {
        l.parent[i]=groups;cluster.clear();cluster.push_back(i);
        while(cluster.size()<max_size) {
            double best=0;std::size_t next=none;
            for(auto j:cluster)for(auto e:l.neighbors(j))
                if(l.parent[e.to]==none &&
                   (e.weight>best||(e.weight==best&&e.to<next))) {
                    best=e.weight;next=e.to;
                }
            if(next==none)break;
            l.parent[next]=groups;cluster.push_back(next);
        }
        ++groups;
    }
    return groups;
}

Level coarsen(const Level& l,std::size_t groups) {
    Level c;c.diagonal.resize(groups);c.anchor.resize(groups);c.offsets.resize(groups+1);
    std::vector<Link> links;links.reserve(l.edges.size()/2);
    std::vector<long double> anchor(groups,0);
    for(std::size_t i=0;i<l.size();++i){
        const auto a=l.parent[i];anchor[a]+=l.anchor[i];
        for(auto e:l.neighbors(i))if(i<e.to&&a!=l.parent[e.to]){
            auto b=l.parent[e.to];links.push_back({std::min(a,b),std::max(a,b),e.weight});
        }
    }
    std::stable_sort(links.begin(),links.end(),[](const Link& a,const Link& b){
        return std::tie(a.a,a.b)<std::tie(b.a,b.b);
    });
    // Galerkin P^T A P: internal edges cancel, exterior edges sum,
    // anchor conductances sum. Assemble symmetric directions from one
    // reduction, avoiding independent rounding on transpose entries.
    std::size_t unique=0;
    for(std::size_t i=0;i<links.size();){
        auto edge=links[i];long double w=0;
        do{w+=links[i++].weight;}while(i<links.size()&&links[i].a==edge.a&&links[i].b==edge.b);
        edge.weight=checked(w);links[unique++]=edge;
        ++c.offsets[edge.a+1];++c.offsets[edge.b+1];
    }
    links.resize(unique);
    std::partial_sum(c.offsets.begin(),c.offsets.end(),c.offsets.begin());
    c.edges.resize(c.offsets.back());
    auto cursor=c.offsets;
    for(auto e:links){
        c.edges[cursor[e.a]++]={e.b,e.weight};
        c.edges[cursor[e.b]++]={e.a,e.weight};
    }
    for(std::size_t i=0;i<groups;++i) {
        auto sum=anchor[i];for(auto e:c.neighbors(i))sum+=e.weight;
        c.diagonal[i]=checked(sum);
    }
    // If rounding destroys represented diagonal dominance or all anchors
    // on a component, refuse that hierarchy instead of silently adding a shift.
    verify(c);
    c.rhs.resize(groups);c.x.resize(groups);
    return c;
}

void factor_terminal(Level& l) {
    const auto n=l.size();l.factor.assign(n*n,0);l.dense_work.resize(n);
    for(std::size_t i=0;i<n;++i){
        l.factor[i*n+i]=l.diagonal[i];
        for(auto e:l.neighbors(i))if(e.to<i)l.factor[i*n+e.to]=-e.weight;
    }
    for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j){
        auto x=l.factor[i*n+j];
        for(std::size_t k=0;k<j;++k)x-=l.factor[i*n+k]*l.factor[j*n+k];
        if(i==j){
            if(!(x>0)||!std::isfinite(x))throw std::runtime_error("AMG terminal Cholesky pivot invalid.");
            l.factor[i*n+j]=std::sqrt(x);
        }else l.factor[i*n+j]=x/l.factor[j*n+j];
    }
}

void factor_block(SmootherBlock& block,const Level& l) {
    const auto n=block.nodes.size();block.factor.assign(n*n,0);block.work.resize(n);
    std::vector<std::size_t> order=block.nodes;
    for(std::size_t i=0;i<n;i++){
        const auto id=order[i];block.factor[i*n+i]=l.diagonal[id];
        for(auto e:l.neighbors(id)){
            const auto it=std::find(order.begin(),order.begin()+i,e.to);
            if(it!=order.begin()+i)block.factor[i*n+static_cast<std::size_t>(it-order.begin())]=-e.weight;
        }
    }
    for(std::size_t i=0;i<n;i++)for(std::size_t j=0;j<=i;j++){
        auto x=block.factor[i*n+j];
        for(std::size_t k=0;k<j;k++)x-=block.factor[i*n+k]*block.factor[j*n+k];
        if(i==j){
            if(!(x>0)||!std::isfinite(x))throw std::runtime_error("AMG strong-block principal Cholesky pivot invalid.");
            block.factor[i*n+j]=std::sqrt(x);
        }else block.factor[i*n+j]=x/block.factor[j*n+j];
    }
}
void build_smoother(Level& l,std::size_t capacity,double ratio){
    constexpr auto none=std::numeric_limits<std::size_t>::max();
    l.smoother_owner.assign(l.size(),none);
    std::vector<double> strongest(l.size(),0);
    for(std::size_t i=0;i<l.size();i++)for(auto e:l.neighbors(i))strongest[i]=std::max(strongest[i],e.weight);
    for(std::size_t i=0;i<l.size();i++)if(l.smoother_owner[i]==none){
        const auto owner=l.smoother.size();SmootherBlock block;block.nodes.push_back(i);l.smoother_owner[i]=owner;
        while(block.nodes.size()<capacity){
            double best=0;std::size_t next=none;
            for(auto u:block.nodes)for(auto e:l.neighbors(u)){
                if(l.smoother_owner[e.to]!=none||
                   static_cast<long double>(e.weight)<static_cast<long double>(ratio)*std::max(strongest[u],strongest[e.to]))continue;
                if(e.weight>best||(e.weight==best&&e.to<next)){best=e.weight;next=e.to;}
            }
            if(next==none)break;
            block.nodes.push_back(next);l.smoother_owner[next]=owner;
        }
        factor_block(block,l);l.smoother.push_back(std::move(block));
    }
}
void sweep_block(Level& l,std::size_t b,std::span<const double> rhs,std::span<double> x){
    auto& block=l.smoother[b];const auto n=block.nodes.size();auto& y=block.work;
    for(std::size_t i=0;i<n;i++){
        const auto id=block.nodes[i];long double r=rhs[id];
        for(auto e:l.neighbors(id))if(l.smoother_owner[e.to]!=b)r+=static_cast<long double>(e.weight)*x[e.to];
        for(std::size_t j=0;j<i;j++)r-=block.factor[i*n+j]*y[j];
        y[i]=r/block.factor[i*n+i];
    }
    for(std::size_t i=n;i-->0;){
        auto r=y[i];for(std::size_t j=i+1;j<n;j++)r-=block.factor[j*n+i]*y[j];
        y[i]=r/block.factor[i*n+i];x[block.nodes[i]]=checked(y[i]);
    }
}
class Hierarchy {
public:
    Hierarchy(const CsrMatrix& a,const AlgebraicMultigridOptions& o) {
        if(o.aggregate_size<2||o.aggregate_size>8||o.coarse_size<1||o.coarse_size>64||
           o.max_levels<1||o.max_levels>64||o.smoother_block_size<1||o.smoother_block_size>64||
           !std::isfinite(o.strong_connection_ratio)||o.strong_connection_ratio<=0||o.strong_connection_ratio>1)
            throw std::invalid_argument("AMG options outside bounded ranges.");
        levels.push_back(fine_level(a));
        while(levels.back().size()>o.coarse_size&&levels.size()<o.max_levels){
            auto& l=levels.back();const auto groups=aggregate(l,o.aggregate_size);
            if(groups==l.size()){l.parent.clear();break;}
            auto c=coarsen(l,groups);levels.push_back(std::move(c));
        }
        if(levels.back().size()<=o.coarse_size)factor_terminal(levels.back());
        // Otherwise the bounded terminal is one symmetric GS action (SPD).
        if(o.smoother_block_size>1)for(auto& l:levels)
            if(l.factor.empty())build_smoother(l,o.smoother_block_size,o.strong_connection_ratio);
    }
    std::vector<Level> levels;
    std::size_t applications{};
    void apply(std::span<const double> rhs,std::span<double> x) {
        if(rhs.size()!=levels.front().size()||x.size()!=rhs.size()||
           !std::all_of(rhs.begin(),rhs.end(),[](double v){return std::isfinite(v);}))
            throw std::invalid_argument("AMG inverse action requires finite matching vectors.");
        ++applications;cycle(0,rhs,x);
    }
private:
    void cycle(std::size_t k,std::span<const double> rhs,std::span<double> x) {
        auto& l=levels[k];const auto n=l.size();
        if(!l.factor.empty()){
            auto& y=l.dense_work;
            for(std::size_t i=0;i<n;++i){
                long double r=rhs[i];for(std::size_t j=0;j<i;++j)r-=l.factor[i*n+j]*y[j];
                y[i]=r/l.factor[i*n+i];
            }
            for(std::size_t i=n;i-->0;){
                auto r=y[i];for(std::size_t j=i+1;j<n;++j)r-=l.factor[j*n+i]*y[j];
                y[i]=r/l.factor[i*n+i];x[i]=checked(y[i]);
            }
            return;
        }
        // Forward GS from zero, followed by Galerkin coarse correction,
        // then its transpose backward GS. Scratch values never leak.
        if(!l.smoother.empty()){
            std::fill(x.begin(),x.end(),0);
            for(std::size_t i=0;i<l.smoother.size();i++)sweep_block(l,i,rhs,x);
        }else for(std::size_t i=0;i<n;++i) {
            long double r=rhs[i];for(auto e:l.neighbors(i))if(e.to<i)r+=static_cast<long double>(e.weight)*x[e.to];
            x[i]=checked(r/l.diagonal[i]);
        }
        if(k+1<levels.size()) {
            auto& c=levels[k+1];std::fill(c.rhs.begin(),c.rhs.end(),0);
            for(std::size_t i=0;i<n;++i) {
                long double r=static_cast<long double>(rhs[i])-static_cast<long double>(l.diagonal[i])*x[i];
                for(auto e:l.neighbors(i))r+=static_cast<long double>(e.weight)*x[e.to];
                c.rhs[l.parent[i]]+=checked(r);
            }
            cycle(k+1,c.rhs,c.x);
            for(std::size_t i=0;i<n;++i)x[i]+=c.x[l.parent[i]];
        }
        if(!l.smoother.empty()){
            for(std::size_t i=l.smoother.size();i-->0;)sweep_block(l,i,rhs,x);
        }else for(std::size_t i=n;i-->0;) {
            long double r=rhs[i];for(auto e:l.neighbors(i))r+=static_cast<long double>(e.weight)*x[e.to];
            x[i]=checked(r/l.diagonal[i]);
        }
    }
};
} // namespace

AlgebraicMultigridResult solve_algebraic_multigrid_cg(
    const CsrMatrix& matrix,std::span<const double> rhs,const SolverOptions& options,
    const AlgebraicMultigridOptions& multigrid,std::span<const double> initial_guess) {
    if(options.preconditioner!=PreconditionerType::None)
        throw std::invalid_argument("AMG replaces the standard CG preconditioner.");
    Hierarchy h(matrix,multigrid);AlgebraicMultigridResult r;
    for(const auto& l:h.levels){
        r.level_sizes.push_back(l.size());r.level_nonzeros.push_back(l.size()+l.edges.size());
        if(!l.factor.empty()){
            r.level_smoother_blocks.push_back(0);r.level_max_smoother_block.push_back(0);r.level_smoother_factor_entries.push_back(0);
        }else if(l.smoother.empty()){
            r.level_smoother_blocks.push_back(l.size());r.level_max_smoother_block.push_back(1);r.level_smoother_factor_entries.push_back(0);
        }else{
            std::size_t mx=0,entries=0;for(const auto& b:l.smoother){mx=std::max(mx,b.nodes.size());entries+=b.factor.size();}
            r.level_smoother_blocks.push_back(l.smoother.size());r.level_max_smoother_block.push_back(mx);r.level_smoother_factor_entries.push_back(entries);
        }
    }
    r.solver=detail::solve_cg_with_inverse_action(matrix,rhs,options,
        {&h,[](void* self,std::span<const double> b,std::span<double> x){
            static_cast<Hierarchy*>(self)->apply(b,x);}},initial_guess);
    r.inverse_applications=h.applications;return r;
}
std::vector<double> apply_algebraic_multigrid(
    const CsrMatrix& matrix,std::span<const double> rhs,const AlgebraicMultigridOptions& multigrid) {
    Hierarchy h(matrix,multigrid);std::vector<double> z(matrix.rows());h.apply(rhs,z);return z;
}
} // namespace toxal::linalg
