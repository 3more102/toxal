#include "toxal/linalg/compatible_graph_laplacian.hpp"
#include "cg_preconditioner.hpp"
#include "csr_exact_dot.hpp"
#include "krylov_norm.hpp"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>
namespace toxal::linalg {
namespace {
using W=long double;
constexpr W inf=std::numeric_limits<W>::infinity();
W up(W x){return std::nextafter(x,inf);}
W down(W x){return x>0?std::nextafter(x,0.L):0;}
double upper_double(W x){
    if(x>std::numeric_limits<double>::max()||!std::isfinite(x))return std::numeric_limits<double>::infinity();
    double d=static_cast<double>(x);if(static_cast<W>(d)<x)d=std::nextafter(d,std::numeric_limits<double>::infinity());return d;
}
double lower_double(W x){
    if(x>std::numeric_limits<double>::max())return std::numeric_limits<double>::max();
    double d=static_cast<double>(x);if(static_cast<W>(d)>x)d=std::nextafter(d,0.);return d;
}
double narrow(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("Graph Laplacian action exceeds finite binary64.");
    return static_cast<double>(x);
}
W exact_abs_upper(const detail::ExactAccumulator&p,const detail::ExactAccumulator&m){
    if(detail::differing_limb_end(p,m)==0)return 0;
    return std::nextafter(std::abs(detail::round_exact_difference(p,m)),std::numeric_limits<double>::infinity());
}
struct Neighbor{std::size_t id;double weight;};
struct Component {
    std::vector<std::size_t> members;
    double augmentation{};
    std::optional<double> gap;
};
class Graph {
public:
    std::vector<WeightedGraphEdge> edges;
    std::vector<std::vector<Neighbor>> neighbors;
    std::vector<std::size_t> labels;
    std::vector<Component> components;
    std::vector<double> diagonal;
    mutable std::vector<W> action_work;
    Graph(std::size_t n,std::span<const WeightedGraphEdge> es):edges(es.begin(),es.end()),
        neighbors(n),labels(n,n),diagonal(n),action_work(n){
        if(!n)throw std::invalid_argument("Graph Laplacian requires nonzero vertex count.");
        for(auto& e:edges){
            if(e.first>=n||e.second>=n||e.first==e.second||!std::isfinite(e.weight)||!(e.weight>0))
                throw std::invalid_argument("Graph Laplacian requires valid distinct endpoints and positive finite weights.");
            if(e.second<e.first)std::swap(e.first,e.second);
        }
        std::sort(edges.begin(),edges.end(),[](auto a,auto b){return std::pair{a.first,a.second}<std::pair{b.first,b.second};});
        std::vector<W> degree(n);
        for(std::size_t i=0;i<edges.size();++i){
            auto e=edges[i];
            if(i&&e.first==edges[i-1].first&&e.second==edges[i-1].second)
                throw std::invalid_argument("Duplicate undirected graph edge.");
            neighbors[e.first].push_back({e.second,e.weight});neighbors[e.second].push_back({e.first,e.weight});
            degree[e.first]+=e.weight;degree[e.second]+=e.weight;
        }
        std::vector<std::size_t> parent(n,n),subtree(n,1);std::vector<double> parent_weight(n);
        for(std::size_t root=0;root<n;++root)if(labels[root]==n){
            const auto label=components.size();Component c;labels[root]=label;c.members.push_back(root);
            W max_degree=degree[root];
            for(std::size_t i=0;i<c.members.size();++i){
                auto v=c.members[i];max_degree=std::max(max_degree,degree[v]);
                for(auto e:neighbors[v])if(labels[e.id]==n){
                    labels[e.id]=label;parent[e.id]=v;parent_weight[e.id]=e.weight;c.members.push_back(e.id);
                }
            }
            const auto count=c.members.size();
            c.augmentation=count==1?1.:narrow(max_degree);
            if(!(c.augmentation>0))throw std::overflow_error("Graph augmentation not representable.");
            if(count>1){
                // Sum of pairwise tree resistances = Σ s*(n-s)/w.
                // For a zero-mean vector, ||x||²=(1/n)*sum_{i<j}(xi-xj)²,
                // and path Cauchy-Schwarz bounds each by R_ij*x^T L x.
                W resistance_sum=0;
                for(std::size_t i=count;i-->1;){
                    const auto v=c.members[i],s=subtree[v];
                    subtree[parent[v]]+=s;
                    const W term=up(up(static_cast<W>(s)*static_cast<W>(count-s))/parent_weight[v]);
                    resistance_sum=up(resistance_sum+term);
                }
                if(std::isfinite(resistance_sum)&&resistance_sum>0){
                    const double floor=lower_double(down(static_cast<W>(count)/resistance_sum));
                    if(floor>0)c.gap=floor;
                }
            }
            for(auto v:c.members){
                diagonal[v]=narrow(degree[v]+static_cast<W>(c.augmentation)/count);
                if(!(diagonal[v]>0))throw std::overflow_error("Graph augmented Jacobi diagonal not representable.");
            }
            components.push_back(std::move(c));
        }
    }
    void verify_load(std::span<const double>b)const{
        for(const auto& c:components){
            detail::ExactAccumulator p{},m{};
            for(auto i:c.members)detail::add_exact_product(p,m,b[i],1);
            if(detail::differing_limb_end(p,m)!=0)
                throw std::invalid_argument("Graph Laplacian RHS must have exactly zero sum on every component.");
        }
    }
    void apply(std::span<const double>x,std::span<double>y)const{
        std::fill(action_work.begin(),action_work.end(),0);
        for(const auto& e:edges){
            const W d=static_cast<W>(e.weight)*(static_cast<W>(x[e.first])-x[e.second]);
            action_work[e.first]+=d;action_work[e.second]-=d;
        }
        for(const auto& c:components){
            W sum=0;for(auto i:c.members)sum+=x[i];
            const W add=static_cast<W>(c.augmentation)*(sum/c.members.size());
            for(auto i:c.members)y[i]=narrow(action_work[i]+add);
        }
    }
    void center(std::vector<double>& x)const{
        for(const auto& c:components){
            W sum=0;for(auto i:c.members)sum+=x[i];
            const W mean=sum/c.members.size();
            for(auto i:c.members)x[i]=narrow(static_cast<W>(x[i])-mean);
        }
    }
    std::vector<double> audit(std::span<const double>b,std::span<const double>x,
                              std::vector<GraphLaplacianComponentAudit>& output)const{
        std::vector<double> r(x.size());output.reserve(components.size());
        for(const auto& c:components){
            GraphLaplacianComponentAudit a;a.nodes=c.members.size();a.spectral_gap_lower=c.gap;
            detail::ExactAccumulator mp{},mm{};W l1=0;
            for(auto i:c.members){
                detail::add_exact_product(mp,mm,x[i],1);
                detail::ExactAccumulator p{},m{};
                detail::add_exact_product(p,m,b[i],1);
                for(auto e:neighbors[i]){
                    detail::add_exact_product(p,m,-e.weight,x[i]);
                    detail::add_exact_product(p,m,e.weight,x[e.id]);
                }
                r[i]=detail::round_exact_difference(p,m);
                if(!std::isfinite(r[i]))throw std::overflow_error("Exact graph residual exceeds finite binary64.");
                const W abs_bound=exact_abs_upper(p,m);
                if(abs_bound>0)l1=up(l1+abs_bound);
            }
            const auto sum_bound=exact_abs_upper(mp,mm);
            const W mean_bound=sum_bound==0?0:up(sum_bound/c.members.size());
            a.mean_absolute_upper=upper_double(mean_bound);a.exact_residual_l1_upper=upper_double(l1);
            // ||P_null x||₂ <= sqrt(n)*|mean| <= n*|mean|. The latter
            // conservative bound avoids relying on sqrt rounding.
            W gauge=sum_bound; // n*mean = |sum x|, bounds its constant projection norm
            if(c.members.size()==1){
                const auto v=upper_double(gauge);if(std::isfinite(v))a.solution_l2_error_upper=v;
            }else if(c.gap){
                const W center_bound=l1==0?0:up(l1/static_cast<W>(*c.gap));
                const auto v=upper_double(center_bound==0&&gauge==0?0:up(center_bound+gauge));
                if(std::isfinite(v))a.solution_l2_error_upper=v;
            }
            output.push_back(a);
        }
        return r;
    }
};
}
CompatibleGraphLaplacianResult solve_compatible_graph_laplacian(
    std::size_t nodes,std::span<const WeightedGraphEdge> edges,std::span<const double> rhs,const SolverOptions&o){
    if(std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Graph Laplacian exact compatibility requires nearest rounding.");
    if(rhs.size()!=nodes||!std::all_of(rhs.begin(),rhs.end(),[](double v){return std::isfinite(v);})||
       (o.preconditioner!=PreconditionerType::None&&o.preconditioner!=PreconditionerType::Jacobi))
        throw std::invalid_argument("Graph Laplacian requires matching finite RHS and None/Jacobi CG.");
    Graph graph(nodes,edges);graph.verify_load(rhs);
    detail::CgOperatorAction action{nodes,&graph,[](const void* ctx,std::span<const double>x,std::span<double>y){
        static_cast<const Graph*>(ctx)->apply(x,y);
    },graph.diagonal};
    CompatibleGraphLaplacianResult result;
    result.augmented_solver=detail::solve_cg_with_operator_action(action,rhs,o);
    result.values=result.augmented_solver.solution;graph.center(result.values);
    result.component_labels=graph.labels;auto residual=graph.audit(rhs,result.values,result.components);
    result.original_exact_residual_norm=detail::euclidean_norm(residual);
    result.original_residual_target=std::max(o.absolute_tolerance,o.relative_tolerance*detail::euclidean_norm(rhs));
    result.original_residual_pass=std::isfinite(result.original_exact_residual_norm)&&
        result.original_exact_residual_norm<=result.original_residual_target;
    result.converged=result.augmented_solver.converged&&result.original_residual_pass;
    return result;
}
}
