#include "toxal/linalg/additive_schwarz.hpp"
#include "cg_preconditioner.hpp"

#include <algorithm>
#include <cmath>
#include <cfenv>
#include <condition_variable>
#include <mutex>
#include <exception>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <utility>

namespace toxal::linalg {
namespace {
double checked(long double x) {
    if(!std::isfinite(x)||std::abs(x)>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("Schwarz factor/action exceeds finite binary64 range.");
    return static_cast<double>(x);
}
std::size_t packed(std::size_t i,std::size_t j){return i*(i+1)/2+j;}
struct Block {
    std::vector<std::size_t> ids;
    std::vector<double> factor,work;
    void build(const CsrMatrix& a) {
        const auto n=ids.size();factor.resize(n*(n+1)/2);work.resize(n);
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<=i;++j){
            long double x=a.at(ids[i],ids[j]);
            for(std::size_t k=0;k<j;++k)x-=static_cast<long double>(factor[packed(i,k)])*factor[packed(j,k)];
            if(i==j){
                if(!(x>0)||!std::isfinite(x))
                    throw std::invalid_argument("Schwarz local Cholesky requires SPD principal blocks.");
                const double root=checked(std::sqrt(x));
                if(root==0)throw std::overflow_error("Schwarz local pivot underflow.");
                factor[packed(i,j)]=root;
            }else factor[packed(i,j)]=checked(x/factor[packed(j,j)]);
        }
    }
    void solve(std::span<const double> b) {
        const auto n=ids.size();
        for(std::size_t i=0;i<n;++i){
            long double x=b[ids[i]];
            for(std::size_t j=0;j<i;++j)x-=static_cast<long double>(factor[packed(i,j)])*work[j];
            work[i]=checked(x/factor[packed(i,i)]);
        }
        for(std::size_t i=n;i-->0;){
            long double x=work[i];
            for(std::size_t j=i+1;j<n;++j)x-=static_cast<long double>(factor[packed(j,i)])*work[j];
            work[i]=checked(x/factor[packed(i,i)]);
        }
    }
};
class Schwarz {
public:
    Schwarz(const CsrMatrix& a,std::span<const std::size_t> labels,const AdditiveSchwarzOptions& o) {
        const auto n=a.rows();
        if(n==0||a.columns()!=n||labels.size()!=n||
           o.overlap_hops>2||o.maximum_subdomain_dofs<1||o.maximum_subdomain_dofs>512||
           o.workers<1||o.workers>32)
            throw std::invalid_argument("Schwarz requires square nonempty matrix, complete partition and bounded options.");
        const auto highest=*std::max_element(labels.begin(),labels.end());
        if(highest>=n)throw std::invalid_argument("Schwarz partition label outside contiguous range.");
        blocks.resize(highest+1);
        for(std::size_t i=0;i<n;++i)blocks[labels[i]].ids.push_back(i);
        for(const auto& b:blocks) {
            if(b.ids.empty()||b.ids.size()>o.maximum_subdomain_dofs)
                throw std::invalid_argument("Schwarz partition has empty or oversized core.");
            diagnostics.core_sizes.push_back(b.ids.size());
        }
        std::vector<std::size_t> offsets(n+1),adj;
        adj.reserve(a.non_zeros());
        a.for_each_nonzero([&](std::size_t i,std::size_t j,double v){
            if(!std::isfinite(v)||v!=a.at(j,i))
                throw std::invalid_argument("Schwarz requires exactly symmetric finite coefficients.");
            if(i!=j&&v!=0){adj.push_back(j);++offsets[i+1];}
        });
        std::partial_sum(offsets.begin(),offsets.end(),offsets.begin());
        std::vector<std::size_t> stamp(n,std::numeric_limits<std::size_t>::max());
        for(std::size_t s=0;s<blocks.size();++s){
            auto& b=blocks[s];for(auto i:b.ids)stamp[i]=s;
            std::size_t begin=0,end=b.ids.size();
            for(std::size_t hop=0;hop<o.overlap_hops;++hop){
                for(std::size_t k=begin;k<end;++k){
                    auto i=b.ids[k];for(auto p=offsets[i];p<offsets[i+1];++p){
                        auto j=adj[p];if(stamp[j]==s)continue;
                        stamp[j]=s;
                        if(b.ids.size()==o.maximum_subdomain_dofs)
                            throw std::invalid_argument("Schwarz expanded subdomain exceeds configured bound.");
                        b.ids.push_back(j);
                    }
                }
                begin=end;end=b.ids.size();
            }
            std::sort(b.ids.begin(),b.ids.end());
            diagnostics.expanded_sizes.push_back(b.ids.size());
            const auto entries=b.ids.size()*(b.ids.size()+1)/2;
            if(entries>std::numeric_limits<std::size_t>::max()-diagnostics.local_factor_entries)
                throw std::overflow_error("Schwarz local factor count overflow.");
            diagnostics.local_factor_entries+=entries;
        }
        // Rounding environment remains caller-owned, and non-nearest calls
        // use one worker rather than relying on implementation inheritance.
        diagnostics.workers_used=std::fegetround()==FE_TONEAREST?std::min(o.workers,blocks.size()):1;
        errors.resize(diagnostics.workers_used);
        // Release topology scratch before starting dense local factor builds.
        std::vector<std::size_t>{}.swap(offsets);
        std::vector<std::size_t>{}.swap(adj);
        std::vector<std::size_t>{}.swap(stamp);
        try {
            if(diagnostics.workers_used>1){
                threads.reserve(diagnostics.workers_used-1);
                for(std::size_t i=1;i<diagnostics.workers_used;++i)
                    threads.emplace_back([this,i]{worker_loop(i);});
            }
            // Factor the disjoint blocks in parallel, each writing only to
            // its own storage. Reuse the same worker team for every inverse.
            dispatch(&a,{});
        }catch(...){shutdown();throw;}
    }
    ~Schwarz(){shutdown();}
    Schwarz(const Schwarz&)=delete;
    Schwarz& operator=(const Schwarz&)=delete;
    AdditiveSchwarzDiagnostics diagnostics;
    void apply(std::span<const double> rhs,std::span<double> output) {
        ++diagnostics.inverse_applications;
        dispatch(nullptr,rhs);
        // Sum in fixed ascending block order, then ascending global DOF
        // order within block. Bitwise serial/parallel determinism; no races.
        std::fill(output.begin(),output.end(),0.);
        for(const auto& b:blocks)for(std::size_t i=0;i<b.ids.size();++i)
            output[b.ids[i]]=checked(static_cast<long double>(output[b.ids[i]])+b.work[i]);
    }
private:
    void run(std::size_t worker,const CsrMatrix* matrix,std::span<const double> rhs) noexcept {
        try {
            const auto nw=diagnostics.workers_used;
            if(nw>1&&std::fegetround()!=FE_TONEAREST&&std::fesetround(FE_TONEAREST)!=0)
                throw std::runtime_error("Schwarz worker cannot establish nearest rounding.");
            const auto begin=worker*(blocks.size()/nw)+std::min(worker,blocks.size()%nw);
            const auto count=blocks.size()/nw+(worker<blocks.size()%nw?1:0);
            for(auto i=begin;i<begin+count;++i){
                if(matrix)blocks[i].build(*matrix);
                else blocks[i].solve(rhs);
            }
        }catch(...){errors[worker]=std::current_exception();}
    }
    void worker_loop(std::size_t worker) {
        std::size_t seen=0;
        for(;;) {
            const CsrMatrix* matrix;
            std::span<const double> rhs;
            {
                std::unique_lock lock(mutex);
                ready.wait(lock,[&]{return stopping||generation!=seen;});
                if(stopping)return;
                seen=generation;matrix=task_matrix;rhs=task_rhs;
            }
            run(worker,matrix,rhs);
            {
                std::lock_guard lock(mutex);
                ++finished;
            }
            complete.notify_one();
        }
    }
    void dispatch(const CsrMatrix* matrix,std::span<const double> rhs) {
        std::fill(errors.begin(),errors.end(),nullptr);
        if(diagnostics.workers_used==1)run(0,matrix,rhs);
        else{
            {
                std::lock_guard lock(mutex);
                task_matrix=matrix;task_rhs=rhs;finished=0;++generation;
            }
            ready.notify_all();run(0,matrix,rhs);
            {
                std::unique_lock lock(mutex);
                complete.wait(lock,[&]{return finished==threads.size();});
            }
        }
        // All local tasks finish before the caller sees errors or gathers.
        for(const auto& e:errors)if(e)std::rethrow_exception(e);
    }
    void shutdown() noexcept {
        {
            std::lock_guard lock(mutex);
            stopping=true;
        }
        ready.notify_all();
        // jthread joins even after a partial launch or factor failure.
        threads.clear();
    }
    std::vector<Block> blocks;
    std::vector<std::exception_ptr> errors;
    std::mutex mutex;
    std::condition_variable ready,complete;
    const CsrMatrix* task_matrix{};
    std::span<const double> task_rhs{};
    std::size_t generation{},finished{};
    bool stopping{};
    std::vector<std::jthread> threads;
};
} // namespace

AdditiveSchwarzResult solve_additive_schwarz_cg(const CsrMatrix& matrix,std::span<const double> rhs,
    std::span<const std::size_t> partition,const SolverOptions& options,const AdditiveSchwarzOptions& schwarz,
    std::span<const double> initial_guess) {
    if(options.preconditioner!=PreconditionerType::None)
        throw std::invalid_argument("Schwarz replaces the standard CG preconditioner.");
    Schwarz h(matrix,partition,schwarz);
    AdditiveSchwarzResult result;
    result.solver=detail::solve_cg_with_inverse_action(matrix,rhs,options,
        {&h,[](void* self,std::span<const double> b,std::span<double> z){static_cast<Schwarz*>(self)->apply(b,z);}},
        initial_guess);
    result.diagnostics=std::move(h.diagnostics);return result;
}
std::vector<double> apply_additive_schwarz(const CsrMatrix& matrix,std::span<const double> rhs,
    std::span<const std::size_t> partition,const AdditiveSchwarzOptions& schwarz) {
    if(rhs.size()!=matrix.rows()||!std::all_of(rhs.begin(),rhs.end(),[](double x){return std::isfinite(x);}))
        throw std::invalid_argument("Schwarz requires finite matching RHS.");
    Schwarz h(matrix,partition,schwarz);std::vector<double> result(rhs.size());h.apply(rhs,result);return result;
}
} // namespace toxal::linalg
