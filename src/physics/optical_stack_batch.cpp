#include "toxal/physics/optical_stack_batch.hpp"
#include <algorithm>
#include <atomic>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>

namespace toxal::optics {
namespace {
std::string failure_message(std::size_t index,const std::exception_ptr& failure){
    std::string message="optical stack batch case "+std::to_string(index)+" failed";
    if(failure){
        try{std::rethrow_exception(failure);}
        catch(const std::exception& e){message+=": ";message+=e.what();}
        catch(...){message+=": unknown exception";}
    }
    return message;
}
StackResult solve_one(const OpticalStackCase& request){
    return std::visit([](const auto& c)->StackResult{
        using Case=std::decay_t<decltype(c)>;
        if constexpr(std::is_same_v<Case,NormalIncidenceStackCase>)
            return normal_incidence_stack(c.wavelength_m,c.incident_index,c.exit_index,c.layers);
        else
            return oblique_incidence_stack(c.wavelength_m,c.incident_index,c.exit_index,
                c.angle_rad,c.polarization,c.layers);
    },request);
}
}

OpticalStackBatchError::OpticalStackBatchError(std::size_t index,std::exception_ptr original)
    :std::runtime_error(failure_message(index,original)),index_(index),cause_(std::move(original)){}

OpticalStackBatchResult solve_optical_stack_batch(
    std::span<const OpticalStackCase> cases,const OpticalStackBatchOptions& options){
    constexpr std::size_t maximum_cases=1048576,maximum_workers=32,auto_workers=8,maximum_chunk=1024;
    if(options.workers>maximum_workers||options.chunk_size==0||options.chunk_size>maximum_chunk)
        throw std::invalid_argument("invalid optical batch worker or chunk limit");
    if(cases.size()>maximum_cases)throw std::length_error("optical batch case limit exceeded");
    OpticalStackBatchResult result;
    if(cases.empty())return result;
    const std::size_t chunks=(cases.size()+options.chunk_size-1)/options.chunk_size;
    const std::size_t reported=std::max<std::size_t>(1,std::thread::hardware_concurrency());
    const std::size_t requested=options.workers?options.workers:auto_workers;
    result.workers_used=std::min({requested,reported,chunks});
    result.results.resize(cases.size());
    std::vector<std::exception_ptr> failures(cases.size());
    std::atomic<std::size_t> next{0};
    // Atomic reservation only controls work ownership. All numerical calls
    // use the existing scalar native solver with no shared mutable case state.
    // Distinct vector elements are assigned by distinct workers; results and
    // exception diagnostics are read only after all lanes have joined.
    const auto worker=[&]{
        for(;;){
            const std::size_t begin=next.fetch_add(options.chunk_size,std::memory_order_relaxed);
            if(begin>=cases.size())return;
            const std::size_t end=std::min(begin+options.chunk_size,cases.size());
            for(std::size_t i=begin;i<end;++i){
                try{result.results[i]=solve_one(cases[i]);}
                catch(...){failures[i]=std::current_exception();}
            }
        }
    };
    {
        // RAII jthreads join even if creating a later lane fails, avoiding
        // partially joined worker lifetimes. Caller executes one worker.
        std::vector<std::jthread> threads;
        threads.reserve(result.workers_used-1);
        for(std::size_t j=1;j<result.workers_used;++j)threads.emplace_back(worker);
        worker();
    }
    for(std::size_t i=0;i<failures.size();++i)
        if(failures[i])throw OpticalStackBatchError(i,failures[i]);
    return result;
}

} // namespace toxal::optics
