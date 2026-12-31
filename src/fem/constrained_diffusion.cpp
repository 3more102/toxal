#include "constrained_diffusion.hpp"

#include "toxal/linalg/conjugate_gradient.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::fem::detail {

ConstrainedDiffusionSystem prepare_constrained_diffusion(
    std::vector<linalg::Triplet> entries, std::vector<double> rhs,
    const std::vector<std::optional<double>>& prescribed
) {
    // Compact the free/free block in the original storage as we eliminate
    // prescribed columns. This avoids a second element-sized triplet list.
    std::size_t kept = 0;
    for (const auto& entry : entries) {
        if (!std::isfinite(entry.value)) {
            throw std::overflow_error("Non-finite diffusion entry before constraint elimination.");
        }
        if (prescribed[entry.row]) {
            continue;
        }
        if (prescribed[entry.column]) {
            rhs[entry.row] -= entry.value * *prescribed[entry.column];
            if (!std::isfinite(rhs[entry.row])) {
                throw std::overflow_error("Diffusion Dirichlet RHS correction overflowed.");
            }
        } else {
            entries[kept++] = entry;
        }
    }
    entries.resize(kept);
    std::vector<double> initial(rhs.size(), 0.0);
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        if (prescribed[i]) {
            entries.push_back({i, i, 1.0});
            initial[i] = rhs[i] = *prescribed[i];
        }
    }
    auto matrix = linalg::CsrMatrix::from_triplets(rhs.size(), rhs.size(), entries);
    return {std::move(matrix), std::move(rhs), std::move(initial)};
}

linalg::SolverResult solve_constrained_diffusion(
    std::vector<linalg::Triplet> entries, std::vector<double> rhs,
    const std::vector<std::optional<double>>& prescribed, const linalg::SolverOptions& options
) {
    const auto system = prepare_constrained_diffusion(std::move(entries), std::move(rhs), prescribed);
    return linalg::solve_conjugate_gradient(system.matrix, system.rhs, options, system.initial);
}

linalg::SolverResult solve_constrained_diffusion_reduced(
    std::vector<linalg::Triplet> entries,std::vector<double> rhs,
    const std::vector<std::optional<double>>& prescribed,const linalg::SolverOptions& options
) {
    // If no elimination is possible, or the field is entirely prescribed,
    // keep the existing native path (including all CG option validation).
    std::size_t free_count=0;
    for (const auto& value:prescribed) if (!value) ++free_count;
    if (free_count==0 || free_count==rhs.size()) {
        return solve_constrained_diffusion(std::move(entries),std::move(rhs),prescribed,options);
    }
    const auto invalid=std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> free_index(rhs.size(),invalid);
    std::size_t next=0;
    for (std::size_t i=0;i<rhs.size();++i)
        if (!prescribed[i]) free_index[i]=next++;
    // Preserve original per-contribution correction/accumulation order.
    // Do not coalesce fixed columns before subtracting their loads.
    std::size_t kept=0;
    for (const auto& entry:entries) {
        if (!std::isfinite(entry.value)) {
            throw std::overflow_error("Non-finite diffusion entry before constraint elimination.");
        }
        if (prescribed[entry.row]) continue;
        if (prescribed[entry.column]) {
            rhs[entry.row]-=entry.value * *prescribed[entry.column];
            if (!std::isfinite(rhs[entry.row])) {
                throw std::overflow_error("Diffusion Dirichlet RHS correction overflowed.");
            }
        } else {
            entries[kept++]={free_index[entry.row],free_index[entry.column],entry.value};
        }
    }
    entries.resize(kept);
    const auto full_size=rhs.size();
    for (std::size_t i=0;i<full_size;++i)
        if (!prescribed[i]) rhs[free_index[i]]=rhs[i];
    rhs.resize(free_count);
    const auto matrix=linalg::CsrMatrix::from_triplets(free_count,free_count,entries);
    // Matrix owns its canonical coefficients; release the assembly storage
    // before CG allocates its preconditioner and work vectors.
    std::vector<linalg::Triplet>{}.swap(entries);
    auto result=linalg::solve_conjugate_gradient(matrix,rhs,options);
    if (result.solution.size()!=free_count) {
        throw std::runtime_error("Unexpected reduced diffusion solution dimension.");
    }
    // The original constrained matrix has zero residual on its exact
    // identity rows. The reduced residual therefore has the same meaning.
    // Lift backwards so no unread compact solution entry is overwritten.
    result.solution.resize(full_size);
    for (std::size_t i=full_size;i>0;--i) {
        const auto node=i-1U;
        result.solution[node]=prescribed[node]?*prescribed[node]:
            result.solution[free_index[node]];
    }
    return result;
}

} // namespace toxal::fem::detail
