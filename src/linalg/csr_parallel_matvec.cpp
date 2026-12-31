#include "toxal/linalg/csr_matrix.hpp"

#include <algorithm>
#include <cfenv>
#include <exception>
#include <limits>
#include <stdexcept>
#include <thread>
#include <vector>

namespace toxal::linalg {

CsrParallelMatvecResult CsrMatrix::multiply_parallel(
    const std::span<const double> vector,
    const std::size_t requested_workers
) const {
    constexpr std::size_t max_workers = 32;
    constexpr std::size_t minimum_work_per_worker = 4096;
    if (requested_workers == 0 || requested_workers > max_workers) {
        throw std::invalid_argument("CSR parallel worker count must be in [1, 32].");
    }
    if (vector.size() != columns_) {
        throw std::invalid_argument("CSR matrix-vector dimension mismatch.");
    }

    CsrParallelMatvecResult out;
    out.values.resize(rows_);
    out.row_boundaries.push_back(0);
    if (rows_ == 0) return out;

    // Count one unit per row, even an empty row, and one per coefficient.
    // Fall back safely if their sum is not representable.
    const auto nnz = values_.size();
    const bool representable = rows_ <= std::numeric_limits<std::size_t>::max() - nnz;
    const auto work = representable ? rows_ + nnz : 0U;
    const auto useful = std::max(std::size_t{1}, work / minimum_work_per_worker);
    const auto workers = std::min({requested_workers, rows_, useful});
    // A nondefault rounding environment is intentionally handled on the
    // caller instead of assuming that child threads inherit it portably.
    if (workers == 1 || std::fegetround() != FE_TONEAREST) {
        out.row_boundaries.push_back(rows_);
        multiply_rows_unchecked(0, vector, out.values);
        return out;
    }

    // Partition only at row boundaries. The cumulative work key is strictly
    // increasing, even across empty rows. Binary search needs no per-row
    // staging array; clamp to reserve at least one row per remaining worker.
    out.row_boundaries.reserve(workers + 1);
    for (std::size_t part = 1; part < workers; ++part) {
        const auto target = (work / workers) * part + std::min(part, work % workers);
        auto lo = out.row_boundaries.back() + 1;
        auto hi = rows_ - (workers - part);
        while (lo < hi) {
            const auto mid = lo + (hi - lo) / 2;
            if (row_offsets_[mid] + mid < target) lo = mid + 1;
            else hi = mid;
        }
        out.row_boundaries.push_back(lo);
    }
    out.row_boundaries.push_back(rows_);

    // jthread destructors join outstanding workers even if creation throws.
    // One error slot per partition: separate writes and no racy exception
    // propagation; replay the first error in increasing row order.
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::jthread> threads;
    threads.reserve(workers - 1);
    const auto run = [&](std::size_t part) {
        try {
            if (std::fegetround() != FE_TONEAREST &&
                std::fesetround(FE_TONEAREST) != 0) {
                throw std::runtime_error("CSR parallel worker could not set nearest rounding.");
            }
            const auto first = out.row_boundaries[part];
            const auto count = out.row_boundaries[part + 1] - first;
            multiply_rows_unchecked(first, vector, std::span(out.values).subspan(first, count));
        } catch (...) {
            errors[part] = std::current_exception();
        }
    };
    for (std::size_t part = 1; part < workers; ++part) {
        threads.emplace_back(run, part);
    }
    run(0);
    for (auto& worker : threads) worker.join();
    for (const auto& error : errors) {
        if (error) std::rethrow_exception(error);
    }
    return out;
}

} // namespace toxal::linalg
