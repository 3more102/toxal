#pragma once
#include "toxal/physics/optics.hpp"
#include <cstddef>
#include <exception>
#include <span>
#include <stdexcept>
#include <variant>
#include <vector>

namespace toxal::optics {

// Each case owns its dielectric layer sequence; batch callers must keep the
// request span immutable for the duration of the synchronous call.
struct NormalIncidenceStackCase {
    double wavelength_m{};
    double incident_index{};
    double exit_index{};
    std::vector<Layer> layers;
};
struct ObliqueIncidenceStackCase {
    double wavelength_m{};
    double incident_index{};
    double exit_index{};
    double angle_rad{};
    Polarization polarization{Polarization::te};
    std::vector<Layer> layers;
};
using OpticalStackCase = std::variant<NormalIncidenceStackCase,ObliqueIncidenceStackCase>;
struct OpticalStackBatchOptions {
    std::size_t workers{0}; // 0 auto (max 8); explicit 1..32
    std::size_t chunk_size{8}; // bounded 1..1024, contiguous requests per work item
};
struct OpticalStackBatchResult {
    std::vector<StackResult> results; // exactly input order
    std::size_t workers_used{}; // launched worker lanes including caller; 0 if empty
};
// Whole-batch failure, deterministic lowest-index failed request.
// cause() preserves the original exception for inspection/rethrow.
class OpticalStackBatchError : public std::runtime_error {
public:
    OpticalStackBatchError(std::size_t index,std::exception_ptr original);
    [[nodiscard]] std::size_t case_index() const noexcept { return index_; }
    [[nodiscard]] std::exception_ptr cause() const noexcept { return cause_; }
private:
    std::size_t index_;
    std::exception_ptr cause_;
};

// Independent native optical solves, CPU threads only. Worker lanes are
// bounded by explicit/automatic limit, reported hardware concurrency
// and number of work chunks. One worker runs serially. No partial result
// on failure; every native per-case exception is captured before joining
// all workers and reporting the first failure in input order.
// At most 1,048,576 input cases; caller owns layer storage.
[[nodiscard]] OpticalStackBatchResult solve_optical_stack_batch(
    std::span<const OpticalStackCase> cases,
    const OpticalStackBatchOptions& options = {});

} // namespace toxal::optics
