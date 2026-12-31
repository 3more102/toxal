#pragma once
#include "toxal/linalg/csr_matrix.hpp"
#include <memory>
namespace toxal::linalg {
struct PartitionedCsrMetrics {
    std::size_t partitions{},workers{},rows{},coefficients{};
    std::size_t owned_values{},ghost_values{},neighbor_pairs{};
    std::size_t max_partition_rows{},max_partition_coefficients{},max_partition_ghosts{};
    // Logical index/numeric payload and logical ghost copies per apply.
    // Not allocator RSS, MPI bytes, network or GPU measurements.
    std::size_t logical_persistent_payload_bytes{},logical_ghost_bytes_per_apply{};
};
struct PartitionedCsrProduct {
    std::vector<double> values;
    double input_output_dot{},output_l2_norm{};
};
// Native in-process owner/ghost partition of a square canonical CSR.
// Explicit contiguous row ownership, unique foreign columns per receiver,
// local input copies and persistent bounded worker threads. Row arithmetic
// uses native CSR order/policy, reductions use fixed global tiles independent
// of partition/worker assignment. Finite ordinary inputs under nearest rounding.
// No network, MPI, GPU, preconditioner, or physical-system certification.
class PartitionedCsrOperator {
public:
    PartitionedCsrOperator(const CsrMatrix&,std::span<const std::size_t> row_boundaries,
                           std::size_t requested_workers=1,std::size_t max_logical_records=10000000);
    ~PartitionedCsrOperator();
    PartitionedCsrOperator(const PartitionedCsrOperator&)=delete;
    PartitionedCsrOperator& operator=(const PartitionedCsrOperator&)=delete;
    [[nodiscard]] const PartitionedCsrMetrics& metrics()const noexcept;
    // Repeated calls refresh owner and ghost values; serialized for a single
    // instance. Input immutable for duration. Failed calls publish no result.
    [[nodiscard]] PartitionedCsrProduct apply(std::span<const double> x);
private:
    struct Impl;std::unique_ptr<Impl> impl_;
};
[[nodiscard]] std::vector<std::size_t> contiguous_partition_boundaries(std::size_t rows,std::size_t partitions);
} // namespace toxal::linalg
