#pragma once

#include "toxal/fem/transient_heat_3d.hpp"
#include "../linalg/shared_matrix_cg_cache.hpp"
#include "element_jacobian_sequence.hpp"
#include "toxal/linalg/csr_matrix.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fem::detail {

struct PreparedTransientHeat3D {
    const TetrahedralMesh3D* mesh{};
    ScalarField3DTime time_dependent_source;
    bool cubic_source_quadrature{};
    bool cubic_capacity_quadrature{};
    ScalarField3DTime time_dependent_diffusivity;
    SymmetricTensorField3DTime time_dependent_diffusivity_tensor;
    ScalarField3DTime time_dependent_volumetric_capacity;
    ElementJacobianSequence element_jacobians;
    std::vector<bool> constrained;
    struct PrescribedCallback {
        std::size_t node;
        ScalarField3DTime value;
    };
    // Node-ordered; multiple callbacks for a node retain insertion order.
    std::vector<PrescribedCallback> time_dependent_prescribed;
    struct TimeDependentNeumannFace {
        BoundaryFace3D face{};
        ScalarField3DTime outward_flux;
        double area_scale{};
    };
    std::vector<TimeDependentNeumannFace> time_dependent_neumann_faces;
    struct TimeDependentRobinFace {
        BoundaryFace3D face{};
        ScalarField3DTime transfer_coefficient;
        ScalarField3DTime ambient_value;
        double area_scale{};
    };
    std::vector<TimeDependentRobinFace> time_dependent_robin_faces;
    // Assembly seals these matrices before any transient or adaptive cache
    // sees them. The cache may share this ownership, never a mutable alias.
    std::shared_ptr<const linalg::CsrMatrix> mass;
    std::shared_ptr<const linalg::CsrMatrix> stiffness;
    std::shared_ptr<const linalg::CsrMatrix> robin;
    long double volume_load_total{};
    long double neumann_load_total{};
    long double ambient_load_total{};
    std::vector<double> total_load; // Empty when all static load kinds are absent.
    std::vector<double> capacity_weights;
    std::vector<std::optional<double>> prescribed;
    std::vector<double> initial_state;
};

struct TransientHeat3DStepOperators {
    linalg::CsrMatrix reactions;
    // Two separately added films still use the canonical materialized RHS.
    std::optional<linalg::CsrMatrix> rhs_with_film;
    bool stream_previous_film{};
    std::shared_ptr<const linalg::CsrMatrix> system;
    std::vector<linalg::Triplet> boundary_couplings;
};

// Own immutable endpoint values rather than borrowing from a
// work-in-progress step. Internally sealed dynamic matrices can share that
// ownership; ordinary borrowed or mutable matrices are copied before caching.
// Absent remains distinct from a present but empty CSR operator.
class CsrEndpointSnapshot {
public:
    using Matrix = linalg::CsrMatrix;
    using Owner = std::shared_ptr<const Matrix>;

    struct Endpoint {
        const Matrix* value{};
        Owner immutable_owner{};
    };

    // If this key owns two different endpoints, a previous-side mismatch
    // proves the complete cache cannot hit, even before assembling the next.
    [[nodiscard]] bool has_distinct_pair() const noexcept { return previous_ && next_; }

    [[nodiscard]] bool matches_previous(const Matrix* value) const {
        return equal(previous_.get(), value);
    }

    [[nodiscard]] bool matches(const Matrix* previous, const Matrix* next) const {
        if (!matches_previous(previous)) return false;
        if (next_reuses_previous_ && previous == next) return true;
        return equal(next_matrix(), next);
    }

    [[nodiscard]] const Matrix* next_matrix() const noexcept {
        return next_reuses_previous_ ? previous_.get() : next_.get();
    }

    void remember(const Matrix* previous, const Matrix* next) {
        remember(Endpoint{previous, {}}, Endpoint{next, {}});
    }

    void remember(Endpoint previous, Endpoint next) {
        validate(previous);
        validate(next);
        const bool repeated = previous.value && next.value && equal(previous.value, next.value);
        CsrEndpointSnapshot replacement;
        replacement.previous_ = hold(std::move(previous));
        if (!repeated) replacement.next_ = hold(std::move(next));
        replacement.next_reuses_previous_ = repeated;
        *this = std::move(replacement);
    }

    [[nodiscard]] std::size_t stored_matrices() const noexcept {
        return static_cast<std::size_t>(static_cast<bool>(previous_)) +
            static_cast<std::size_t>(static_cast<bool>(next_));
    }

private:
    static void validate(const Endpoint& endpoint) {
        if (endpoint.immutable_owner && endpoint.immutable_owner.get() != endpoint.value) {
            throw std::invalid_argument("Transient 3D matrix owner does not match its endpoint.");
        }
    }

    static Owner hold(Endpoint endpoint) {
        if (endpoint.immutable_owner) return std::move(endpoint.immutable_owner);
        return endpoint.value ? std::make_shared<const Matrix>(*endpoint.value) : Owner{};
    }

    [[nodiscard]] static bool equal(const Matrix* a, const Matrix* b) {
        return a == b || (a && b && a->exactly_equal(*b));
    }

    Owner previous_;
    Owner next_;
    bool next_reuses_previous_ = false;
};

// One cache is used for full-step trials and another for half-step trials.
// Each slot keeps the most recently prepared dt-dependent/time-level matrix
// and its exact-matrix IC(0) cache. A changed dt or Robin transfer matrix
// rebuilds operators; CachedCG decides whether a new factor is required.
struct TransientHeat3DStepCache {
    std::optional<TransientHeat3DStepOperators> operators;
    double time_step{};
    TransientHeat3DScheme scheme{TransientHeat3DScheme::BackwardEuler};
    linalg::detail::SharedMatrixCgCache cached_cg;
    // Dynamic Robin matrices are part of the time-level operators. Exact
    // equality lets ambient-only changes reuse both operators and IC(0).
    CsrEndpointSnapshot time_dependent_robin;
    CsrEndpointSnapshot material_mass;
    CsrEndpointSnapshot material_stiffness;
    std::size_t operator_builds{};

    void discard_operator_slot() {
        operators.reset();
        material_mass = {};
        material_stiffness = {};
        time_dependent_robin = {};
        // The independent IC(0) cache may still serve the identical solved CSR.
    }
};

// Internal alternative for a frozen constitutive field on each P1 element.
// Receives the element index and strictly interior barycentric coordinates;
// evaluated only during preparation and never stored in the prepared state.
using SampledCapacity3D=std::function<double(std::size_t,const std::array<long double,4>&)>;
using AffineCapacity3D=std::function<std::optional<std::array<double,4>>(std::size_t)>;

struct TransientHeatPreparationTimings3D {
    double total_seconds{};
    double volume_loop_seconds{};
    double sampled_capacity_seconds{};
    double csr_finalization_seconds{};
    std::size_t affine_capacity_cells{};
    std::size_t interior_capacity_cells{};
};

[[nodiscard]] PreparedTransientHeat3D prepare_transient_heat_3d(
    const TransientHeat3DProblem& problem,
    double start_time,
    const SampledCapacity3D& sampled_capacity = {},
    TransientHeatPreparationTimings3D* timings = nullptr,
    const AffineCapacity3D& affine_capacity = {}
);

[[nodiscard]] TransientHeat3DResult solve_frozen_transient_heat_3d(
    const TransientHeat3DProblem& problem, const TransientHeat3DOptions& options,
    const SampledCapacity3D& sampled_capacity, const std::optional<double>& balance_limit,
    TransientHeatPreparationTimings3D* timings = nullptr,
    const AffineCapacity3D& affine_capacity = {}
);

[[nodiscard]] TransientHeat3DResult solve_prepared_transient_heat_3d(
    const PreparedTransientHeat3D& prepared,
    const TransientHeat3DOptions& options,
    std::vector<double> initial_state,
    TransientHeat3DStepCache& cache
);

} // namespace toxal::fem::detail
