#pragma once

#include "csr_exact_dot.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>

namespace toxal::linalg::detail {

// The full range/cancellation guard and exact rescue for ambiguous rows.
[[nodiscard]] inline double canonical_csr_row_dot_scaled(
    std::span<const double> values, std::span<const std::size_t> columns,
    std::span<const double> vector
) {
    constexpr double min_normal = std::numeric_limits<double>::min();
    double sum = 0.0;
    // Track the absolute dot-product scale without forming sum(|a_i*x_i),
    // which could overflow even when the exact signed result is finite.
    // This lets the fallback detect severe cancellation that leaves a
    // nonzero *normal* binary64 result, not only zero/subnormal/Inf rows.
    double absolute_scale = 0.0;
    double scaled_absolute_sum = 0.0;
    for (std::size_t index = 0; index < values.size(); ++index) {
        const double product = values[index] * vector[columns[index]];
        sum += product;

        const double magnitude = std::abs(product);
        if (std::isfinite(magnitude) && magnitude > 0.0) {
            if (magnitude > absolute_scale) {
                scaled_absolute_sum =
                    scaled_absolute_sum * (absolute_scale / magnitude) + 1.0;
                absolute_scale = magnitude;
            } else {
                scaled_absolute_sum += magnitude / absolute_scale;
            }
        }
    }

    bool cancellation_risk = false;
    const std::size_t term_count = values.size();
    if (term_count > 1U && std::isfinite(sum) && absolute_scale > 0.0) {
        const double operation_count = 2.0 * static_cast<double>(term_count);
        const double n_epsilon =
            operation_count * std::numeric_limits<double>::epsilon();
        const double gamma = n_epsilon < 0.5
            ? n_epsilon / (1.0 - n_epsilon)
            : 1.0;
        // Bound the trigger to a 1e-8 dot-product condition ratio. The
        // gamma_n term is a conservative accumulation-error indicator;
        // exact accumulation is reserved for rows where cancellation
        // makes the normal fast-path result numerically suspect.
        const double cancellation_fraction = std::min(1.0e-8, 8.0 * gamma);
        const double normalized_error_bound =
            cancellation_fraction * scaled_absolute_sum;
        cancellation_risk =
            std::abs(sum) / absolute_scale <= normalized_error_bound;
    }

    bool risky = !std::isfinite(sum) ||
        (sum != 0.0 && std::abs(sum) < min_normal) || cancellation_risk;
    if (sum == 0.0 && !values.empty()) risky = true;
    if (risky) {
        bool finite_inputs = true;
        bool has_nonzero_factors = false;
        for (std::size_t index = 0; index < values.size(); ++index) {
            const double entry = vector[columns[index]];
            finite_inputs = finite_inputs && std::isfinite(entry);
            has_nonzero_factors =
                has_nonzero_factors || (values[index] != 0.0 && entry != 0.0);
        }
        // Preserve ordinary IEEE propagation for NaN and infinity inputs.
        if (!finite_inputs || (sum == 0.0 && !has_nonzero_factors)) return sum;
        return exact_finite_row_dot(values, columns, vector);
    }
    return sum;
}

// A canonical row, from either materialized CSR or an ordered streaming merge.
[[nodiscard]] inline double canonical_csr_row_dot(
    std::span<const double> values, std::span<const std::size_t> columns,
    std::span<const double> vector
) {
    if (values.empty()) return 0.0;
    if (values.size() <= 64U) {
        double sum = 0.0, magnitude_sum = 0.0;
        for (std::size_t i = 0; i < values.size(); ++i) {
            const double product = values[i] * vector[columns[i]];
            sum += product;
            magnitude_sum += std::abs(product);
        }
        // With at most 64 nonnegative terms and this exponent headroom,
        // the rounded magnitude sum bounds the scaled check's effective
        // absolute sum within far less than a factor of two. The scaled
        // check never uses a cancellation fraction above 1e-8; use twice
        // that fraction as a conservative, division-free sufficient gate.
        // The signed accumulation order is unchanged. Ambiguous signs,
        // extreme magnitudes, zeros and nonfinite data take the old path.
        if (magnitude_sum >= 0x1p-900 && magnitude_sum <= 0x1p900 &&
            std::abs(sum) > 2e-8 * magnitude_sum) {
            return sum;
        }
    }
    return canonical_csr_row_dot_scaled(values, columns, vector);
}

} // namespace toxal::linalg::detail
