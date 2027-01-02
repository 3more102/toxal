#pragma once

#include "toxal/fvm/heat_boundary_kind.hpp"

#include "../linalg/csr_exact_dot.hpp"

#include <cmath>
#include <stdexcept>

namespace toxal::fvm::detail {

inline double checked(long double value) {
    const auto out=static_cast<double>(value);
    if (!std::isfinite(out) || (value!=0.0L && out==0.0))
        throw std::overflow_error("Finite-volume heat value is outside binary64 range.");
    return out;
}

inline bool positive(double value) { return std::isfinite(value) && value>0; }

struct BoundaryFace {
    double conductance{};
    double reference{};  // prescribed temperature or outward heat
    [[nodiscard]] long double source_term() const {
        return conductance>0 ? static_cast<long double>(conductance)*reference : -reference;
    }
    [[nodiscard]] long double outward(double cell_temperature) const {
        return conductance>0 ? conductance*(static_cast<long double>(cell_temperature)-reference) : reference;
    }
};

// Exact signed sum of represented binary64 loads/products. Round once
// after cancellation; a nonzero result outside binary64 is withheld.
struct SteadyBalanceSum {
    linalg::detail::ExactAccumulator plus{}, minus{};
    void add(double value, double multiplier=1.0) {
        linalg::detail::add_exact_product(plus,minus,value,multiplier);
    }
    void add_source(const BoundaryFace& face) {
        if (face.conductance>0) add(face.conductance,face.reference);
        else add(-face.reference);
    }
    [[nodiscard]] double value() const {
        namespace exact=linalg::detail;
        const auto out=exact::round_exact_difference(plus,minus);
        if (!std::isfinite(out) || (out==0 && exact::differing_limb_end(plus,minus)!=0))
            throw std::overflow_error("Finite-volume steady signed sum outside binary64 range.");
        return out;
    }
};

inline BoundaryFace make_boundary_face(HeatBoundaryKind kind,double value,double film,
                                       double area,double distance,double conductivity) {
    if (!std::isfinite(value))
        throw std::invalid_argument("Nonfinite finite-volume boundary value.");
    if (kind==HeatBoundaryKind::OutwardFlux)
        return {0,checked(static_cast<long double>(area)*value)};
    auto resistance=static_cast<long double>(distance)/conductivity;
    if (kind==HeatBoundaryKind::Convection)
        resistance+=1.0L/film;
    const auto conductance=checked(area/resistance);
    if (!positive(conductance))
        throw std::overflow_error("Finite-volume boundary conductance underflow.");
    return {conductance,value};
}

inline double internal_conductance(double a,double b,double left_half,double right_half,double area) {
    const auto g=checked(area/(static_cast<long double>(left_half)/a+
                               static_cast<long double>(right_half)/b));
    if (!positive(g)) throw std::overflow_error("Finite-volume internal conductance underflow.");
    return g;
}

inline double internal_conductance(double a,double b,double half,double area) {
    return internal_conductance(a,b,half,half,area);
}

} // namespace toxal::fvm::detail
