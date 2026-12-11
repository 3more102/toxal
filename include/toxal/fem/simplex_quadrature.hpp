#pragma once

#include <array>
#include <cstddef>

namespace toxal::fem {

// Barycentric shape values; weights include the reference simplex measure.
template<std::size_t Vertices>
struct SimplexQuadraturePoint {
    std::array<double, Vertices> shape;
    double weight;
};

inline constexpr auto tetrahedron_degree_two_quadrature = [] {
    // Permutations of (a,b,b,b), with a=(5+3 sqrt(5))/20, b=(5-sqrt(5))/20.
    constexpr double a = 0.5854101966249685, b = 0.1381966011250105;
    constexpr double w = 1.0 / 24.0;
    return std::array<SimplexQuadraturePoint<4>, 4>{{
        {{a,b,b,b}, w}, {{b,a,b,b}, w}, {{b,b,a,b}, w}, {{b,b,b,a}, w}
    }};
}();

// Two symmetric four-point orbits, with shape (a,b,b,b) and its permutations.
// For orbit coordinate t, a=(1+3t)/4 and b=(1-t)/4. The normalized weights
// have E[t]=0, E[t^2]=1/5 and E[t^3]=1/15, giving the tetrahedron's
// exact E[lambda_i^2]=1/10 and E[lambda_i^3]=1/20. Symmetry and
// sum(lambda)=1 then give all mixed moments through degree three.
inline constexpr auto tetrahedron_degree_three_quadrature = [] {
    constexpr double sqrt205 = 14.317821063276353;
    constexpr double minus = (5.0 - sqrt205) / 30.0;
    constexpr double plus = (5.0 + sqrt205) / 30.0;
    std::array<SimplexQuadraturePoint<4>, 8> rule{};
    for (std::size_t orbit = 0; orbit < 2; ++orbit) {
        const double t = orbit == 0 ? minus : plus;
        const double fraction = orbit == 0 ? plus / (plus - minus) : -minus / (plus - minus);
        for (std::size_t vertex = 0; vertex < 4; ++vertex) {
            auto& point = rule[4 * orbit + vertex];
            point.shape.fill((1.0 - t) / 4.0);
            point.shape[vertex] = (1.0 + 3.0 * t) / 4.0;
            point.weight = fraction / 24.0;
        }
    }
    return rule;
}();

inline constexpr auto triangle_face_degree_two_quadrature = [] {
    constexpr double a = 2.0 / 3.0, b = 1.0 / 6.0, w = 1.0 / 6.0;
    return std::array<SimplexQuadraturePoint<3>, 3>{{
        {{a,b,b}, w}, {{b,a,b}, w}, {{b,b,a}, w}
    }};
}();

} // namespace toxal::fem
