#pragma once

#include <array>
#include <cstddef>

namespace toxal::fem::detail {

struct EnthalpyQuadraturePoint3D {
    std::array<long double,4> basis;
    long double weight;
};

// Tensor Gauss-Legendre rule on the Duffy cube-to-tetrahedron map.
template<std::size_t N>
constexpr auto make_enthalpy_quadrature_3d(const std::array<long double,N>& x,
                                          const std::array<long double,N>& w) {
    std::array<EnthalpyQuadraturePoint3D,N*N*N> out{};
    std::size_t i=0;
    for (std::size_t u=0; u<N; ++u)
        for (std::size_t v=0; v<N; ++v)
            for (std::size_t z=0; z<N; ++z) {
                const auto a=1.L-x[u], b=1.L-x[v];
                out[i++]={{a*b*(1.L-x[z]),x[u],a*x[v],a*b*x[z]},
                          w[u]*w[v]*w[z]*a*a*b};
            }
    return out;
}

// Positive quadrature with no material-law exactness guarantee.
inline constexpr auto enthalpy_quadrature_3d = make_enthalpy_quadrature_3d(
    std::array{.046910077030668003601L,.23076534494715845448L,.5L,
               .76923465505284154552L,.95308992296933199640L},
    std::array{.11846344252809454376L,.23931433524968323402L,.28444444444444444444L,
               .23931433524968323402L,.11846344252809454376L});

inline constexpr auto enthalpy_audit_gauss8_3d = make_enthalpy_quadrature_3d(
    std::array{.019855071751231884158L,.10166676129318663020L,
               .23723379504183550709L,.40828267875217509753L,
               .59171732124782490247L,.76276620495816449291L,
               .89833323870681336980L,.98014492824876811584L},
    std::array{.050614268145188129576L,.11119051722668723527L,
               .15685332293894364367L,.18134189168918099148L,
               .18134189168918099148L,.15685332293894364367L,
               .11119051722668723527L,.050614268145188129576L});

} // namespace toxal::fem::detail
