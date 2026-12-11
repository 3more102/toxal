#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <type_traits>

namespace toxal::fem::detail {

// Positive mantissa/exponent arithmetic for narrow intermediate types.
// A cutoff can be tiny enough to round to zero before the dimensional
// source and Jacobian are applied, even when the final load is normal.
template<class Real>
struct PositiveSourceScale {
    Real mantissa{};
    int exponent{};

    PositiveSourceScale() = default;
    explicit PositiveSourceScale(long double value) {
        if (value != 0.) mantissa = static_cast<Real>(std::frexp(value,&exponent));
        normalize();
    }

    bool operator==(const PositiveSourceScale&) const = default;
    friend PositiveSourceScale operator+(PositiveSourceScale a, PositiveSourceScale b) {
        if (a.mantissa==0.) return b;
        if (b.mantissa==0.) return a;
        if (a.exponent<b.exponent) std::swap(a,b);
        a.mantissa += std::ldexp(b.mantissa,b.exponent-a.exponent);
        a.normalize();
        return a;
    }
    friend PositiveSourceScale operator*(PositiveSourceScale a, PositiveSourceScale b) {
        return PositiveSourceScale(a.mantissa*b.mantissa,a.exponent+b.exponent);
    }
    friend PositiveSourceScale operator/(PositiveSourceScale a, PositiveSourceScale b) {
        return PositiveSourceScale(a.mantissa/b.mantissa,a.exponent-b.exponent);
    }
    long double restore(long double qm, long double jm, int shift) const {
        return std::ldexp((mantissa*static_cast<Real>(qm))*static_cast<Real>(jm),exponent+shift);
    }

private:
    PositiveSourceScale(Real value, int shift) : mantissa(value), exponent(shift) {
        normalize();
    }
    void normalize() {
        if (mantissa==0.) {
            exponent=0;
        } else {
            int shift=0;
            mantissa=std::frexp(mantissa,&shift);
            exponent+=shift;
        }
    }
};

// Vertices of the clipped subtetrahedra in the original P1 basis. Source
// values at intersections are exactly zero, not reconstructed by subtraction.
template<class Real>
inline std::array<double,4> integrate_positive_affine_source_impl(
    const std::array<double,4>& source, double jacobian
) {
    struct Vertex {
        std::array<Real,4> basis{};
        Real q{};
    };
    struct Cut {
        Vertex vertex;
        Real toward_inactive{};
        Real toward_active{};
    };
    std::array<std::size_t,4> active{}, inactive{};
    std::size_t n=0, m=0;
    long double scale=0.;
    for (std::size_t j=0; j<4; ++j) {
        if (source[j]>0.) {
            active[n++]=j;
            scale=std::max(scale,static_cast<long double>(source[j]));
        } else {
            inactive[m++]=j;
        }
    }
    if (n==0) return {};
    std::array<Vertex,4> v{};
    for (std::size_t j=0; j<n; ++j) {
        const auto id=active[j];
        v[j].basis[id]=Real(1.);
        v[j].q=Real(source[id])/Real(scale);
    }
    const auto cut=[&](std::size_t a, std::size_t b) {
        const auto pos=active[a], neg=inactive[b];
        const long double p=source[pos], q=-static_cast<long double>(source[neg]);
        // Normalize both weights without summing large dimensional values
        // or using 1-r near a face. The exact-zero case gives the original vertex.
        const long double anchor=std::max(p,q);
        const Real ap=Real(p)/Real(anchor), aq=Real(q)/Real(anchor), sum=ap+aq;
        Cut c{};
        c.toward_inactive=ap/sum;
        c.toward_active=aq/sum;
        c.vertex.basis[pos]=c.toward_active;
        c.vertex.basis[neg]=c.toward_inactive;
        return c;
    };
    std::array<Real,4> normalized{};
    const auto add=[&](Real fraction, const Vertex& a, const Vertex& b,
                       const Vertex& c, const Vertex& d) {
        if (fraction==Real{}) return;
        const Real qsum=a.q+b.q+c.q+d.q;
        for (std::size_t i=0; i<4; ++i) {
            const Real basis_sum=a.basis[i]+b.basis[i]+c.basis[i]+d.basis[i];
            const Real diagonal=a.basis[i]*a.q+b.basis[i]*b.q+
                c.basis[i]*c.q+d.basis[i]*d.q;
            // Integral of a product of two affine functions on a tetrahedron,
            // divided by the absolute Jacobian of the original element.
            normalized[i]=normalized[i]+(fraction/Real(120.))*(qsum*basis_sum+diagonal);
        }
    };
    if (n==4) {
        add(Real(1.),v[0],v[1],v[2],v[3]);
    } else if (n==1) {
        const auto e=cut(0,0), f=cut(0,1), g=cut(0,2);
        add(e.toward_inactive*f.toward_inactive*g.toward_inactive,
            v[0],e.vertex,f.vertex,g.vertex);
    } else if (n==2) {
        // Prism: corresponding triangles (A,E,F) and (B,G,H).
        const auto e=cut(0,0), f=cut(0,1), g=cut(1,0), h=cut(1,1);
        add(e.toward_inactive*f.toward_inactive,v[0],e.vertex,f.vertex,v[1]);
        add(f.toward_inactive*g.toward_inactive*e.toward_active,e.vertex,f.vertex,v[1],g.vertex);
        add(g.toward_inactive*h.toward_inactive*f.toward_active,f.vertex,v[1],g.vertex,h.vertex);
    } else {
        // Original tetrahedron with the inactive corner truncated.
        const auto e=cut(0,0), f=cut(1,0), g=cut(2,0);
        add(e.toward_inactive,v[0],v[1],v[2],e.vertex);
        add(f.toward_inactive*e.toward_active,v[1],v[2],e.vertex,f.vertex);
        add(g.toward_inactive*e.toward_active*f.toward_active,v[2],e.vertex,f.vertex,g.vertex);
    }
    int qe=0, je=0;
    const auto qm=std::frexp(scale,&qe);
    const auto jm=std::frexp(std::abs(jacobian),&je);
    std::array<double,4> result{};
    for (std::size_t i=0; i<4; ++i) {
        const long double value=[&] {
            if constexpr (std::is_floating_point_v<Real>)
                return static_cast<long double>(std::ldexp((normalized[i]*Real(qm))*Real(jm),qe+je));
            else
                return normalized[i].restore(qm,jm,qe+je);
        }();
        if (!std::isfinite(value) || value>std::numeric_limits<double>::max())
            throw std::overflow_error("Transient 3D positive affine source load overflowed.");
        result[i]=static_cast<double>(value);
    }
    return result;
}
template<class Real>
inline std::array<double,4> integrate_positive_affine_source_selected(
    const std::array<double,4>& source, double jacobian
) {
    // Up to three cut factors, one shape factor, and one source ratio.
    // Wide intermediates cover these products for the full binary64 range.
    if constexpr (std::numeric_limits<Real>::min_exponent >= -12000) {
        int low=std::numeric_limits<int>::max(), high=std::numeric_limits<int>::min();
        for (const double q : source) {
            if (q==0.) continue;
            const int e=std::ilogb(std::abs(q));
            low=std::min(low,e);
            high=std::max(high,e);
        }
        if (high>=low && high-low>120)
            return integrate_positive_affine_source_impl<PositiveSourceScale<Real>>(source,jacobian);
    }
    return integrate_positive_affine_source_impl<Real>(source,jacobian);
}

inline std::array<double,4> integrate_positive_affine_source_3d(
    const std::array<double,4>& source, double jacobian
) {
    return integrate_positive_affine_source_selected<long double>(source,jacobian);
}
} // namespace toxal::fem::detail
