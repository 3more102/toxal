#include "toxal/fem/p1_discrepancy_3d.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fem {
namespace {
using Wide = long double;
using Vec = std::array<Wide,3>;

struct Norms {
    Wide l2{}, weighted{}, gradient{}, energy{};
};

[[nodiscard]] Vec subtract(const Point3D& a, const Point3D& b) {
    return {static_cast<Wide>(a.x)-b.x, static_cast<Wide>(a.y)-b.y,
            static_cast<Wide>(a.z)-b.z};
}

[[nodiscard]] Vec cross(const Vec& a, const Vec& b) {
    return {std::fma(a[1],b[2],-a[2]*b[1]),
            std::fma(a[2],b[0],-a[0]*b[2]),
            std::fma(a[0],b[1],-a[1]*b[0])};
}

[[nodiscard]] Wide dot(const Vec& a, const Vec& b) {
    return std::fma(a[0],b[0],std::fma(a[1],b[1],a[2]*b[2]));
}

// Scaled sum of squares (LASSQ): each ratio is in [0,1], avoiding
// intermediate overflow/underflow from squaring large or tiny values.
struct ScaledNorm {
    Wide scale{}, squares{};
    void add(Wide value) {
        const Wide x=std::abs(value);
        if (!std::isfinite(x))
            throw std::overflow_error("P1 discrepancy norm component is not finite.");
        if (x==0) return;
        if (x>scale) {
            const Wide ratio=scale/x;
            squares=1+squares*ratio*ratio;
            scale=x;
        } else {
            const Wide ratio=x/scale;
            squares+=ratio*ratio;
        }
    }
    [[nodiscard]] Wide value() const { return scale*std::sqrt(squares); }
};

[[nodiscard]] Wide norm(const Vec& v) {
    ScaledNorm r; for (Wide x:v) r.add(x);return r.value();
}

[[nodiscard]] double checked(Wide v) {
    if (!(v >= 0) || !std::isfinite(v) ||
        v > static_cast<Wide>(std::numeric_limits<double>::max()))
        throw std::overflow_error("P1 discrepancy norm is not representable.");
    return static_cast<double>(v);
}

[[nodiscard]] P1DiscrepancyNorms3D narrow(const Norms& q) {
    return {checked(q.l2),checked(q.weighted),checked(q.gradient),checked(q.energy)};
}

struct NormAccumulator {
    ScaledNorm l2, weighted, gradient, energy;
    void add(const Norms& b) {
        l2.add(b.l2);weighted.add(b.weighted);gradient.add(b.gradient);energy.add(b.energy);
    }
    [[nodiscard]] Norms value() const {
        return {l2.value(),weighted.value(),gradient.value(),energy.value()};
    }
};

// Compute a Gram norm, not a potentially negative expanded quadratic form.
// K = D R D, with unit-diagonal R; factor R after existing shared SPD admission.
[[nodiscard]] Wide conductivity_norm(const SymmetricTensor3D& k, const Vec& g) {
    validate_symmetric_tensor_3d(k);
    const Wide dx=std::sqrt(static_cast<Wide>(k.xx));
    const Wide dy=std::sqrt(static_cast<Wide>(k.yy));
    const Wide dz=std::sqrt(static_cast<Wide>(k.zz));
    const Wide xy=static_cast<Wide>(k.xy)/dx/dy;
    const Wide xz=static_cast<Wide>(k.xz)/dx/dz;
    const Wide yz=static_cast<Wide>(k.yz)/dy/dz;
    const Wide ly=std::sqrt(std::fma(-xy,xy,Wide{1}));
    const Wide zy=std::fma(-xy,xz,yz)/ly;
    const Wide lz=std::sqrt(std::fma(-zy,zy,std::fma(-xz,xz,Wide{1})));
    const Wide x=dx*g[0],y=dy*g[1],z=dz*g[2];
    return norm({std::fma(xz,z,std::fma(xy,y,x)),
                 std::fma(zy,z,ly*y),lz*z});
}
} // namespace

P1DiscrepancyReport3D compute_p1_discrepancy_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> lhs,
    std::span<const double> rhs,
    std::span<const double> cell_mass_weights,
    std::span<const SymmetricTensor3D> cell_conductivities) {
    mesh.validate();
    const auto n=mesh.nodes.size(), m=mesh.elements.size();
    if (lhs.size()!=n || rhs.size()!=n ||
        (!cell_mass_weights.empty() && cell_mass_weights.size()!=m) ||
        (!cell_conductivities.empty() && cell_conductivities.size()!=m))
        throw std::invalid_argument("P1 discrepancy fields/weights must match mesh.");
    for (std::size_t i=0;i<n;++i)
        if (!std::isfinite(lhs[i]) || !std::isfinite(rhs[i]))
            throw std::invalid_argument("P1 discrepancy fields must be finite.");

    P1DiscrepancyReport3D out;
    out.elements.reserve(m);
    NormAccumulator total;
    for (std::size_t e=0;e<m;++e) {
        const auto& t=mesh.elements[e];
        const double weight=cell_mass_weights.empty()?1.0:cell_mass_weights[e];
        if (!(weight>0) || !std::isfinite(weight))
            throw std::invalid_argument("P1 discrepancy mass weight must be finite and positive.");
        const auto e1=subtract(mesh.nodes[t[1]],mesh.nodes[t[0]]);
        const auto e2=subtract(mesh.nodes[t[2]],mesh.nodes[t[0]]);
        const auto e3=subtract(mesh.nodes[t[3]],mesh.nodes[t[0]]);
        const auto c1=cross(e2,e3),c2=cross(e3,e1),c3=cross(e1,e2);
        const Wide det=dot(e1,c1);
        if (!std::isfinite(det) || det==0)
            throw std::invalid_argument("P1 discrepancy geometry is not representable.");
        const Wide root_volume=std::sqrt(std::abs(det))/std::sqrt(Wide{6});
        if (!(root_volume>0) || !std::isfinite(root_volume))
            throw std::overflow_error("P1 discrepancy volume norm is not representable.");

        std::array<Wide,4> d{};
        std::array<Wide,3> increment{};
        for (std::size_t j=0;j<4;++j) {
            d[j]=static_cast<Wide>(lhs[t[j]])-rhs[t[j]];
            if (!std::isfinite(d[j]))
                throw std::overflow_error("P1 discrepancy nodal difference exceeds working range.");
            if (j!=0)
                increment[j-1]=(static_cast<Wide>(lhs[t[j]])-lhs[t[0]])-
                               (static_cast<Wide>(rhs[t[j]])-rhs[t[0]]);
        }
        Vec g{};
        for (std::size_t j=0;j<3;++j) {
            g[j]=std::fma(increment[0],c1[j],
                 std::fma(increment[1],c2[j],increment[2]*c3[j]))/det;
            if (!std::isfinite(g[j]))
                throw std::overflow_error("P1 discrepancy gradient exceeds working range.");
        }

        // Integral of P1 error squared = V/20 ((sum d_i)^2 + sum d_i^2).
        // Place sqrt(V/20) into each term before scaled norm accumulation, so no squared integral
        // need fit in binary64 (or the long-double output exponent range).
        const Wide mass_scale=root_volume/std::sqrt(Wide{20});
        ScaledNorm mass_norm;
        Wide sum=0;
        for (auto x:d) {
            const Wide term=mass_scale*x;
            mass_norm.add(term);
            sum+=term;
        }
        mass_norm.add(sum);
        const Wide mass=mass_norm.value();
        const Vec vg{root_volume*g[0],root_volume*g[1],root_volume*g[2]};
        const Wide grad=norm(vg);
        const Norms local{mass,mass*std::sqrt(static_cast<Wide>(weight)),grad,
            cell_conductivities.empty()?grad:conductivity_norm(cell_conductivities[e],vg)};
        out.elements.push_back(narrow(local));
        total.add(local);
    }
    out.total=narrow(total.value());
    return out;
}
} // namespace toxal::fem
