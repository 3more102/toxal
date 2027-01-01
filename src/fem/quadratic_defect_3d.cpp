#include "toxal/fem/quadratic_defect_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fem {
namespace {
constexpr std::array<DefectEdge3D, 6> local_edges{{
    {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}
}};
constexpr std::array<DefectEdge3D, 10> bernstein_pairs{{
    {0,0}, {1,1}, {2,2}, {3,3},
    {0,1}, {0,2}, {0,3}, {1,2}, {1,3}, {2,3}
}};
constexpr std::array<int, 5> factorial{{1,1,2,6,24}};

DefectEdge3D canonical_edge(std::size_t a, std::size_t b) {
    return {std::min(a,b), std::max(a,b)};
}
std::vector<DefectEdge3D> make_edges(const TetrahedralMesh3D& mesh) {
    std::vector<DefectEdge3D> edges;
    if (mesh.elements.size() > edges.max_size()/local_edges.size()) {
        throw std::length_error("Quadratic defect edge count exceeds capacity.");
    }
    edges.reserve(mesh.elements.size()*local_edges.size());
    for (const auto& cell : mesh.elements) {
        for (const auto& p : local_edges) {
            edges.push_back(canonical_edge(cell[p[0]], cell[p[1]]));
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end()), edges.end());
    return edges;
}

// Average over a tetrahedron of B_ab B_cd equals integer numerator /840.
// B_ii=lambda_i^2, B_ij=2 lambda_i lambda_j (i!=j).
constexpr int moment_numerator(const DefectEdge3D& a, const DefectEdge3D& b) {
    std::array<std::size_t,4> powers{};
    ++powers[a[0]]; ++powers[a[1]]; ++powers[b[0]]; ++powers[b[1]];
    int n=(a[0]==a[1]?1:2)*(b[0]==b[1]?1:2);
    for (const auto p : powers) n*=factorial[p];
    return n;
}
double checked_root(long double sum) {
    if (!std::isfinite(sum) || sum < 0.0L)
        throw std::overflow_error("Quadratic defect squared norm is invalid.");
    const long double v=std::sqrt(sum);
    if (v > std::numeric_limits<double>::max())
        throw std::overflow_error("Quadratic defect norm exceeds binary64 range.");
    const double out=static_cast<double>(v);
    if (v > 0.0L && out==0.0)
        throw std::underflow_error("Positive quadratic defect norm below binary64 range.");
    return out;
}
void require_finite(std::span<const double> values) {
    for (const auto x : values) if (!std::isfinite(x))
        throw std::invalid_argument("Quadratic defect coefficients must be finite.");
}
} // namespace

std::vector<DefectEdge3D> quadratic_defect_edges_3d(const TetrahedralMesh3D& mesh) {
    mesh.validate();
    return make_edges(mesh);
}

ErrorNorms3D compute_quadratic_defect_norms_3d(
    const TetrahedralMesh3D& mesh,
    const std::span<const double> vertex_defect,
    const std::span<const double> edge_surplus) {
    mesh.validate();
    const auto edges=make_edges(mesh);
    if (vertex_defect.size()!=mesh.nodes.size() || edge_surplus.size()!=edges.size())
        throw std::invalid_argument("Quadratic defect coefficients must match mesh vertices/edges.");
    require_finite(vertex_defect);
    require_finite(edge_surplus);
    long double l2=0.0L, h1semi=0.0L;
    for (std::size_t k=0;k<mesh.elements.size();++k) {
        const auto& cell=mesh.elements[k];
        const auto basis=evaluate_tetrahedron_p1_physical_gradients_3d(mesh,k);
        const long double volume=std::abs(static_cast<long double>(basis.signed_jacobian_determinant))/6.0L;
        std::array<long double,4> d{};
        std::array<long double,6> e{};
        for (std::size_t i=0;i<d.size();++i) d[i]=vertex_defect[cell[i]];
        for (std::size_t i=0;i<e.size();++i) {
            const auto p=local_edges[i];
            const auto key=canonical_edge(cell[p[0]],cell[p[1]]);
            const auto it=std::lower_bound(edges.begin(),edges.end(),key);
            e[i]=edge_surplus[static_cast<std::size_t>(it-edges.begin())];
        }
        // Bernstein degree elevation of the linear vertex discrepancy,
        // plus the local quadratic edge bubbles.
        std::array<long double,10> b{};
        for (std::size_t i=0;i<d.size();++i) b[i]=d[i];
        for (std::size_t i=0;i<e.size();++i) {
            const auto p=local_edges[i];
            b[i+4]=(d[p[0]]+d[p[1]])/2.0L+2.0L*e[i];
        }
        long double local_l2=0.0L;
        for (std::size_t i=0;i<b.size();++i) {
            for (std::size_t j=i;j<b.size();++j) {
                const int m=moment_numerator(bernstein_pairs[i],bernstein_pairs[j]);
                local_l2+=(i==j?1.0L:2.0L)*m*b[i]*b[j];
            }
        }
        // Gradient is affine. Evaluate its four vertex values by direct
        // differentiation of the hierarchical expansion. Center the
        // linear part to remove a uniform offset algebraically.
        std::array<long double,3> linear{};
        for (std::size_t i=1;i<d.size();++i) {
            for (std::size_t r=0;r<3;++r)
                linear[r]+=(d[i]-d[0])*basis.gradients[i][r];
        }
        std::array<std::array<long double,3>,4> g{{linear,linear,linear,linear}};
        for (std::size_t i=0;i<e.size();++i) {
            const auto p=local_edges[i];
            for (std::size_t r=0;r<3;++r) {
                g[p[0]][r]+=4.0L*e[i]*basis.gradients[p[1]][r];
                g[p[1]][r]+=4.0L*e[i]*basis.gradients[p[0]][r];
            }
        }
        long double local_h1=0.0L;
        for (std::size_t r=0;r<3;++r) {
            long double total=0.0L;
            for (const auto& v : g) {
                total+=v[r];
                local_h1+=v[r]*v[r];
            }
            local_h1+=total*total;
        }
        l2+=volume*(local_l2/840.0L);
        h1semi+=volume*(local_h1/20.0L);
    }
    return {checked_root(l2),checked_root(h1semi),checked_root(l2+h1semi)};
}
} // namespace toxal::fem
