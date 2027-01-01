#include "toxal/fem/p1_flux_3d.hpp"

#include "p1_integration_3d.hpp"
#include "../linalg/csr_exact_dot.hpp"

#include <cfenv>
#include <cmath>
#include <stdexcept>

namespace toxal::fem {
namespace {
namespace exact = toxal::linalg::detail;

[[nodiscard]] bool finite(const Point3D& value) noexcept {
    return std::isfinite(value.x) && std::isfinite(value.y) &&
           std::isfinite(value.z);
}

// At most twelve products per component. Preserve exact binary64 products
// and their cancellations even when intermediate magnitudes exceed binary64.
struct ExactFluxSum {
    exact::ExactAccumulator positive{}, negative{};

    void add(double a, double b) {
        if (!std::isfinite(a) || !std::isfinite(b))
            throw std::overflow_error("3D P1 flux product inputs must be finite.");
        exact::add_exact_product(positive, negative, a, b);
    }

    // Divide the exact signed sum by 2^shift before rounding. The equal
    // tetrahedral rule weights use shift=2, so no intermediate averaged
    // sample or prematurely rounded subnormal product is needed.
    [[nodiscard]] double rounded(unsigned shift=0) const {
        const std::size_t end=exact::differing_limb_end(positive,negative);
        if(end==0)return 0;
        const bool neg=negative[end-1]>positive[end-1];
        const auto magnitude=neg?exact::subtract_accumulators(negative,positive,end):
                                 exact::subtract_accumulators(positive,negative,end);
        const int highest=exact::highest_set_bit(magnitude,end);
        const int base=exact::kProductBaseExponent-static_cast<int>(shift);
        const bool subnormal=highest+base < -1022;
        const auto offset=static_cast<std::size_t>(subnormal?-1074-base:highest-52);
        auto significand=exact::extract_binary64_significand(magnitude,offset);
        if(offset>0 && exact::get_bit(magnitude,offset-1) &&
           (exact::any_bits_below(magnitude,offset-1) || (significand&1U)))++significand;
        const double value=std::scalbn(static_cast<double>(significand),
                                       subnormal?-1074:base+static_cast<int>(offset));
        return neg?-value:value;
    }
};

void add_flux(std::array<ExactFluxSum,3>& sums,
              const detail::ConductivityField3D& material,
              const Point3D& at,const Point3D& g) {
    if(material.tensor || material.constant_tensor){
        const auto k=material.constant_tensor?*material.constant_tensor:material.tensor(at.x,at.y,at.z);
        validate_symmetric_tensor_3d(k);
        sums[0].add(-k.xx,g.x);sums[0].add(-k.xy,g.y);sums[0].add(-k.xz,g.z);
        sums[1].add(-k.xy,g.x);sums[1].add(-k.yy,g.y);sums[1].add(-k.yz,g.z);
        sums[2].add(-k.xz,g.x);sums[2].add(-k.yz,g.y);sums[2].add(-k.zz,g.z);
    }else{
        const auto k=material.scalar_at(at);
        sums[0].add(-k,g.x);sums[1].add(-k,g.y);sums[2].add(-k,g.z);
    }
}
} // namespace

std::vector<P1TetrahedralFlux3D> evaluate_p1_tetrahedral_flux_3d(
    const ScalarDiffusion3DProblem& problem,
    const std::span<const double> nodal_values
) {
    if(std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("3D P1 exact flux requires nearest rounding.");
    problem.mesh.validate();
    if (nodal_values.size() != problem.mesh.nodes.size()) {
        throw std::invalid_argument("3D flux requires one scalar value per mesh vertex.");
    }
    for (const double value : nodal_values) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("3D flux nodal values must be finite.");
        }
    }
    const detail::DiffusionMaterials3D materials(problem);

    std::vector<P1TetrahedralFlux3D> output;
    output.reserve(problem.mesh.elements.size());
    for (std::size_t index = 0; index < problem.mesh.elements.size(); ++index) {
        const auto& tetra = problem.mesh.elements[index];
        const auto basis = evaluate_tetrahedron_p1_physical_gradients_3d(
            problem.mesh, index
        );
        std::array<ExactFluxSum,3> gradient_sums{};
        // Partition of unity: evaluate sum_{i=1}^3 (u_i-u_0)*grad(N_i).
        // Distribute the difference inside the exact product accumulator;
        // this avoids rounding a difference or overflowing its product.
        for (std::size_t local = 1; local < tetra.size(); ++local) {
            for(std::size_t axis=0;axis<3;++axis){
                const auto coefficient=basis.gradients[local][axis];
                gradient_sums[axis].add(nodal_values[tetra[local]],coefficient);
                gradient_sums[axis].add(-nodal_values[tetra[0]],coefficient);
            }
        }
        const Point3D gradient{gradient_sums[0].rounded(),gradient_sums[1].rounded(),gradient_sums[2].rounded()};
        if (!finite(gradient)) {
            throw std::overflow_error("3D P1 scalar gradient exceeds the finite range.");
        }

        const auto material = materials.on_cell(index);
        std::array<ExactFluxSum,3> flux_sums{};
        unsigned shift=0;
        if(material.constant || material.constant_tensor){
            add_flux(flux_sums,material,problem.mesh.nodes[tetra[0]],gradient);
        }else{
            static_assert(tetrahedron_degree_two_quadrature.size()==4);
            static_assert(std::ranges::all_of(tetrahedron_degree_two_quadrature,[](const auto& q){
                return q.weight==tetrahedron_degree_two_quadrature.front().weight;
            }));
            for(const auto& quadrature:tetrahedron_degree_two_quadrature){
                add_flux(flux_sums,material,detail::simplex_point(problem.mesh,tetra,quadrature.shape),gradient);
            }
            shift=2;
        }
        const Point3D average_flux{flux_sums[0].rounded(shift),flux_sums[1].rounded(shift),flux_sums[2].rounded(shift)};
        if(!finite(average_flux))throw std::overflow_error("3D P1 element-average flux exceeds finite range.");
        output.push_back({gradient,average_flux});
    }
    return output;
}
} // namespace toxal::fem
