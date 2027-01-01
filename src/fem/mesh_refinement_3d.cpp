#include "toxal/fem/mesh_refinement_3d.hpp"
#include "../linalg/csr_exact_dot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace toxal::fem {
namespace {

using EdgeKey = std::array<std::size_t, 2>;
using FaceKey = std::array<std::size_t, 3>;

[[nodiscard]] EdgeKey edge_key(const std::size_t a, const std::size_t b) {
    return {std::min(a, b), std::max(a, b)};
}

[[nodiscard]] FaceKey face_key(FaceKey face) {
    std::sort(face.begin(), face.end());
    return face;
}

[[nodiscard]] bool same_winding(const BoundaryFace3D& a, const BoundaryFace3D& b) {
    return a == b ||
        (a[0] == b[1] && a[1] == b[2]) ||
        (a[0] == b[2] && a[1] == b[0]);
}

[[nodiscard]] double squared_distance(const Point3D& a, const Point3D& b) {
    // hypot avoids intermediate squaring overflow for ordinary finite deltas;
    // numeric range beyond representable edge lengths is unsupported.
    const double length = std::hypot(a.x - b.x, a.y - b.y, a.z - b.z);
    return length * length;
}


[[nodiscard]] bool bisect_tetrahedron_on_edge(
    const Tetrahedron3D& tetrahedron,
    const EdgeKey& edge,
    const std::size_t midpoint,
    std::array<Tetrahedron3D, 2>& children
) {
    std::size_t position_a = 4U;
    std::size_t position_b = 4U;
    std::array<std::size_t, 2> other_positions{};
    std::array<std::size_t, 2> other_nodes{};
    std::size_t other_count = 0U;
    for (std::size_t i = 0; i < 4U; ++i) {
        if (tetrahedron[i] == edge[0]) {
            position_a = i;
        } else if (tetrahedron[i] == edge[1]) {
            position_b = i;
        } else {
            if (other_count < other_nodes.size()) {
                other_positions[other_count] = i;
                other_nodes[other_count] = tetrahedron[i];
            }
            ++other_count;
        }
    }
    if (position_a == 4U || position_b == 4U || other_count != 2U) {
        return false;
    }

    // Put the split edge first while preserving the parent orientation.
    std::array<std::size_t, 4> permutation{{
        position_a, position_b, other_positions[0], other_positions[1]
    }};
    std::size_t inversions = 0U;
    for (std::size_t i = 0; i < 4U; ++i) {
        for (std::size_t j = i + 1U; j < 4U; ++j) {
            if (permutation[i] > permutation[j]) {
                ++inversions;
            }
        }
    }
    if ((inversions % 2U) != 0U) {
        std::swap(other_nodes[0], other_nodes[1]);
    }

    children[0] = {edge[0], midpoint, other_nodes[0], other_nodes[1]};
    children[1] = {midpoint, edge[1], other_nodes[0], other_nodes[1]};
    return true;
}

[[nodiscard]] bool bisect_boundary_triangle_on_edge(
    const BoundaryFace3D& triangle,
    const EdgeKey& edge,
    const std::size_t midpoint,
    std::array<BoundaryFace3D, 2>& children
) {
    for (std::size_t i = 0; i < 3U; ++i) {
        const std::size_t a = triangle[i];
        const std::size_t b = triangle[(i + 1U) % 3U];
        const std::size_t c = triangle[(i + 2U) % 3U];
        if (edge_key(a, b) == edge) {
            children[0] = {a, midpoint, c};
            children[1] = {midpoint, b, c};
            return true;
        }
    }
    return false;
}

// Child counts depend only on the marked subset of canonical coarse edges,
// not on vertex coordinates or local winding. Enumerate topology on small
// canonical labels using the same ordered binary splits, without allocation.
template<std::size_t N>
[[nodiscard]] auto ordered_edges(const std::array<std::size_t, N>& element) {
    std::array<EdgeKey, N * (N - 1U) / 2U> edges{};
    std::size_t k = 0;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = i + 1; j < N; ++j) {
            edges[k++] = edge_key(element[i], element[j]);
        }
    }
    std::sort(edges.begin(), edges.end());
    return edges;
}

template<std::size_t N>
[[nodiscard]] auto make_child_counts() {
    constexpr std::size_t edge_count = N * (N - 1U) / 2U;
    std::array<std::size_t, 1U << edge_count> counts{};
    std::array<std::size_t, N> canonical{};
    for (std::size_t i = 0; i < N; ++i) canonical[i] = i;
    const auto edges = ordered_edges(canonical);
    for (std::size_t mask = 0; mask < counts.size(); ++mask) {
        std::array<std::array<std::size_t, N>, 1U << edge_count> children{};
        children[0] = canonical;
        std::size_t count = 1;
        for (std::size_t j = 0; j < edge_count; ++j) {
            if (!(mask & (1U << j))) continue;
            const std::size_t prior = count;
            for (std::size_t i = 0; i < prior; ++i) {
                auto& child = children[i];
                const auto a = std::find(child.begin(), child.end(), edges[j][0]);
                const auto b = std::find(child.begin(), child.end(), edges[j][1]);
                if (a == child.end() || b == child.end()) continue;
                auto sibling = child;
                sibling[static_cast<std::size_t>(a - child.begin())] = N + j;
                *b = N + j;
                children[count++] = sibling;
            }
        }
        counts[mask] = count;
    }
    return counts;
}

// An exact result-size prepass replaces pessimistic whole-mesh reserves.
// Cache a one-byte mask per parent and reuse it for the ordered split pass.
template<std::size_t N>
[[nodiscard]] auto measure_refined_cells(
    const std::vector<std::array<std::size_t, N>>& cells,
    const std::vector<EdgeKey>& split_edges,
    const std::size_t limit
) {
    static const auto counts = make_child_counts<N>();
    std::vector<unsigned char> masks;
    masks.reserve(cells.size());
    std::size_t total = 0;
    for (const auto& cell : cells) {
        const auto edges = ordered_edges(cell);
        unsigned char mask = 0;
        for (std::size_t j = 0; j < edges.size(); ++j) {
            if (std::binary_search(split_edges.begin(), split_edges.end(), edges[j])) {
                mask |= static_cast<unsigned char>(1U << j);
            }
        }
        masks.push_back(mask);
        const auto count = counts[mask];
        if (count > limit - total) {
            throw std::length_error("Adaptive tetrahedral refinement exceeds capacity.");
        }
        total += count;
    }
    return std::pair{std::move(masks), total};
}

[[nodiscard]] std::vector<EdgeKey> collect_marked_edges(
    const TetrahedralMesh3D& mesh,std::span<const std::size_t> marked_elements) {
    std::vector<std::size_t> selected_elements(
        marked_elements.begin(), marked_elements.end());
    std::sort(selected_elements.begin(), selected_elements.end());
    for (std::size_t i = 0; i < selected_elements.size(); ++i) {
        if (selected_elements[i] >= mesh.elements.size()) {
            throw std::out_of_range(
                "Adaptive refinement marked element is outside the mesh.");
        }
        if (i > 0U && selected_elements[i] == selected_elements[i - 1U]) {
            throw std::invalid_argument(
                "Adaptive refinement marked elements must be unique.");
        }
    }

    std::vector<EdgeKey> marked_edges;
    if (selected_elements.size() > marked_edges.max_size() / 6U) {
        throw std::length_error("Adaptive marked-edge list exceeds capacity.");
    }
    marked_edges.reserve(6U * selected_elements.size());
    for (const std::size_t element : selected_elements) {
        const auto& tetrahedron = mesh.elements[element];
        for (std::size_t i = 0; i < 4U; ++i) {
            for (std::size_t j = i + 1U; j < 4U; ++j) {
                marked_edges.push_back(edge_key(tetrahedron[i], tetrahedron[j]));
            }
        }
    }
    std::sort(marked_edges.begin(), marked_edges.end());
    marked_edges.erase(
        std::unique(marked_edges.begin(), marked_edges.end()),
        marked_edges.end());

    return marked_edges;
}

// All squared finite binary64 values are integer multiples of 2^-2148.
// For exact bulk marking, compare integer prefixes with ceil(theta*total).
// Theta is itself a finite binary64 dyadic in (0,1]. Multiplying its 53-bit
// significand by the complete integer total needs only two extra limbs.
// Dividing by its power-of-two denominator and rounding the target upward
// avoids a comparison that could accept a prefix just below the threshold.
using ExactBulk = toxal::linalg::detail::ExactAccumulator;
ExactBulk exact_bulk_target(const ExactBulk& total, const double theta) {
    namespace exact = toxal::linalg::detail;
    const auto operand=exact::decode_finite_binary64(theta);
    const std::array<std::uint32_t,2> factor{
        static_cast<std::uint32_t>(operand.significand),
        static_cast<std::uint32_t>(operand.significand>>32U)};
    std::array<std::uint32_t,exact::kAccumulatorLimbs+2> product{};
    for(std::size_t i=0;i<total.size();++i){
        std::uint64_t carry=0;
        for(std::size_t j=0;j<factor.size();++j){
            const std::uint64_t value=static_cast<std::uint64_t>(total[i])*factor[j]+
                product[i+j]+carry;
            product[i+j]=static_cast<std::uint32_t>(value);
            carry=value>>32U;
        }
        std::size_t k=i+factor.size();
        while(carry!=0U && k<product.size()){
            const std::uint64_t value=static_cast<std::uint64_t>(product[k])+carry;
            product[k++]=static_cast<std::uint32_t>(value);
            carry=value>>32U;
        }
        if(carry!=0U)throw std::logic_error("Exact Dorfler target multiplication overflow.");
    }
    const std::size_t shift=static_cast<std::size_t>(-operand.exponent);
    const std::size_t whole=shift/32U;
    const auto part=static_cast<unsigned>(shift%32U);
    bool remainder=false;
    for(std::size_t i=0;i<whole;++i)remainder|=product[i]!=0U;
    if(part!=0U)remainder|=(product[whole]&((std::uint32_t{1}<<part)-1U))!=0U;
    ExactBulk target{};
    for(std::size_t i=0;i<target.size();++i){
        const std::size_t j=i+whole;
        if(j>=product.size())break;
        target[i]=product[j]>>part;
        if(part!=0U && j+1U<product.size())
            target[i]|=product[j+1U]<<(32U-part);
    }
    if(remainder)exact::add_word(target,0,1U);
    return target;
}

bool exact_bulk_ge(const ExactBulk& lhs,const ExactBulk& rhs,
                   std::size_t upper) noexcept {
    while(upper>0U){
        --upper;
        if(lhs[upper]!=rhs[upper])return lhs[upper]>rhs[upper];
    }
    return true;
}

} // namespace

RefinedTetrahedralMesh3D refine_tetrahedra_uniformly_3d(
    const TetrahedralMesh3D& mesh,
    const std::vector<BoundaryFace3D>& boundary_faces
) {
    mesh.validate();
    const auto exterior = extract_boundary_faces_3d(mesh);
    std::map<FaceKey, BoundaryFace3D> exterior_faces;
    for (const auto& face : exterior) {
        exterior_faces.emplace(face_key(face), face);
    }
    std::set<FaceKey> used_faces;
    for (const auto& face : boundary_faces) {
        for (const auto node : face) {
            if (node >= mesh.nodes.size()) {
                throw std::out_of_range("Refinement boundary face references a missing node.");
            }
        }
        const auto found = exterior_faces.find(face_key(face));
        if (found == exterior_faces.end() || !same_winding(face, found->second)) {
            throw std::invalid_argument(
                "Refinement boundary faces must be distinct outward-oriented exterior faces."
            );
        }
        if (!used_faces.insert(face_key(face)).second) {
            throw std::invalid_argument("Refinement boundary face is duplicated.");
        }
    }

    std::set<EdgeKey> edges;
    for (const auto& t : mesh.elements) {
        for (std::size_t i = 0; i < 4U; ++i) {
            for (std::size_t j = i + 1U; j < 4U; ++j) {
                edges.insert(edge_key(t[i], t[j]));
            }
        }
    }

    RefinedTetrahedralMesh3D result;
    result.coarse_node_count = mesh.nodes.size();
    result.coarse_element_count = mesh.elements.size();
    if (edges.size() > result.mesh.nodes.max_size() - mesh.nodes.size() ||
        edges.size() > result.midpoint_parent_edges.max_size() ||
        mesh.elements.size() > result.mesh.elements.max_size() / 8U ||
        mesh.elements.size() > result.parent_elements.max_size() / 8U ||
        boundary_faces.size() > result.boundary_faces.max_size() / 4U ||
        boundary_faces.size() > result.parent_boundary_faces.max_size() / 4U) {
        throw std::length_error("Uniform tetrahedral refinement exceeds capacity.");
    }

    result.mesh.nodes = mesh.nodes;
    result.mesh.nodes.reserve(mesh.nodes.size() + edges.size());
    result.midpoint_parent_edges.reserve(edges.size());
    result.mesh.elements.reserve(8U * mesh.elements.size());
    result.parent_elements.reserve(8U * mesh.elements.size());
    result.boundary_faces.reserve(4U * boundary_faces.size());
    result.parent_boundary_faces.reserve(4U * boundary_faces.size());

    // Ordered canonical edges make generated node indices independent of
    // tetrahedron insertion order and local element permutation.
    std::map<EdgeKey, std::size_t> midpoint_ids;
    for (const auto& edge : edges) {
        const auto& a = mesh.nodes[edge[0]];
        const auto& b = mesh.nodes[edge[1]];
        const Point3D midpoint{
            std::midpoint(a.x, b.x),
            std::midpoint(a.y, b.y),
            std::midpoint(a.z, b.z)
        };
        if (!std::isfinite(midpoint.x) || !std::isfinite(midpoint.y) ||
            !std::isfinite(midpoint.z)) {
            throw std::overflow_error("Refined tetrahedron midpoint is non-finite.");
        }
        midpoint_ids.emplace(edge, result.mesh.nodes.size());
        result.mesh.nodes.push_back(midpoint);
        result.midpoint_parent_edges.push_back(edge);
    }

    const auto midpoint_id = [&midpoint_ids](const std::size_t a, const std::size_t b) {
        return midpoint_ids.at(edge_key(a, b));
    };
    for (std::size_t parent = 0; parent < mesh.elements.size(); ++parent) {
        const auto& t = mesh.elements[parent];
        const std::size_t a = t[0], b = t[1], c = t[2], d = t[3];
        const auto ab = midpoint_id(a, b), ac = midpoint_id(a, c);
        const auto ad = midpoint_id(a, d), bc = midpoint_id(b, c);
        const auto bd = midpoint_id(b, d), cd = midpoint_id(c, d);
        const std::array<Tetrahedron3D, 4> corners{{
            {{a, ab, ac, ad}}, {{b, ab, bc, bd}},
            {{c, ac, bc, cd}}, {{d, ad, bd, cd}}
        }};
        for (const auto& tet : corners) {
            result.mesh.elements.push_back(tet);
            result.parent_elements.push_back(parent);
        }

        // Split the central octahedron into four tetrahedra around one
        // interior diagonal. The six midpoint nodes lie on the octahedron.
        // Its boundary is unchanged for all three possible choices.
        const std::array<std::array<std::size_t, 6>, 3> diagonals{{
            {{ab, cd, ac, ad, bd, bc}},
            {{ac, bd, ab, ad, cd, bc}},
            {{ad, bc, ab, ac, cd, bd}}
        }};
        std::size_t best = 0;
        double best_squared_length = std::numeric_limits<double>::infinity();
        for (std::size_t choice = 0; choice < diagonals.size(); ++choice) {
            const auto& diagonal = diagonals[choice];
            const double squared_length = squared_distance(
                result.mesh.nodes[diagonal[0]], result.mesh.nodes[diagonal[1]]
            );
            if (!std::isfinite(squared_length)) {
                throw std::overflow_error("Central octahedron diagonal length overflows.");
            }
            if (squared_length < best_squared_length) {
                best_squared_length = squared_length;
                best = choice;
            }
        }
        const auto& v = diagonals[best];
        // v[2..5] winds around the chosen diagonal in its octahedron.
        for (std::size_t i = 0; i < 4U; ++i) {
            result.mesh.elements.push_back({
                v[0], v[1], v[2U + i], v[2U + (i + 1U) % 4U]
            });
            result.parent_elements.push_back(parent);
        }
    }

    for (std::size_t parent = 0; parent < boundary_faces.size(); ++parent) {
        const auto& f = boundary_faces[parent];
        const auto a = f[0], b = f[1], c = f[2];
        const auto ab = midpoint_id(a, b);
        const auto bc = midpoint_id(b, c);
        const auto ca = midpoint_id(c, a);
        const std::array<BoundaryFace3D, 4> children{{
            {{a, ab, ca}}, {{ab, b, bc}},
            {{ca, bc, c}}, {{ab, bc, ca}}
        }};
        for (const auto& child : children) {
            result.boundary_faces.push_back(child);
            result.parent_boundary_faces.push_back(parent);
        }
    }

    result.mesh.validate();
    // This checks that the user-supplied face subdivision exactly matches
    // the refined mesh's exterior rather than merely being geometrically close.
    if (!boundary_faces.empty()) {
        std::set<FaceKey> refined_exterior;
        for (const auto& face : extract_boundary_faces_3d(result.mesh)) {
            refined_exterior.insert(face_key(face));
        }
        for (const auto& face : result.boundary_faces) {
            if (!refined_exterior.contains(face_key(face))) {
                throw std::runtime_error("Refined boundary face is not exterior.");
            }
        }
    }
    return result;
}


std::vector<std::size_t> mark_dorfler_elements_3d(
    const std::span<const double> element_indicators,
    const double theta
) {
    if (!std::isfinite(theta) || !(theta > 0.0) || theta > 1.0) {
        throw std::invalid_argument("Dorfler marking theta must lie in (0, 1].");
    }

    std::vector<std::size_t> order;
    order.reserve(element_indicators.size());
    for (std::size_t i = 0; i < element_indicators.size(); ++i) {
        const double indicator = element_indicators[i];
        if (!std::isfinite(indicator) || indicator < 0.0) {
            throw std::invalid_argument(
                "Dorfler marking indicators must be finite and nonnegative.");
        }
        if(indicator>0.0)order.push_back(i);
    }
    if(order.empty())return {};

    std::sort(order.begin(), order.end(),
        [&element_indicators](const std::size_t left, const std::size_t right) {
            if (element_indicators[left] != element_indicators[right]) {
                return element_indicators[left] > element_indicators[right];
            }
            return left < right;
        });

    // Every strictly positive indicator is necessary for theta=1, no
    // matter how small its square; zeros never improve the bulk sum.
    if(theta==1.0)return order;
    namespace exact = toxal::linalg::detail;
    ExactBulk total{}, prefix{}, unused{};
    for(const auto i:order){
        const double x=element_indicators[i];
        exact::add_exact_product(total,unused,x,x);
    }
    const auto target=exact_bulk_target(total,theta);
    const std::size_t upper=exact::differing_limb_end(total,unused);
    std::vector<std::size_t> marked;
    for(const auto i:order){
        const double x=element_indicators[i];
        exact::add_exact_product(prefix,unused,x,x);
        marked.push_back(i);
        if(exact_bulk_ge(prefix,target,upper))break;
    }
    return marked;
}

AdaptiveRefinementCounts3D measure_adaptive_refinement_3d(
    const TetrahedralMesh3D& mesh,std::span<const std::size_t> marked_elements) {
    mesh.validate();
    const auto edges=collect_marked_edges(mesh,marked_elements);
    if(edges.size()>std::numeric_limits<std::size_t>::max()-mesh.nodes.size())
        throw std::length_error("Adaptive refinement node count overflows.");
    const auto measured=measure_refined_cells(mesh.elements,edges,
        std::numeric_limits<std::size_t>::max());
    return {mesh.nodes.size()+edges.size(),measured.second};
}

RefinedTetrahedralMesh3D refine_tetrahedra_adaptively_3d(
    const TetrahedralMesh3D& mesh,
    const std::span<const std::size_t> marked_elements,
    const std::vector<BoundaryFace3D>& boundary_faces
) {
    mesh.validate();

    const auto exterior = extract_boundary_faces_3d(mesh);
    std::map<FaceKey, BoundaryFace3D> exterior_faces;
    for (const auto& face : exterior) {
        exterior_faces.emplace(face_key(face), face);
    }
    std::set<FaceKey> used_faces;
    for (const auto& face : boundary_faces) {
        for (const auto node : face) {
            if (node >= mesh.nodes.size()) {
                throw std::out_of_range(
                    "Adaptive refinement boundary face references a missing node.");
            }
        }
        const auto found = exterior_faces.find(face_key(face));
        if (found == exterior_faces.end() || !same_winding(face, found->second)) {
            throw std::invalid_argument(
                "Adaptive refinement boundaries must be distinct outward-oriented exterior faces.");
        }
        if (!used_faces.insert(face_key(face)).second) {
            throw std::invalid_argument(
                "Adaptive refinement boundary face is duplicated.");
        }
    }

    const auto marked_edges = collect_marked_edges(mesh, marked_elements);

    RefinedTetrahedralMesh3D result;
    result.coarse_node_count = mesh.nodes.size();
    result.coarse_element_count = mesh.elements.size();
    result.mesh.nodes = mesh.nodes;

    if (marked_edges.size() > result.mesh.nodes.max_size() - mesh.nodes.size() ||
        marked_edges.size() > result.midpoint_parent_edges.max_size()) {
        throw std::length_error("Adaptive tetrahedral refinement exceeds capacity.");
    }

    if (marked_edges.empty()) {
        result.mesh.elements = mesh.elements;
        result.parent_elements.reserve(mesh.elements.size());
        result.parent_boundary_faces.reserve(boundary_faces.size());
        for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
            result.parent_elements.push_back(i);
        }
        result.boundary_faces = boundary_faces;
        for (std::size_t i = 0; i < boundary_faces.size(); ++i) {
            result.parent_boundary_faces.push_back(i);
        }
        return result;
    }

    const auto [cell_masks, cell_count] = measure_refined_cells(
        mesh.elements, marked_edges,
        std::min(result.mesh.elements.max_size(), result.parent_elements.max_size()));
    const auto [face_masks, face_count] = measure_refined_cells(
        boundary_faces, marked_edges,
        std::min(result.boundary_faces.max_size(), result.parent_boundary_faces.max_size()));
    result.mesh.elements.reserve(cell_count);
    result.parent_elements.reserve(cell_count);
    result.boundary_faces.reserve(face_count);
    result.parent_boundary_faces.reserve(face_count);
    result.mesh.nodes.reserve(mesh.nodes.size() + marked_edges.size());
    result.midpoint_parent_edges.reserve(marked_edges.size());
    for (const EdgeKey& edge : marked_edges) {
        const auto& a = mesh.nodes[edge[0]];
        const auto& b = mesh.nodes[edge[1]];
        const Point3D midpoint{
            std::midpoint(a.x, b.x),
            std::midpoint(a.y, b.y),
            std::midpoint(a.z, b.z)
        };
        if (!std::isfinite(midpoint.x) || !std::isfinite(midpoint.y) ||
            !std::isfinite(midpoint.z)) {
            throw std::overflow_error(
                "Adaptive tetrahedral refinement midpoint is non-finite.");
        }
        result.midpoint_parent_edges.push_back(edge);
        result.mesh.nodes.push_back(midpoint);
    }

    // Only inspect each parent's six edges, rather than scanning every
    // globally marked edge for every cell. Sorted local edges preserve the
    // same global split order while keeping work O(N log M), not O(N*M).
    for (std::size_t parent = 0; parent < mesh.elements.size(); ++parent) {
        const auto& original = mesh.elements[parent];
        const auto cell_edges = ordered_edges(original);
        std::array<Tetrahedron3D, 8> children{};
        children[0] = original;
        std::size_t child_count = 1U;
        for (std::size_t j = 0; j < cell_edges.size(); ++j) {
            if (!(cell_masks[parent] & (1U << j))) continue;
            const auto& edge = cell_edges[j];
            const auto midpoint = result.coarse_node_count +
                static_cast<std::size_t>(std::lower_bound(
                    marked_edges.begin(), marked_edges.end(), edge) - marked_edges.begin());

            std::array<Tetrahedron3D, 8> next{};
            std::size_t next_count = 0U;
            for (std::size_t i = 0; i < child_count; ++i) {
                std::array<Tetrahedron3D, 2> split{};
                if (bisect_tetrahedron_on_edge(
                        children[i], edge, midpoint, split)) {
                    if (next_count > next.size() - 2U) {
                        throw std::logic_error(
                            "Adaptive tetrahedral edge refinement exceeded eight children.");
                    }
                    next[next_count++] = split[0];
                    next[next_count++] = split[1];
                } else {
                    if (next_count >= next.size()) {
                        throw std::logic_error(
                            "Adaptive tetrahedral edge refinement exceeded eight children.");
                    }
                    next[next_count++] = children[i];
                }
            }
            children = next;
            child_count = next_count;
        }
        if (child_count == 0U || child_count > children.size()) {
            throw std::logic_error(
                "Adaptive tetrahedral edge refinement produced an invalid child count.");
        }
        for (std::size_t i = 0; i < child_count; ++i) {
            result.mesh.elements.push_back(children[i]);
            result.parent_elements.push_back(parent);
        }
    }

    for (std::size_t parent = 0; parent < boundary_faces.size(); ++parent) {
        const auto& original = boundary_faces[parent];
        const auto face_edges = ordered_edges(original);
        std::array<BoundaryFace3D, 4> children{};
        children[0] = original;
        std::size_t child_count = 1U;
        for (std::size_t j = 0; j < face_edges.size(); ++j) {
            if (!(face_masks[parent] & (1U << j))) continue;
            const auto& edge = face_edges[j];
            const auto midpoint = result.coarse_node_count +
                static_cast<std::size_t>(std::lower_bound(
                    marked_edges.begin(), marked_edges.end(), edge) - marked_edges.begin());

            std::array<BoundaryFace3D, 4> next{};
            std::size_t next_count = 0U;
            for (std::size_t i = 0; i < child_count; ++i) {
                std::array<BoundaryFace3D, 2> split{};
                if (bisect_boundary_triangle_on_edge(
                        children[i], edge, midpoint, split)) {
                    if (next_count > next.size() - 2U) {
                        throw std::logic_error(
                            "Adaptive boundary refinement exceeded four children.");
                    }
                    next[next_count++] = split[0];
                    next[next_count++] = split[1];
                } else {
                    if (next_count >= next.size()) {
                        throw std::logic_error(
                            "Adaptive boundary refinement exceeded four children.");
                    }
                    next[next_count++] = children[i];
                }
            }
            children = next;
            child_count = next_count;
        }
        if (child_count == 0U || child_count > children.size()) {
            throw std::logic_error(
                "Adaptive tetrahedral boundary refinement produced an invalid child count.");
        }
        for (std::size_t i = 0; i < child_count; ++i) {
            result.boundary_faces.push_back(children[i]);
            result.parent_boundary_faces.push_back(parent);
        }
    }

    if (result.mesh.elements.size() != cell_count ||
        result.boundary_faces.size() != face_count) {
        throw std::logic_error("Adaptive refinement topology count mismatch.");
    }
    result.mesh.validate();
    if (!boundary_faces.empty()) {
        std::map<FaceKey, BoundaryFace3D> refined_exterior;
        for (const auto& face : extract_boundary_faces_3d(result.mesh)) {
            refined_exterior.emplace(face_key(face), face);
        }
        for (const auto& face : result.boundary_faces) {
            const auto found = refined_exterior.find(face_key(face));
            if (found == refined_exterior.end() ||
                !same_winding(face, found->second)) {
                throw std::runtime_error(
                    "Adaptive refined boundary face is not an outward exterior face.");
            }
        }
    }
    return result;
}

IndicatorRefinementResult3D refine_tetrahedra_by_indicators_3d(
    const TetrahedralMesh3D& mesh,
    const std::span<const double> element_indicators,
    const double theta,
    const std::vector<BoundaryFace3D>& boundary_faces
) {
    if (element_indicators.size() != mesh.elements.size()) {
        throw std::invalid_argument(
            "3D indicator-driven refinement requires one indicator per tetrahedron.");
    }
    auto marked = mark_dorfler_elements_3d(element_indicators, theta);
    auto refinement = refine_tetrahedra_adaptively_3d(
        mesh, marked, boundary_faces);
    return {std::move(marked), std::move(refinement)};
}

std::vector<double> prolongate_p1_uniform_3d(
    const RefinedTetrahedralMesh3D& refined,
    const std::span<const double> coarse_nodal_values
) {
    if (coarse_nodal_values.size() != refined.coarse_node_count ||
        refined.coarse_node_count > refined.mesh.nodes.size() ||
        refined.mesh.nodes.size() - refined.coarse_node_count !=
            refined.midpoint_parent_edges.size()) {
        throw std::invalid_argument("3D P1 prolongation has inconsistent DOF sizes.");
    }
    std::vector<double> result(coarse_nodal_values.begin(), coarse_nodal_values.end());
    for (const double value : result) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Coarse P1 values must be finite.");
        }
    }
    result.reserve(refined.mesh.nodes.size());
    for (const auto& edge : refined.midpoint_parent_edges) {
        if (edge[0] >= refined.coarse_node_count ||
            edge[1] >= refined.coarse_node_count) {
            throw std::out_of_range("3D P1 prolongation references missing parent DOF.");
        }
        const double interpolated = std::midpoint(result[edge[0]], result[edge[1]]);
        if (!std::isfinite(interpolated)) {
            throw std::overflow_error("3D P1 interpolated value is non-finite.");
        }
        result.push_back(interpolated);
    }
    return result;
}

std::vector<double> prolongate_cellwise_constant_uniform_3d(
    const RefinedTetrahedralMesh3D& refined,
    const std::span<const double> coarse_cell_values
) {
    if (coarse_cell_values.size() != refined.coarse_element_count ||
        refined.mesh.elements.size() != refined.parent_elements.size()) {
        throw std::invalid_argument("3D cell transfer has inconsistent dimensions.");
    }
    for (const double value : coarse_cell_values) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Coarse cell values must be finite.");
        }
    }
    std::vector<double> result;
    result.reserve(refined.parent_elements.size());
    for (const auto parent : refined.parent_elements) {
        if (parent >= coarse_cell_values.size()) {
            throw std::out_of_range("Cell transfer references missing parent element.");
        }
        result.push_back(coarse_cell_values[parent]);
    }
    return result;
}


std::vector<double> prolongate_p1_refined_3d(
    const RefinedTetrahedralMesh3D& refined,
    const std::span<const double> coarse_nodal_values
) {
    return prolongate_p1_uniform_3d(refined, coarse_nodal_values);
}

std::vector<double> prolongate_cellwise_constant_refined_3d(
    const RefinedTetrahedralMesh3D& refined,
    const std::span<const double> coarse_cell_values
) {
    return prolongate_cellwise_constant_uniform_3d(refined, coarse_cell_values);
}

} // namespace toxal::fem
