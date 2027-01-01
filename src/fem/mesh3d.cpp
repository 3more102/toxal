#include "toxal/fem/mesh3d.hpp"
#include "mesh3d_validation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::fem {
namespace {

struct Vector3 {
    double x{};
    double y{};
    double z{};
};

using FaceKey = std::array<std::size_t, 3>;

[[nodiscard]] Vector3 subtract(const Point3D& a, const Point3D& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

[[nodiscard]] Vector3 cross(const Vector3& a, const Vector3& b) {
    return {
        a.y * b.z - a.z * b.y,
        a.z * b.x - a.x * b.z,
        a.x * b.y - a.y * b.x
    };
}

[[nodiscard]] double dot(const Vector3& a, const Vector3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

[[nodiscard]] double norm(const Vector3& value) {
    return std::hypot(value.x, value.y, value.z);
}

[[nodiscard]] Vector3 divide(const Vector3& value, double scale) {
    return {value.x / scale, value.y / scale, value.z / scale};
}

[[nodiscard]] double determinant(
    const Point3D& p0,
    const Point3D& p1,
    const Point3D& p2,
    const Point3D& p3
) {
    const Vector3 e1 = subtract(p1, p0);
    const Vector3 e2 = subtract(p2, p0);
    const Vector3 e3 = subtract(p3, p0);
    return dot(e1, cross(e2, e3));
}

[[nodiscard]] double edge_length(
    const Point3D& a,
    const Point3D& b
) {
    return norm(subtract(a, b));
}

[[nodiscard]] FaceKey canonical_face(BoundaryFace3D face) {
    std::sort(face.begin(), face.end());
    return face;
}

struct OrientedFace {
    BoundaryFace3D nodes{};
    std::size_t opposite{};
};

[[nodiscard]] std::array<OrientedFace, 4> outward_faces(
    const TetrahedralMesh3D& mesh,
    const Tetrahedron3D& tetrahedron
) {
    std::array<OrientedFace, 4> faces{{
        {{{tetrahedron[1], tetrahedron[2], tetrahedron[3]}}, tetrahedron[0]},
        {{{tetrahedron[0], tetrahedron[3], tetrahedron[2]}}, tetrahedron[1]},
        {{{tetrahedron[0], tetrahedron[1], tetrahedron[3]}}, tetrahedron[2]},
        {{{tetrahedron[0], tetrahedron[2], tetrahedron[1]}}, tetrahedron[3]}
    }};

    for (OrientedFace& face : faces) {
        const Point3D& p0 = mesh.nodes[face.nodes[0]];
        const Point3D& p1 = mesh.nodes[face.nodes[1]];
        const Point3D& p2 = mesh.nodes[face.nodes[2]];
        const Point3D& opposite = mesh.nodes[face.opposite];
        const Vector3 normal = cross(
            subtract(p1, p0), subtract(p2, p0)
        );
        if (dot(normal, subtract(opposite, p0)) > 0.0) {
            std::swap(face.nodes[1], face.nodes[2]);
        }
    }
    return faces;
}

[[nodiscard]] std::array<double, 6> tetrahedron_edge_lengths(
    const TetrahedralMesh3D& mesh,
    const Tetrahedron3D& tetrahedron
) {
    return {{
        edge_length(mesh.nodes[tetrahedron[0]], mesh.nodes[tetrahedron[1]]),
        edge_length(mesh.nodes[tetrahedron[0]], mesh.nodes[tetrahedron[2]]),
        edge_length(mesh.nodes[tetrahedron[0]], mesh.nodes[tetrahedron[3]]),
        edge_length(mesh.nodes[tetrahedron[1]], mesh.nodes[tetrahedron[2]]),
        edge_length(mesh.nodes[tetrahedron[1]], mesh.nodes[tetrahedron[3]]),
        edge_length(mesh.nodes[tetrahedron[2]], mesh.nodes[tetrahedron[3]])
    }};
}

[[nodiscard]] TetrahedronQuality3D evaluate_tetrahedron_quality(
    const TetrahedralMesh3D& mesh,
    const Tetrahedron3D& tetrahedron
) {
    const Point3D& p0 = mesh.nodes[tetrahedron[0]];
    const Point3D& p1 = mesh.nodes[tetrahedron[1]];
    const Point3D& p2 = mesh.nodes[tetrahedron[2]];
    const Point3D& p3 = mesh.nodes[tetrahedron[3]];
    const double det = determinant(p0, p1, p2, p3);
    const double volume = std::abs(det) / 6.0;
    const auto lengths = tetrahedron_edge_lengths(mesh, tetrahedron);

    const double maximum_edge = *std::max_element(lengths.begin(), lengths.end());
    double edge_square_sum = 0.0;
    for (const double length : lengths) {
        const double relative_length = length / maximum_edge;
        edge_square_sum += relative_length * relative_length;
    }
    const auto e1 = divide(subtract(p1, p0), maximum_edge);
    const auto e2 = divide(subtract(p2, p0), maximum_edge);
    const auto e3 = divide(subtract(p3, p0), maximum_edge);
    const double scaled_det = std::abs(dot(e1, cross(e2, e3)));
    const double mean_ratio =
        12.0 * std::pow(scaled_det / 2.0, 2.0 / 3.0) / edge_square_sum;

    const auto faces = outward_faces(mesh, tetrahedron);
    std::array<Vector3, 4> normals{};
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const auto& face = faces[i].nodes;
        const auto& origin = mesh.nodes[face[0]];
        const auto a = divide(subtract(mesh.nodes[face[1]], origin), maximum_edge);
        const auto b = divide(subtract(mesh.nodes[face[2]], origin), maximum_edge);
        normals[i] = cross(a, b);
    }
    double minimum_dihedral = std::acos(-1.0);
    // Interior angle uses the negative outward-normal dot product. The
    // sine numerator is |n_i x n_j| = |det(e1,e2,e3)| * shared_edge_length
    // for scaled tetrahedral edges. This avoids cancellation of the
    // normal cross product near parallel faces and the loss of all small
    // angles when acos rounds its unit-vector dot product to one.
    // Faces i,j omit vertices i,j; their shared edge is the complementary
    // vertex pair. In the lexicographic face-pair loop this is the reversed
    // order of the six edge lengths returned above.
    std::size_t shared_edge = lengths.size();
    for (std::size_t i = 0; i < faces.size(); ++i) {
        for (std::size_t j = i + 1; j < faces.size(); ++j) {
            const double sine_numerator = scaled_det * (lengths[--shared_edge] / maximum_edge);
            const double cosine_numerator = -dot(normals[i], normals[j]);
            minimum_dihedral = std::min(minimum_dihedral,
                std::atan2(sine_numerator, cosine_numerator));
        }
    }

    return {
        det / 6.0,
        volume,
        mean_ratio,
        minimum_dihedral,
        maximum_edge
    };
}

// Both faces have the same three vertex IDs. Cyclic permutations preserve winding.
[[nodiscard]] bool same_winding(const BoundaryFace3D& a, const BoundaryFace3D& b) {
    return a == b || (a[0] == b[1] && a[1] == b[2]) ||
                     (a[0] == b[2] && a[1] == b[0]);
}

struct TopologyBin {
    std::size_t begin{};
    std::size_t end{};
    std::size_t records{};
};

// Equal keys belong to the same least-vertex bin. An unusually large single
// group signals the caller to retain the exact full-staging fallback.
[[nodiscard]] std::vector<TopologyBin> bounded_topology_bins(
    const std::vector<std::size_t>& counts, std::size_t target
) {
    std::vector<TopologyBin> bins;
    std::size_t first=0, records=0;
    for (std::size_t v=0; v<counts.size(); ++v) {
        if (counts[v]>target) return {};
        if (counts[v]>target-records) {
            bins.push_back({first,v,records});
            first=v;
            records=0;
        }
        records+=counts[v];
    }
    if (records>0U) bins.push_back({first,counts.size(),records});
    return bins;
}

template<class Index>
[[nodiscard]] bool validate_tetrahedral_cells(const TetrahedralMesh3D& mesh, std::size_t staging_target) {
    const auto& nodes = mesh.nodes;
    const auto& elements = mesh.elements;
    if (nodes.empty()) {
        throw std::invalid_argument("A 3D tetrahedral mesh must contain nodes.");
    }
    if (elements.empty()) {
        throw std::invalid_argument("A 3D tetrahedral mesh must contain elements.");
    }
    for (const Point3D& node : nodes) {
        if (!std::isfinite(node.x) || !std::isfinite(node.y) ||
            !std::isfinite(node.z)) {
            throw std::invalid_argument("3D mesh node coordinates must be finite.");
        }
    }

    constexpr double degeneracy_factor =
        128.0 * std::numeric_limits<double>::epsilon();
    std::vector<std::array<Index, 4>> canonical_elements;
    const bool bounded=staging_target>0U && elements.size()>staging_target;
    std::vector<std::size_t> counts(bounded ? nodes.size() : 0U, 0U);
    if (!bounded) canonical_elements.reserve(elements.size());
    const auto append_canonical=[&](const Tetrahedron3D& tetrahedron) {
        std::array<Index,4> key{};
        std::transform(tetrahedron.begin(), tetrahedron.end(), key.begin(),
                       [](std::size_t node) { return static_cast<Index>(node); });
        std::sort(key.begin(), key.end());
        canonical_elements.push_back(key);
    };
    std::vector<bool> used(nodes.size(), false);

    for (const Tetrahedron3D& tetrahedron : elements) {
        for (const std::size_t node : tetrahedron) {
            if (node >= nodes.size()) {
                throw std::out_of_range(
                    "Tetrahedron connectivity references a missing node."
                );
            }
            used[node] = true;
        }
        for (std::size_t i = 0; i < 4U; ++i) {
            for (std::size_t j = i + 1U; j < 4U; ++j) {
                if (tetrahedron[i] == tetrahedron[j]) {
                    throw std::invalid_argument(
                        "A tetrahedron cannot repeat a node index."
                    );
                }
            }
        }

        if (bounded) ++counts[*std::min_element(tetrahedron.begin(),tetrahedron.end())];
        else append_canonical(tetrahedron);

        const auto lengths = tetrahedron_edge_lengths(mesh, tetrahedron);
        double maximum_edge = 0.0;
        for (const double length : lengths) {
            maximum_edge = std::max(maximum_edge, length);
        }
        const double maximum_edge_cubed =
            maximum_edge * maximum_edge * maximum_edge;
        const double det = determinant(
            nodes[tetrahedron[0]], nodes[tetrahedron[1]],
            nodes[tetrahedron[2]], nodes[tetrahedron[3]]
        );
        if (!std::isfinite(maximum_edge_cubed) || !std::isfinite(det)) {
            throw std::invalid_argument(
                "Tetrahedron geometry exceeds the supported numeric range."
            );
        }
        if (std::abs(det) / 6.0 == 0.0 ||
            std::abs(det) <= degeneracy_factor * maximum_edge_cubed) {
            throw std::invalid_argument(
                "Mesh contains a degenerate or near-degenerate tetrahedron."
            );
        }

    }
    const auto check_duplicates=[&] {
        std::sort(canonical_elements.begin(), canonical_elements.end());
        if (std::adjacent_find(canonical_elements.begin(), canonical_elements.end()) !=
            canonical_elements.end()) {
            throw std::invalid_argument("Mesh contains a duplicate tetrahedron.");
        }
    };
    if (!bounded) {
        check_duplicates();
    } else {
        const auto bins=bounded_topology_bins(counts,staging_target);
        // Keep counts and key staging from overlapping in memory.
        std::vector<std::size_t>{}.swap(counts);
        if (bins.empty()) {
            canonical_elements.reserve(elements.size());
            for (const auto& tetrahedron:elements) append_canonical(tetrahedron);
            check_duplicates();
        } else {
            canonical_elements.reserve(staging_target);
            for (const auto& bin:bins) {
                canonical_elements.clear();
                for (const auto& tetrahedron:elements) {
                    const auto key=*std::min_element(tetrahedron.begin(),tetrahedron.end());
                    if (bin.begin<=key && key<bin.end) append_canonical(tetrahedron);
                }
                if (canonical_elements.size()!=bin.records) {
                    throw std::logic_error("Incorrect 3D cell staging count.");
                }
                check_duplicates();
            }
        }
    }
    return std::find(used.begin(), used.end(), false) == used.end();
}

[[nodiscard]] std::array<std::size_t,2> two_least_vertices(const Tetrahedron3D& tet) {
    const auto a=std::minmax(tet[0],tet[1]), b=std::minmax(tet[2],tet[3]);
    return a.first < b.first
        ? std::array{a.first,std::min(a.second,b.first)}
        : std::array{b.first,std::min(b.second,a.first)};
}

[[nodiscard]] std::vector<TopologyBin> bounded_face_bins(
    const TetrahedralMesh3D& mesh, std::size_t target
) {
    std::vector<std::size_t> counts(mesh.nodes.size(),0);
    for (const auto& tetrahedron:mesh.elements) {
        const auto least=two_least_vertices(tetrahedron);
        // A tetrahedron's smallest vertex is on three faces; the
        // remaining one contains the second-smallest as its minimum.
        counts[least[0]]+=3U;
        ++counts[least[1]];
    }
    return bounded_topology_bins(counts,target);
}

template<class Index>
[[nodiscard]] std::vector<BoundaryFace3D> validated_boundary_faces(
    const TetrahedralMesh3D& mesh, bool return_boundary, std::size_t topology_target
) {
    // This staging dies before the face staging is allocated.
    const bool all_nodes_used = validate_tetrahedral_cells<Index>(mesh, topology_target);
    struct PackedFace {
        std::array<Index, 3> key;
        // Element order, local face number, then one bit for winding.
        Index code;
    };
    std::vector<PackedFace> faces;
    if (mesh.elements.size() > faces.max_size() / 4U) {
        throw std::length_error("3D mesh face staging exceeds storage limits.");
    }
    const auto count=mesh.elements.size()*4U;
    const auto bins=(topology_target>0U && count>topology_target)
        ? bounded_face_bins(mesh,topology_target) : std::vector<TopologyBin>{};
    faces.reserve(bins.empty() ? count : topology_target);
    std::vector<BoundaryFace3D> boundary;
    const char* first_face_error = nullptr;
    Index first_bad_code = std::numeric_limits<Index>::max();

    const auto scan=[&](std::size_t begin, std::size_t end, std::size_t expected) {
        faces.clear();
        for (std::size_t cell = 0; cell < mesh.elements.size(); ++cell) {
            const auto& tetrahedron=mesh.elements[cell];
            const auto in_bin=[&](std::size_t v) { return begin<=v && v<end; };
            if (!bins.empty()) {
                const auto least=two_least_vertices(tetrahedron);
                if (!in_bin(least[0]) && !in_bin(least[1])) continue;
            }
            const auto outward = outward_faces(mesh, tetrahedron);
            for (std::size_t side = 0; side < outward.size(); ++side) {
                const auto& oriented = outward[side].nodes;
                const auto key = canonical_face(oriented);
                if (!bins.empty() && !in_bin(key[0])) continue;
                const auto winding = static_cast<std::size_t>(same_winding(oriented, key));
                faces.push_back({{static_cast<Index>(key[0]), static_cast<Index>(key[1]),
                                  static_cast<Index>(key[2])},
                                 static_cast<Index>(8U * cell + 2U * side + winding)});
            }
        }
        if (faces.size()!=expected) throw std::logic_error("Incorrect 3D face staging count.");
        std::sort(faces.begin(), faces.end(), [](const auto& a, const auto& b) {
            return a.key != b.key ? a.key < b.key : a.code < b.code;
        });
        for (std::size_t start = 0; start < faces.size();) {
            std::size_t end_match = start + 1U;
            while (end_match < faces.size() && faces[end_match].key == faces[start].key) ++end_match;
            const auto multiplicity = end_match - start;
            const auto first = faces[start].code;
            if (multiplicity == 1U) {
                if (return_boundary) {
                    boundary.push_back(outward_faces(mesh, mesh.elements[first / 8U])[(first / 2U) % 4U].nodes);
                }
            } else {
                const auto second = faces[start+1U].code;
                const bool folded = ((first ^ second) & 1U) == 0U;
                const char* error = folded ? "Tetrahedra occupy the same side of a shared face." :
                    multiplicity > 2U ? "More than two tetrahedra share a face." : nullptr;
                if (error) {
                    const Index code = folded ? second : faces[start+2U].code;
                    if (!first_face_error || code < first_bad_code) {
                        first_face_error = error;
                        first_bad_code = code;
                    }
                }
            }
            start = end_match;
        }
    };
    if (bins.empty()) scan(0,mesh.nodes.size(),count);
    else for (const auto& bin:bins) scan(bin.begin,bin.end,bin.records);
    if (first_face_error) throw std::invalid_argument(first_face_error);
    if (!all_nodes_used) {
        throw std::invalid_argument("Every 3D mesh vertex must belong to a tetrahedron.");
    }
    return boundary;
}

[[nodiscard]] std::vector<BoundaryFace3D> validated_faces(
    const TetrahedralMesh3D& mesh, bool return_boundary, std::size_t topology_target = 0
) {
    // Guard both the vertex narrowing and the packed ordinal arithmetic.
    // Use native indices if the compact representation cannot hold the input.
    constexpr auto max_compact = std::numeric_limits<std::uint32_t>::max();
    if (mesh.nodes.size() <= max_compact && mesh.elements.size() <= max_compact / 8U) {
        return validated_boundary_faces<std::uint32_t>(mesh, return_boundary, topology_target);
    }
    if (mesh.elements.size() > std::numeric_limits<std::size_t>::max() / 8U) {
        throw std::length_error("3D mesh face ordinals exceed storage limits.");
    }
    return validated_boundary_faces<std::size_t>(mesh, return_boundary, topology_target);
}

// Keep staging small on ordinary imported meshes. On extreme meshes allow
// a proportional budget (about one eighth of face records) to limit the
// number of complete scans. An oversized least-vertex group still falls
// back to the exact full sort.
std::size_t mesh_topology_staging_target(const TetrahedralMesh3D& mesh) {
    return std::max(std::size_t{1} << 20U, mesh.elements.size() / 2U);
}

} // namespace

void TetrahedralMesh3D::validate() const {
    static_cast<void>(validated_faces(*this, false));
}

void detail::validate_checkpoint_mesh_3d(const TetrahedralMesh3D& mesh, std::size_t topology_staging_target) {
    static_cast<void>(validated_faces(mesh,false,topology_staging_target));
}

std::vector<BoundaryFace3D> extract_boundary_faces_3d(
    const TetrahedralMesh3D& mesh
) {
    return detail::extract_bounded_boundary_faces_3d(mesh, mesh_topology_staging_target(mesh));
}

std::vector<BoundaryFace3D> detail::extract_bounded_boundary_faces_3d(
    const TetrahedralMesh3D& mesh, std::size_t staging_target
) {
    // Bins cover consecutive minimum-vertex keys. Their ordered scans
    // append the same outward tuples in the same order as a full sort.
    return validated_faces(mesh, true, staging_target);
}

namespace {

MeshQualitySummary3D collect_mesh_quality(
    const TetrahedralMesh3D& mesh, std::vector<TetrahedronQuality3D>* elements
) {
    if (elements) mesh.validate();
    else detail::validate_checkpoint_mesh_3d(mesh, mesh_topology_staging_target(mesh));
    if (elements) elements->reserve(mesh.elements.size());
    MeshQualitySummary3D out;
    double worst_ratio = std::numeric_limits<double>::infinity();
    out.minimum_dihedral_angle = std::acos(-1.0);

    for (std::size_t i = 0; i < mesh.elements.size(); ++i) {
        const auto quality = evaluate_tetrahedron_quality(mesh, mesh.elements[i]);
        if (elements) elements->push_back(quality);
        out.total_volume += quality.volume;
        if (quality.mean_ratio < worst_ratio) {
            worst_ratio = quality.mean_ratio;
            out.worst_element_index = i;
        }
        out.minimum_dihedral_angle = std::min(
            out.minimum_dihedral_angle, quality.minimum_dihedral_angle
        );
    }
    out.minimum_mean_ratio = std::min(1.0, worst_ratio);
    if (!std::isfinite(out.total_volume)) {
        throw std::overflow_error("Total tetrahedral mesh volume overflowed.");
    }
    return out;
}

} // namespace

MeshQualitySummary3D summarize_mesh_quality_3d(const TetrahedralMesh3D& mesh) {
    return collect_mesh_quality(mesh, nullptr);
}

MeshQuality3D evaluate_mesh_quality_3d(const TetrahedralMesh3D& mesh) {
    MeshQuality3D result;
    const auto summary = collect_mesh_quality(mesh, &result.elements);
    result.total_volume = summary.total_volume;
    result.minimum_mean_ratio = summary.minimum_mean_ratio;
    result.minimum_dihedral_angle = summary.minimum_dihedral_angle;
    return result;
}

StructuredBoxMesh3D make_box_mesh_3d(
    const double x_min, const double x_max,
    const double y_min, const double y_max,
    const double z_min, const double z_max,
    const std::size_t elements_x,
    const std::size_t elements_y,
    const std::size_t elements_z
) {
    if (!std::isfinite(x_min) || !std::isfinite(x_max) ||
        !std::isfinite(y_min) || !std::isfinite(y_max) ||
        !std::isfinite(z_min) || !std::isfinite(z_max) ||
        x_max <= x_min || y_max <= y_min || z_max <= z_min) {
        throw std::invalid_argument(
            "Box bounds must be finite and have positive width, height, and depth."
        );
    }
    if (elements_x == 0U || elements_y == 0U || elements_z == 0U) {
        throw std::invalid_argument("Box mesh subdivisions must be positive.");
    }

    const std::size_t maximum = std::numeric_limits<std::size_t>::max();
    if (elements_x == maximum || elements_y == maximum ||
        elements_z == maximum) {
        throw std::length_error("Box mesh dimensions exceed the supported index range.");
    }
    const std::size_t nodes_x = elements_x + 1U;
    const std::size_t nodes_y = elements_y + 1U;
    const std::size_t nodes_z = elements_z + 1U;
    if (nodes_x > maximum / nodes_y ||
        nodes_x * nodes_y > maximum / nodes_z ||
        elements_x > maximum / elements_y ||
        elements_x * elements_y > maximum / elements_z) {
        throw std::length_error("Box mesh size overflows the supported index range.");
    }
    const std::size_t node_count = nodes_x * nodes_y * nodes_z;
    const std::size_t cell_count = elements_x * elements_y * elements_z;
    if (cell_count > maximum / 6U) {
        throw std::length_error("Box tetrahedron count overflows the supported index range.");
    }

    StructuredBoxMesh3D result;
    result.mesh.nodes.reserve(node_count);
    result.mesh.elements.reserve(6U * cell_count);

    const double step_x = (x_max - x_min) / static_cast<double>(elements_x);
    const double step_y = (y_max - y_min) / static_cast<double>(elements_y);
    const double step_z = (z_max - z_min) / static_cast<double>(elements_z);
    for (std::size_t k = 0; k < nodes_z; ++k) {
        for (std::size_t j = 0; j < nodes_y; ++j) {
            for (std::size_t i = 0; i < nodes_x; ++i) {
                const double x = i == elements_x
                    ? x_max : x_min + static_cast<double>(i) * step_x;
                const double y = j == elements_y
                    ? y_max : y_min + static_cast<double>(j) * step_y;
                const double z = k == elements_z
                    ? z_max : z_min + static_cast<double>(k) * step_z;
                result.mesh.nodes.push_back({x, y, z});
            }
        }
    }

    const auto node_id = [nodes_x, nodes_y](
        const std::size_t i,
        const std::size_t j,
        const std::size_t k
    ) {
        return i + nodes_x * (j + nodes_y * k);
    };

    for (std::size_t k = 0; k < elements_z; ++k) {
        for (std::size_t j = 0; j < elements_y; ++j) {
            for (std::size_t i = 0; i < elements_x; ++i) {
                const std::size_t v000 = node_id(i, j, k);
                const std::size_t v100 = node_id(i + 1U, j, k);
                const std::size_t v010 = node_id(i, j + 1U, k);
                const std::size_t v110 = node_id(i + 1U, j + 1U, k);
                const std::size_t v001 = node_id(i, j, k + 1U);
                const std::size_t v101 = node_id(i + 1U, j, k + 1U);
                const std::size_t v011 = node_id(i, j + 1U, k + 1U);
                const std::size_t v111 = node_id(i + 1U, j + 1U, k + 1U);

                const std::array<Tetrahedron3D, 6> local{{
                    {{v000, v100, v110, v111}},
                    {{v000, v110, v010, v111}},
                    {{v000, v010, v011, v111}},
                    {{v000, v011, v001, v111}},
                    {{v000, v001, v101, v111}},
                    {{v000, v101, v100, v111}}
                }};
                for (Tetrahedron3D tetrahedron : local) {
                    const double det = determinant(
                        result.mesh.nodes[tetrahedron[0]],
                        result.mesh.nodes[tetrahedron[1]],
                        result.mesh.nodes[tetrahedron[2]],
                        result.mesh.nodes[tetrahedron[3]]
                    );
                    if (det < 0.0) {
                        std::swap(tetrahedron[2], tetrahedron[3]);
                    }
                    result.mesh.elements.push_back(tetrahedron);
                }
            }
        }
    }

    result.boundary_faces = extract_boundary_faces_3d(result.mesh);
    return result;
}

} // namespace toxal::fem
