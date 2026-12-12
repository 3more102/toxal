#include "toxal/fem/tagged_boundary_flux_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <unordered_map>
#include <stdexcept>

namespace toxal::fem {
namespace {

struct Owner {
    std::size_t cell{};
    std::size_t opposite{};
    unsigned count{};
};

struct FaceHash {
    std::size_t operator()(const BoundaryFace3D& face) const noexcept {
        std::size_t hash{};
        for (const auto vertex : face) {
            hash ^= vertex + std::size_t{0x9e3779b9U} + (hash << 6U) + (hash >> 2U);
        }
        return hash;
    }
};

struct Totals {
    std::size_t faces{};
    long double area{};
    long double rate{};
};

BoundaryFace3D face_key(BoundaryFace3D face) {
    std::sort(face.begin(), face.end());
    return face;
}

[[nodiscard]] double finite_double(long double value) {
    if (!std::isfinite(value) ||
        std::abs(value) > static_cast<long double>(std::numeric_limits<double>::max())) {
        throw std::overflow_error("Boundary heat-flow diagnostic is outside finite double range.");
    }
    return static_cast<double>(value);
}

} // namespace

std::vector<TaggedBoundaryFlux3D> evaluate_tagged_boundary_flux_3d(
    const TetrahedralMesh3D& mesh,
    const std::span<const BoundaryFace3D> exterior_faces,
    const std::span<const int> physical_tags,
    const std::span<const P1TetrahedralFlux3D> cell_fields
) {
    mesh.validate();
    if (exterior_faces.size() != physical_tags.size()) {
        throw std::invalid_argument("Every boundary face needs exactly one physical tag.");
    }
    if (cell_fields.size() != mesh.elements.size()) {
        throw std::invalid_argument("Boundary flux requires one P1 flux per tetrahedron.");
    }
    for (const auto& field : cell_fields) {
        if (!std::isfinite(field.flux.x) || !std::isfinite(field.flux.y) ||
            !std::isfinite(field.flux.z)) {
            throw std::invalid_argument("Boundary flux vectors must be finite.");
        }
    }

    // Index just the requested faces. The mesh is already validated, but
    // we still count owners of each requested face to reject interior faces.
    // Retain the first owner's opposite vertex to orient each area vector.
    std::unordered_map<BoundaryFace3D, Owner, FaceHash> owners;
    owners.reserve(exterior_faces.size());
    for (std::size_t index = 0; index < exterior_faces.size(); ++index) {
        if (physical_tags[index] < 0) {
            throw std::invalid_argument("Boundary physical tags must be nonnegative.");
        }
        const auto face = face_key(exterior_faces[index]);
        if (face[0] == face[1] || face[1] == face[2] ||
            face[2] >= mesh.nodes.size()) {
            throw std::invalid_argument("Invalid boundary triangle vertex indices.");
        }
        if (!owners.try_emplace(face).second) {
            throw std::invalid_argument("Duplicate exterior face in boundary flux report.");
        }
    }

    if (owners.empty()) return {};
    for (std::size_t cell = 0; cell < mesh.elements.size(); ++cell) {
        const auto& tetra = mesh.elements[cell];
        for (std::size_t omitted = 0; omitted < tetra.size(); ++omitted) {
            BoundaryFace3D face{};
            std::size_t at = 0;
            for (std::size_t j = 0; j < tetra.size(); ++j) {
                if (j != omitted) face[at++] = tetra[j];
            }
            if (auto it = owners.find(face_key(face)); it != owners.end()) {
                auto& owner = it->second;
                if (owner.count == 0) {
                    owner.cell = cell;
                    owner.opposite = tetra[omitted];
                }
                ++owner.count;
            }
        }
    }

    std::map<int, Totals> totals;
    // Preserve the caller's reduction order; hash iteration never affects results.
    for (std::size_t index = 0; index < exterior_faces.size(); ++index) {
        const int tag = physical_tags[index];
        const auto face = face_key(exterior_faces[index]);
        const auto& owner = owners.at(face);
        if (owner.count != 1U) {
            throw std::invalid_argument("Boundary heat-flow face is not an exterior mesh face.");
        }

        const auto& a = mesh.nodes[face[0]];
        const auto& b = mesh.nodes[face[1]];
        const auto& c = mesh.nodes[face[2]];
        const auto& other = mesh.nodes[owner.opposite];
        const std::array<long double, 3> ab{
            static_cast<long double>(b.x) - a.x,
            static_cast<long double>(b.y) - a.y,
            static_cast<long double>(b.z) - a.z
        };
        const std::array<long double, 3> ac{
            static_cast<long double>(c.x) - a.x,
            static_cast<long double>(c.y) - a.y,
            static_cast<long double>(c.z) - a.z
        };
        // Vector magnitude is the triangle's area; initial direction depends
        // on the sorted vertex winding, then is flipped away from the tetra.
        std::array<long double, 3> area_vector{
            (ab[1] * ac[2] - ab[2] * ac[1]) / 2,
            (ab[2] * ac[0] - ab[0] * ac[2]) / 2,
            (ab[0] * ac[1] - ab[1] * ac[0]) / 2
        };
        const long double inward =
            area_vector[0] * (static_cast<long double>(other.x) - a.x) +
            area_vector[1] * (static_cast<long double>(other.y) - a.y) +
            area_vector[2] * (static_cast<long double>(other.z) - a.z);
        if (!std::isfinite(inward) || inward == 0) {
            throw std::overflow_error("Boundary face orientation is not representable.");
        }
        if (inward > 0) {
            for (auto& component : area_vector) component = -component;
        }

        const long double area = std::hypot(
            area_vector[0], area_vector[1], area_vector[2]
        );
        const auto& flux = cell_fields[owner.cell].flux;
        const long double rate =
            area_vector[0] * flux.x + area_vector[1] * flux.y +
            area_vector[2] * flux.z;
        if (!std::isfinite(area) || !std::isfinite(rate) || !(area > 0)) {
            throw std::overflow_error("Boundary face area or heat rate is non-finite.");
        }
        auto& group = totals[tag];
        ++group.faces;
        group.area += area;
        group.rate += rate;
    }

    std::vector<TaggedBoundaryFlux3D> result;
    result.reserve(totals.size());
    for (const auto& [tag, value] : totals) {
        result.push_back({tag, value.faces,
                          finite_double(value.area), finite_double(value.rate)});
    }
    return result;
}

} // namespace toxal::fem
