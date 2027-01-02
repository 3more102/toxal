#include "gmsh22_tetrahedral_internal.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <istream>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace toxal::io {
namespace {

using FaceKey = std::array<std::size_t, 3>;

void read_line(std::istream& input, std::string& line) {
    if (!std::getline(input, line, '\n')) {
        throw std::invalid_argument("Unexpected end of Gmsh MSH 2.2 file.");
    }
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
}
[[nodiscard]] std::string line_or_throw(std::istream& input) {
    std::string line;
    read_line(input, line);
    return line;
}

void expect_line(std::istream& input, const char* expected) {
    if (line_or_throw(input) != expected) {
        throw std::invalid_argument(
            std::string("Expected Gmsh section marker: ") + expected
        );
    }
}

// Match classic-locale ASCII whitespace without streams, token copies
// or a fresh allocation for every mesh row. Views are local to one row.
void words(std::string_view line, std::vector<std::string_view>& result) {
    constexpr std::string_view whitespace = " \t\r\n\f\v";
    result.clear();
    auto start = line.find_first_not_of(whitespace);
    while (start != std::string_view::npos) {
        const auto end = line.find_first_of(whitespace, start);
        result.push_back(line.substr(start, end == std::string_view::npos ? end : end - start));
        if (end == std::string_view::npos) break;
        start = line.find_first_not_of(whitespace, end);
    }
}

[[nodiscard]] std::uint64_t positive_integer(const std::string_view token) {
    std::uint64_t result{};
    const auto converted = std::from_chars(
        token.data(), token.data() + token.size(), result
    );
    if (converted.ec != std::errc{} ||
        converted.ptr != token.data() + token.size() || result == 0) {
        throw std::invalid_argument("Invalid positive Gmsh integer.");
    }
    return result;
}

[[nodiscard]] std::size_t count_integer(const std::string_view token) {
    std::uint64_t result{};
    const auto converted = std::from_chars(
        token.data(), token.data() + token.size(), result
    );
    if (converted.ec != std::errc{} ||
        converted.ptr != token.data() + token.size() ||
        result > std::numeric_limits<std::size_t>::max()) {
        throw std::invalid_argument("Invalid Gmsh count or node index.");
    }
    return static_cast<std::size_t>(result);
}

[[nodiscard]] int signed_tag(const std::string_view token) {
    int result{};
    const auto converted = std::from_chars(
        token.data(), token.data() + token.size(), result
    );
    if (converted.ec != std::errc{} ||
        converted.ptr != token.data() + token.size()) {
        throw std::invalid_argument("Invalid Gmsh element tag.");
    }
    return result;
}

// A completely parsed decimal can be out of range at either end. Compare its
// magnitude with one without doing floating-point arithmetic or using a locale.
[[nodiscard]] bool magnitude_below_one(const std::string_view decimal) {
    const auto exponent_pos = decimal.find_first_of("eE");
    const auto significand = decimal.substr(0, exponent_pos);
    const auto first_digit = significand.find_first_of("123456789");
    if (first_digit == std::string_view::npos) return true;

    const auto dot = significand.find('.');
    const auto point = dot == std::string_view::npos ? significand.size() : dot;
    const bool fractional = first_digit > point;
    if (exponent_pos == std::string_view::npos) return fractional;

    auto exponent = decimal.substr(exponent_pos + 1U);
    const bool negative = exponent.starts_with('-');
    if (negative || exponent.starts_with('+')) exponent.remove_prefix(1);

    // The range-error path of floating from_chars has already checked syntax.
    std::size_t scale{};
    const auto parsed =
        std::from_chars(exponent.data(), exponent.data() + exponent.size(), scale);
    if (parsed.ec == std::errc::result_out_of_range) {
        // An exponent larger than size_t cannot be offset by token length.
        return negative;
    }
    if (fractional) return negative || scale < first_digit - point;
    return negative && scale > point - first_digit - 1U;
}

[[nodiscard]] double finite_coordinate(const std::string_view token) {
    auto digits = token;
    if (digits.starts_with('+')) {
        digits.remove_prefix(1);
        if (digits.empty() || digits.starts_with('-') || digits.starts_with('+')) {
            throw std::invalid_argument("Invalid Gmsh node coordinate.");
        }
    }
    double result{};
    const auto end = digits.data() + digits.size();
    const auto converted = std::from_chars(digits.data(), end, result, std::chars_format::general);
    if (converted.ec == std::errc{} && converted.ptr == end && std::isfinite(result)) {
        return result;
    }
    // Match the established signed-zero semantics for extreme underflow
    // without relying on whether a library's stream extraction sets failbit.
    if (converted.ec == std::errc::result_out_of_range && converted.ptr == end &&
        magnitude_below_one(digits)) {
        return std::copysign(0., digits.front() == '-' ? -1. : 1.);
    }
    throw std::invalid_argument("Invalid Gmsh node coordinate.");
}

[[nodiscard]] std::size_t single_count(std::istream& input) {
    const auto line = line_or_throw(input);
    std::vector<std::string_view> data;
    words(line, data);
    if (data.size() != 1U) {
        throw std::invalid_argument("Invalid Gmsh section count.");
    }
    return count_integer(data[0]);
}

[[nodiscard]] FaceKey canonical_face(FaceKey face) {
    std::sort(face.begin(), face.end());
    return face;
}

} // namespace

GmshTetrahedralMesh3D read_gmsh22_tetrahedra(std::istream& input) {
    expect_line(input, "$MeshFormat");
    return detail::read_gmsh22_after_format_line(input, line_or_throw(input));
}

GmshTetrahedralMesh3D read_gmsh22_tetrahedra(
    std::istream& input, std::vector<GmshInteriorInterface3D>& interfaces
) {
    expect_line(input, "$MeshFormat");
    return detail::read_gmsh22_after_format_line(input, line_or_throw(input), &interfaces);
}

GmshTetrahedralMesh3D detail::read_gmsh22_after_format_line(
    std::istream& input, std::string_view format_line,
    std::vector<GmshInteriorInterface3D>* interfaces
) {
    std::vector<std::string_view> format;
    words(format_line, format);
    if (format.size() != 3U || format[0] != "2.2" ||
        format[1] != "0" || format[2] != "8") {
        throw std::invalid_argument("Only ASCII Gmsh MSH 2.2 with 8-byte doubles is supported.");
    }
    expect_line(input, "$EndMeshFormat");

    GmshTetrahedralMesh3D result;
    std::string section = line_or_throw(input);
    if (section == "$PhysicalNames") {
        const std::size_t n = single_count(input);
        std::map<std::pair<int, std::string>, int> dimension_names;
        for (std::size_t i = 0; i < n; ++i) {
            std::istringstream entry(line_or_throw(input));
            entry.imbue(std::locale::classic());
            int dimension = -1;
            int tag = 0;
            std::string name;
            if (!(entry >> dimension >> tag)) {
                throw std::invalid_argument("Invalid Gmsh physical group dimension or tag.");
            }
            entry >> std::ws;
            if (entry.peek() != '"') {
                throw std::invalid_argument("Gmsh physical group name must be quoted.");
            }
            if (!(entry >> std::quoted(name)) || name.empty()) {
                throw std::invalid_argument("Invalid Gmsh physical group name.");
            }
            entry >> std::ws;
            if (!entry.eof() || dimension < 0 || dimension > 3 || tag <= 0) {
                throw std::invalid_argument("Invalid Gmsh physical group record.");
            }
            if (!result.physical_names.emplace(std::make_pair(dimension, tag), name).second) {
                throw std::invalid_argument("Duplicate Gmsh physical group dimension and tag.");
            }
            if (const auto [first, inserted] = dimension_names.try_emplace({dimension, name}, tag);
                !inserted) {
                throw std::invalid_argument(
                    "Ambiguous Gmsh physical group name within one dimension: dimension " +
                    std::to_string(dimension) + ", tags " + std::to_string(first->second) +
                    " and " + std::to_string(tag) + ". Give these groups distinct names.");
            }
        }
        expect_line(input, "$EndPhysicalNames");
        section = line_or_throw(input);
    }
    if (section != "$Nodes") {
        throw std::invalid_argument("Expected $Nodes in Gmsh MSH 2.2 file.");
    }

    std::map<std::uint64_t, std::size_t> ids;
    const std::size_t node_count = single_count(input);
    std::string row;
    std::vector<std::string_view> data;
    data.reserve(12);
    for (std::size_t i = 0; i < node_count; ++i) {
        read_line(input, row);
        words(row, data);
        if (data.size() != 4U) {
            throw std::invalid_argument("Gmsh node record must contain ID and three coordinates.");
        }
        const auto id = positive_integer(data[0]);
        if (!ids.emplace(id, result.mesh.nodes.size()).second) {
            throw std::invalid_argument("Duplicate Gmsh node ID.");
        }
        result.mesh.nodes.push_back({
            finite_coordinate(data[1]),
            finite_coordinate(data[2]),
            finite_coordinate(data[3])
        });
    }
    expect_line(input, "$EndNodes");
    expect_line(input, "$Elements");

    const std::size_t element_count = single_count(input);
    std::set<std::uint64_t> element_ids;
    std::map<FaceKey, int> boundary_tags;
    for (std::size_t i = 0; i < element_count; ++i) {
        read_line(input, row);
        words(row, data);
        if (data.size() < 3U) {
            throw std::invalid_argument("Incomplete Gmsh element record.");
        }
        const auto element_id = positive_integer(data[0]);
        if (!element_ids.insert(element_id).second) {
            throw std::invalid_argument("Duplicate Gmsh element ID.");
        }
        const std::size_t type = count_integer(data[1]);
        const std::size_t tag_count = count_integer(data[2]);
        if (tag_count > data.size() - 3U) {
            throw std::invalid_argument("Incomplete Gmsh element tags.");
        }
        std::size_t nodes_per_element{};
        switch (type) {
        case 1U: nodes_per_element = 2U; break; // lower-dimensional line
        case 2U: nodes_per_element = 3U; break; // boundary triangle
        case 4U: nodes_per_element = 4U; break; // P1 tetrahedron
        case 15U: nodes_per_element = 1U; break; // geometric point
        default:
            throw std::invalid_argument("Unsupported Gmsh element type (linear tetrahedra only).");
        }
        if (data.size() - 3U - tag_count != nodes_per_element) {
            throw std::invalid_argument("Incorrect Gmsh element node count.");
        }
        int physical_tag = 0;
        for (std::size_t j = 0; j < tag_count; ++j) {
            const int parsed_tag = signed_tag(data[3U + j]);
            if (j == 0U) {
                if (parsed_tag < 0) {
                    throw std::invalid_argument("Gmsh physical group tags must be nonnegative.");
                }
                physical_tag = parsed_tag;
            }
        }
        std::array<std::size_t, 4> vertices{};
        for (std::size_t j = 0; j < nodes_per_element; ++j) {
            const auto id = positive_integer(data[3U + tag_count + j]);
            const auto node = ids.find(id);
            if (node == ids.end()) {
                throw std::invalid_argument("Gmsh element references an undefined node.");
            }
            vertices[j] = node->second;
        }
        if (type == 4U) {
            result.mesh.elements.push_back({
                vertices[0], vertices[1], vertices[2], vertices[3]
            });
            result.volume_physical_tags.push_back(physical_tag);
        } else if (type == 2U) {
            const FaceKey face = canonical_face({
                vertices[0], vertices[1], vertices[2]
            });
            if (face[0] == face[1] || face[1] == face[2]) {
                throw std::invalid_argument("Repeated node in Gmsh boundary triangle.");
            }
            if (!boundary_tags.emplace(face, physical_tag).second) {
                throw std::invalid_argument("Duplicate Gmsh boundary triangle.");
            }
        }
    }
    expect_line(input, "$EndElements");
    std::string trailing;
    while (std::getline(input, trailing, '\n')) {
        if (trailing.find_first_not_of(" \t\r") != std::string::npos) {
            throw std::invalid_argument("Unexpected data after $EndElements.");
        }
    }

    if (input.bad()) {
        throw std::invalid_argument("Could not read Gmsh mesh stream.");
    }
    // Extraction validates the complete tetrahedral topology in the same pass.
    result.exterior_faces = fem::extract_boundary_faces_3d(result.mesh);
    result.exterior_physical_tags.reserve(result.exterior_faces.size());
    for (const fem::BoundaryFace3D& face : result.exterior_faces) {
        const FaceKey key = canonical_face(face);
        const auto found = boundary_tags.find(key);
        if (found == boundary_tags.end()) {
            result.exterior_physical_tags.push_back(0);
        } else {
            result.exterior_physical_tags.push_back(found->second);
            boundary_tags.erase(found);
        }
    }
    if (!interfaces && !boundary_tags.empty()) {
        throw std::invalid_argument("Gmsh triangle is not an exterior tetrahedral face.");
    }
    if (interfaces) {
        std::vector<GmshInteriorInterface3D> staged;
        if (!boundary_tags.empty()) {
            // Topology was fully validated by exterior extraction. Only input
            // triangles remaining after exterior matching require owner lookup.
            struct Owners { std::array<std::size_t, 2> cells{}; unsigned count{}; };
            std::map<FaceKey, Owners> owners;
            for (const auto& [face, physical] : boundary_tags) {
                static_cast<void>(physical);
                owners.try_emplace(face);
            }
            for (std::size_t cell = 0; cell < result.mesh.elements.size(); ++cell) {
                const auto& tet = result.mesh.elements[cell];
                for (std::size_t omitted = 0; omitted < 4U; ++omitted) {
                    FaceKey face{};
                    std::size_t at = 0;
                    for (std::size_t j = 0; j < 4U; ++j) {
                        if (j != omitted) face[at++] = tet[j];
                    }
                    const auto found = owners.find(canonical_face(face));
                    if (found == owners.end()) continue;
                    auto& entry = found->second;
                    if (entry.count >= 2U)
                        throw std::logic_error("Validated mesh has more than two interface owners.");
                    entry.cells[entry.count++] = cell;
                }
            }
            staged.reserve(owners.size());
            for (const auto& [face, entry] : owners) {
                if (entry.count != 2U) {
                    throw std::invalid_argument("Gmsh triangle is neither an exterior nor a conforming interior tetrahedral face.");
                }
                staged.push_back({face, entry.cells, boundary_tags.at(face)});
            }
        }
        *interfaces = std::move(staged);
    }
    return result;
}

} // namespace toxal::io
