#include "toxal/io/thermal_checkpoint_3d.hpp"
#include "../fem/mesh3d_validation.hpp"
#include "thermal_checkpoint_crc64.hpp"
#include "atomic_file.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <system_error>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <string_view>

namespace toxal::io {
namespace {

using detail::CheckpointCrc64;

// Isolate the payload's locale as well as the caller's formatting flags:
// imbue() may notify a stream buffer, so never imbue the caller's buffer.
class CheckpointOutputBuffer final : public std::streambuf {
public:
    explicit CheckpointOutputBuffer(std::streambuf& sink) : sink_(sink) {
        reset();
    }
protected:
    int_type overflow(int_type value) override {
        if (flush_pending() != 0) return traits_type::eof();
        if (!traits_type::eq_int_type(value, traits_type::eof())) {
            *pptr() = traits_type::to_char_type(value);
            pbump(1);
        }
        return traits_type::not_eof(value);
    }

    int sync() override { return flush_pending(); }

private:
    void reset() {
        setp(chunk_.data(), chunk_.data() + chunk_.size());
    }

    int flush_pending() {
        const auto size = static_cast<std::streamsize>(pptr() - pbase());
        if (size != 0 && sink_.sputn(pbase(), size) != size) return -1;
        reset();
        return 0;
    }

    std::streambuf& sink_;
    std::array<char, 64U * 1024U> chunk_;
};

// Native v1's canonical fields are all far shorter than this. Bound each
// extraction and retain the same small buffer between its many reads.
// std::string still preserves embedded NULs for the full from_chars check.
class CheckpointTokenReader {
public:
    explicit CheckpointTokenReader(std::istream& input) : input_(input) {
        token_.reserve(max_token_bytes + 1U);
    }

    void expect(const char* label, std::string_view legacy = {}) {
        if (!take() || (token_ != label && token_ != legacy)) {
            throw std::invalid_argument(std::string("Invalid 3D thermal checkpoint: expected ") + label);
        }
    }

    template<typename T>
    T value(const char* description) {
        if (!take()) {
            throw std::invalid_argument(
                std::string("Invalid 3D thermal checkpoint: cannot read ") + description);
        }
        T parsed{};
        const auto result = std::from_chars(
            token_.data(), token_.data() + token_.size(), parsed);
        if (result.ec != std::errc{} || result.ptr != token_.data() + token_.size()) {
            throw std::invalid_argument(
                std::string("Invalid 3D thermal checkpoint: cannot read ") + description);
        }
        return parsed;
    }

    [[nodiscard]] std::uint64_t checksum() {
        if (!take() || token_.size()!=16U) {
            throw std::invalid_argument("Invalid 3D thermal checkpoint CRC-64 field.");
        }
        std::uint64_t parsed{};
        const auto result = std::from_chars(
            token_.data(), token_.data()+token_.size(), parsed, 16);
        if (result.ec!=std::errc{} || result.ptr!=token_.data()+token_.size()) {
            throw std::invalid_argument("Invalid 3D thermal checkpoint CRC-64 field.");
        }
        return parsed;
    }

private:
    [[nodiscard]] bool take() {
        constexpr auto limit = static_cast<std::streamsize>(max_token_bytes + 1U);
        if (input_.width() <= 0 || input_.width() > limit) {
            input_.width(limit);
        }
        if (!(input_ >> token_)) return false;
        if (token_.size() > max_token_bytes) {
            throw std::invalid_argument("Invalid 3D thermal checkpoint: token exceeds 128 bytes.");
        }
        return true;
    }

    static constexpr std::size_t max_token_bytes = 128U;
    std::istream& input_;
    std::string token_;
};

void check_finite(double input, const char* description) {
    if (!std::isfinite(input)) {
        throw std::invalid_argument(std::string("Non-finite 3D thermal checkpoint ") + description);
    }
}

template<bool checksummed>
void write_checkpoint(
    std::ostream& output,
    const fem::TetrahedralMesh3D& mesh,
    double time,
    const std::vector<double>& temperature
) {
    fem::detail::validate_checkpoint_mesh_3d(mesh);
    check_finite(time, "time");
    if (temperature.size() != mesh.nodes.size()) {
        throw std::invalid_argument("3D thermal checkpoint temperature count must match mesh nodes.");
    }
    for (double temperature_value : temperature) {
        check_finite(temperature_value, "temperature");
    }
    if (!output.good()) {
        throw std::runtime_error("3D thermal checkpoint output stream is not writable.");
    }

    // Input validation has finished. Keep the canonical number formatting
    // separate from the caller's flags, but send bytes directly to its sink.
    // A file-level atomic replacement still belongs to the caller.
    std::ostream::sentry ready(output);
    if (!ready) {
        throw std::runtime_error("3D thermal checkpoint output stream is not writable.");
    }
    CheckpointOutputBuffer buffer(*output.rdbuf());
    std::ostream payload(&buffer);
    payload.imbue(std::locale::classic());
    payload << std::setprecision(std::numeric_limits<double>::max_digits10);
    CheckpointCrc64 crc;
    constexpr unsigned version = checksummed ? 2U : 1U;
    payload << "TOXAL_THERMAL_CHECKPOINT_3D " << version << '\n';
    if constexpr (checksummed) {
        crc.add_word(version);
        crc.add_double(time);
        crc.add_word(mesh.nodes.size());
    }
    payload << "time " << time << '\n';
    payload << "nodes " << mesh.nodes.size() << '\n';
    for (const auto& node : mesh.nodes) {
        payload << node.x << ' ' << node.y << ' ' << node.z << '\n';
        if constexpr (checksummed) {
            crc.add_double(node.x); crc.add_double(node.y); crc.add_double(node.z);
        }
        if (!payload) break;
    }
    payload << "elements " << mesh.elements.size() << '\n';
    if constexpr (checksummed) crc.add_word(mesh.elements.size());
    for (const auto& element : mesh.elements) {
        if (!payload) break;
        payload << element[0] << ' ' << element[1] << ' '
                << element[2] << ' ' << element[3] << '\n';
        if constexpr (checksummed) for (auto index : element) crc.add_word(index);
    }
    payload << "temperature " << temperature.size() << '\n';
    if constexpr (checksummed) crc.add_word(temperature.size());
    for (double temperature_value : temperature) {
        if (!payload) break;
        payload << temperature_value << '\n';
        if constexpr (checksummed) crc.add_double(temperature_value);
    }
    if constexpr (checksummed) {
        payload << "crc64 " << std::hex << std::setfill('0') << std::setw(16)
                << crc.value() << '\n';
    }
    payload << "end\n";
    payload.flush();
    if (!payload) {
        output.setstate(std::ios::badbit);
        throw std::runtime_error("Failed to write 3D thermal checkpoint.");
    }
}

struct PublicationWitness {
    double time;
    const std::vector<double>& temperature;
};

bool same_double_bits(double lhs, double rhs) {
    return std::bit_cast<std::uint64_t>(lhs) == std::bit_cast<std::uint64_t>(rhs);
}

TransientHeatCheckpoint3D read_checkpoint(
    std::istream& input, const fem::TetrahedralMesh3D& expected_mesh, bool require_checksum,
    const PublicationWitness* expected = nullptr
) {
    fem::detail::validate_checkpoint_mesh_3d(expected_mesh);
    CheckpointTokenReader reader(input);
    reader.expect("TOXAL_THERMAL_CHECKPOINT_3D", "\x4e\x4f\x56\x41_THERMAL_CHECKPOINT_3D");
    const auto version = reader.value<unsigned>("version");
    if (version!=1U && version!=2U) {
        throw std::invalid_argument("Unsupported 3D thermal checkpoint version.");
    }
    const bool checksummed = version==2U;
    if (require_checksum && !checksummed) {
        throw std::invalid_argument("Verified 3D thermal checkpoint requires v2 CRC-64.");
    }
    CheckpointCrc64 crc;
    if (checksummed) crc.add_word(version);
    reader.expect("time");
    TransientHeatCheckpoint3D checkpoint;
    checkpoint.time = reader.value<double>("time");
    check_finite(checkpoint.time, "time");
    if (expected && !same_double_bits(checkpoint.time, expected->time)) {
        throw std::runtime_error("3D thermal checkpoint read-back time mismatch.");
    }
    if (checksummed) crc.add_double(checkpoint.time);

    reader.expect("nodes");
    if (reader.value<std::size_t>("node count") != expected_mesh.nodes.size()) {
        throw std::invalid_argument("3D thermal checkpoint mesh node count mismatch.");
    }
    if (checksummed) crc.add_word(expected_mesh.nodes.size());
    for (const auto& node : expected_mesh.nodes) {
        const double x = reader.value<double>("node x");
        const double y = reader.value<double>("node y");
        const double z = reader.value<double>("node z");
        check_finite(x, "node coordinate");
        check_finite(y, "node coordinate");
        check_finite(z, "node coordinate");
        if (x != node.x || y != node.y || z != node.z) {
            throw std::invalid_argument("3D thermal checkpoint mesh coordinates mismatch.");
        }
        if (checksummed) {
            crc.add_double(x); crc.add_double(y); crc.add_double(z);
        }
    }

    reader.expect("elements");
    if (reader.value<std::size_t>("element count") != expected_mesh.elements.size()) {
        throw std::invalid_argument("3D thermal checkpoint mesh element count mismatch.");
    }
    if (checksummed) crc.add_word(expected_mesh.elements.size());
    for (const auto& element : expected_mesh.elements) {
        for (std::size_t vertex = 0; vertex < element.size(); ++vertex) {
            const auto index = reader.value<std::size_t>("element vertex");
            if (index != element[vertex]) {
                throw std::invalid_argument("3D thermal checkpoint mesh connectivity mismatch.");
            }
            if (checksummed) crc.add_word(index);
        }
    }

    reader.expect("temperature");
    if (reader.value<std::size_t>("temperature count") != expected_mesh.nodes.size()) {
        throw std::invalid_argument("3D thermal checkpoint nodal temperature count mismatch.");
    }
    if (checksummed) crc.add_word(expected_mesh.nodes.size());
    if (!expected) checkpoint.temperature.reserve(expected_mesh.nodes.size());
    for (std::size_t node = 0; node < expected_mesh.nodes.size(); ++node) {
        const double temperature = reader.value<double>("nodal temperature");
        check_finite(temperature, "temperature");
        if (!expected) {
            checkpoint.temperature.push_back(temperature);
        } else if (!same_double_bits(temperature, expected->temperature[node])) {
            throw std::runtime_error("3D thermal checkpoint read-back temperature mismatch.");
        }
        if (checksummed) crc.add_double(temperature);
    }

    if (checksummed) {
        reader.expect("crc64");
        if (reader.checksum() != crc.value()) {
            throw std::invalid_argument("3D thermal checkpoint CRC-64 mismatch.");
        }
    }
    reader.expect("end");
    input >> std::ws;
    if (input.peek() != std::char_traits<char>::eof()) {
        throw std::invalid_argument("3D thermal checkpoint has trailing data.");
    }
    if (input.bad()) {
        throw std::runtime_error("Failed while reading 3D thermal checkpoint.");
    }
    return checkpoint;
}

} // namespace

void write_transient_heat_checkpoint_3d(
    std::ostream& output, const fem::TetrahedralMesh3D& mesh,
    double time, const std::vector<double>& temperature
) {
    write_checkpoint<false>(output,mesh,time,temperature);
}

void write_checksummed_transient_heat_checkpoint_3d(
    std::ostream& output, const fem::TetrahedralMesh3D& mesh,
    double time, const std::vector<double>& temperature
) {
    write_checkpoint<true>(output,mesh,time,temperature);
}

TransientHeatCheckpoint3D read_transient_heat_checkpoint_3d(
    std::istream& input, const fem::TetrahedralMesh3D& expected_mesh
) {
    return read_checkpoint(input,expected_mesh,false);
}

TransientHeatCheckpoint3D read_verified_transient_heat_checkpoint_3d(
    std::istream& input, const fem::TetrahedralMesh3D& expected_mesh
) {
    return read_checkpoint(input,expected_mesh,true);
}

void save_checksummed_transient_heat_checkpoint_file_3d(
    const std::filesystem::path& destination, const fem::TetrahedralMesh3D& mesh,
    double time, const std::vector<double>& temperature
) {
    const PublicationWitness witness{time, temperature};
    detail::write_atomic_file(destination, [&](std::ostream& output) {
        write_checksummed_transient_heat_checkpoint_3d(output, mesh, time, temperature);
    }, [&](const std::filesystem::path& staged) {
        std::ifstream input(staged, std::ios::binary);
        if (!input) throw std::runtime_error("Cannot reopen staged 3D thermal checkpoint.");
        // The writer already validated the count. The reader checks the mesh,
        // exact field, CRC and end marker without allocating another field.
        static_cast<void>(read_checkpoint(input, mesh, true, &witness));
    });
}

TransientHeatCheckpoint3D load_verified_transient_heat_checkpoint_file_3d(
    const std::filesystem::path& source, const fem::TetrahedralMesh3D& expected_mesh
) {
    std::ifstream input(source, std::ios::binary);
    if (!input) throw std::runtime_error("Cannot open 3D thermal checkpoint file.");
    return read_verified_transient_heat_checkpoint_3d(input, expected_mesh);
}

} // namespace toxal::io
