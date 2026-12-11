#include "toxal/io/adaptive_nonlinear_heat_checkpoint_3d.hpp"
#include "toxal/io/thermal_checkpoint_3d.hpp"
#include "../fem/mesh3d_validation.hpp"
#include "thermal_checkpoint_crc64.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <istream>
#include <limits>
#include <locale>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace toxal::io {
namespace {
using State = fem::NonlinearHeatControllerState3D;
constexpr std::string_view tag = "TOXAL_ADAPTIVE_NONLINEAR_HEAT_3D";
constexpr std::uint64_t version = 1;
static_assert(sizeof(std::size_t) <= sizeof(std::uint64_t));

void validate_scalars(const State& s) {
    if (!std::isfinite(s.time) || s.time < 0 ||
        !std::isfinite(s.next_step) || !(s.next_step > 0) ||
        s.rejected_steps > std::numeric_limits<std::size_t>::max() - s.accepted_steps) {
        throw std::invalid_argument("Invalid adaptive thermal controller checkpoint state.");
    }
}

std::uint64_t checksum(const State& s, std::uint64_t case_id) noexcept {
    detail::CheckpointCrc64 crc;
    crc.add_word(version);
    crc.add_word(case_id);
    crc.add_double(s.time);
    crc.add_double(s.next_step);
    crc.add_word(s.accepted_steps);
    crc.add_word(s.rejected_steps);
    crc.add_word(s.temperature.size());
    for (double t : s.temperature) crc.add_double(t);
    return crc.value();
}

template<class T>
T value(std::istringstream& row, int base = 10) {
    std::string token;
    if (!(row >> token)) throw std::invalid_argument("Missing adaptive thermal checkpoint field.");
    T parsed{};
    const auto end = token.data()+token.size();
    std::from_chars_result result;
    if constexpr (std::is_integral_v<T>) {
        if (base == 16 && token.size() != 16)
            throw std::invalid_argument("Invalid adaptive thermal checkpoint CRC-64 field.");
        result = std::from_chars(token.data(),end,parsed,base);
    } else {
        result = std::from_chars(token.data(),end,parsed);
    }
    if (result.ec != std::errc{} || result.ptr != end) {
        throw std::invalid_argument("Invalid adaptive thermal checkpoint field.");
    }
    return parsed;
}
}

void write_adaptive_nonlinear_heat_checkpoint_3d(
    std::ostream& output, const fem::TetrahedralMesh3D& mesh,
    const State& state, std::uint64_t case_id
) {
    validate_scalars(state);
    if (state.temperature.size() != mesh.nodes.size() ||
        !std::all_of(state.temperature.begin(),state.temperature.end(),[](double t){return std::isfinite(t);})) {
        throw std::invalid_argument("Adaptive thermal checkpoint field must match mesh and be finite.");
    }
    fem::detail::validate_checkpoint_mesh_3d(mesh);
    std::ostringstream prefix;
    prefix.imbue(std::locale::classic());
    prefix << tag << ' ' << version << ' ' << case_id << ' '
           << std::setprecision(std::numeric_limits<double>::max_digits10)
           << state.next_step << ' ' << state.accepted_steps << ' ' << state.rejected_steps << ' '
           << std::hex << std::setfill('0') << std::setw(16) << checksum(state,case_id) << '\n';
    const auto bytes = prefix.str();
    output.write(bytes.data(),static_cast<std::streamsize>(bytes.size()));
    if (!output) throw std::runtime_error("Adaptive thermal checkpoint output stream is not writable.");
    write_checksummed_transient_heat_checkpoint_3d(output,mesh,state.time,state.temperature);
}

State read_adaptive_nonlinear_heat_checkpoint_3d(
    std::istream& input, const fem::TetrahedralMesh3D& mesh, std::uint64_t expected_case_id
) {
    char line[256];
    if (!input.getline(line,sizeof line) || input.eof()) {
        throw std::invalid_argument("Invalid adaptive thermal checkpoint header length.");
    }
    std::istringstream row(std::string(line,static_cast<std::size_t>(input.gcount())-1));
    row.imbue(std::locale::classic());
    std::string file_tag;
    if (!(row>>file_tag) || (file_tag!=tag && file_tag!="\x4e\x4f\x56\x41_ADAPTIVE_NONLINEAR_HEAT_3D") || value<std::uint64_t>(row)!=version) {
        throw std::invalid_argument("Unknown adaptive thermal checkpoint format.");
    }
    const auto case_id = value<std::uint64_t>(row);
    if (case_id != expected_case_id) {
        throw std::invalid_argument("Adaptive thermal checkpoint case ID does not match.");
    }
    State state;
    state.next_step = value<double>(row);
    state.accepted_steps = value<std::size_t>(row);
    state.rejected_steps = value<std::size_t>(row);
    const auto expected_crc = value<std::uint64_t>(row,16);
    if (!(row>>std::ws).eof()) {
        throw std::invalid_argument("Trailing adaptive thermal checkpoint header data.");
    }
    validate_scalars(state);
    auto physical = read_verified_transient_heat_checkpoint_3d(input,mesh);
    state.time = physical.time;
    validate_scalars(state);
    state.temperature = std::move(physical.temperature);
    if (checksum(state,case_id)!=expected_crc)
        throw std::invalid_argument("Adaptive thermal checkpoint CRC-64 mismatch.");
    return state;
}

} // namespace toxal::io
