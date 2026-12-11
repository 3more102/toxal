#include "test_framework.hpp"

#include "nova/fem/transient_heat_3d.hpp"
#include "nova/io/thermal_checkpoint_3d.hpp"
#include "../src/io/thermal_checkpoint_crc64.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <ios>
#include <limits>
#include <locale>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>

namespace {

class CheckpointDirectory {
public:
    CheckpointDirectory() {
        std::random_device random;
        for (unsigned i = 0; i < 64U; ++i) {
            const auto candidate = std::filesystem::temp_directory_path() /
                ("nova-thermal-file-test-" + std::to_string(random()) + "-" + std::to_string(i));
            if (std::filesystem::create_directory(candidate)) {
                root = candidate;
                return;
            }
        }
        throw std::runtime_error("Cannot allocate a thermal checkpoint test directory");
    }

    ~CheckpointDirectory() {
        std::error_code ignored;
        std::filesystem::remove_all(root, ignored);
    }

    CheckpointDirectory(const CheckpointDirectory&) = delete;
    CheckpointDirectory& operator=(const CheckpointDirectory&) = delete;
    std::filesystem::path root;
    std::filesystem::path file() const { return root / "thermal.restart"; }
};

std::string file_bytes(const std::filesystem::path& path) {
    std::ifstream input(path, std::ios::binary);
    NOVA_REQUIRE(input.good());
    return {std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
}

class CommaDecimal final : public std::numpunct<char> {
protected:
    char do_decimal_point() const override { return ','; }
};

nova::fem::TetrahedralMesh3D unit_mesh() {
    return {
        {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
        {{0, 1, 2, 3}}
    };
}

template<class Exception, class F>
bool raises(F&& action) {
    try {
        action();
    } catch (const Exception&) {
        return true;
    }
    return false;
}

std::string checkpoint_text(
    const nova::fem::TetrahedralMesh3D& mesh,
    double time,
    const std::vector<double>& values
) {
    std::ostringstream output;
    nova::io::write_transient_heat_checkpoint_3d(output, mesh, time, values);
    return output.str();
}

} // namespace

NOVA_TEST(thermal_checkpoint_3d_roundtrips_exact_doubles_and_preserves_stream_format) {
    const auto mesh = unit_mesh();
    const std::vector<double> values{
        300.5, std::nextafter(1.0, 2.0), -1e-200, 1.2345678901234567e100
    };
    const std::locale comma_locale(std::locale::classic(), new CommaDecimal);
    const double time = std::nextafter(3.125, 4.0);
    std::ostringstream output;
    output.imbue(comma_locale);
    output << std::fixed << std::setprecision(2);
    const auto flags = output.flags();
    nova::io::write_transient_heat_checkpoint_3d(output, mesh, time, values);
    NOVA_REQUIRE(output.flags() == flags);
    NOVA_REQUIRE(output.precision() == 2);
    NOVA_REQUIRE(output.str().find("time 3.") != std::string::npos);

    std::istringstream input(output.str());
    input.imbue(comma_locale);
    const auto loaded = nova::io::read_transient_heat_checkpoint_3d(input, mesh);
    NOVA_REQUIRE(loaded.time == time);
    NOVA_REQUIRE(loaded.temperature == values);
}

NOVA_TEST(thermal_checkpoint_3d_rejects_nonfinite_data_before_writing) {
    const auto mesh = unit_mesh();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (double bad : {nan, inf, -inf}) {
        std::ostringstream bad_time;
        NOVA_REQUIRE(raises<std::invalid_argument>([&] {
            nova::io::write_transient_heat_checkpoint_3d(
                bad_time, mesh, bad, {300, 301, 302, 303});
        }));
        NOVA_REQUIRE(bad_time.str().empty());

        std::ostringstream bad_field;
        NOVA_REQUIRE(raises<std::invalid_argument>([&] {
            nova::io::write_transient_heat_checkpoint_3d(
                bad_field, mesh, 0.5, {300, bad, 302, 303});
        }));
        NOVA_REQUIRE(bad_field.str().empty());
    }

    std::ostringstream wrong_size;
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        nova::io::write_transient_heat_checkpoint_3d(
            wrong_size, mesh, 0.5, {300, 301, 302});
    }));
    NOVA_REQUIRE(wrong_size.str().empty());

    std::ostringstream blocked;
    blocked.setstate(std::ios::badbit);
    NOVA_REQUIRE(raises<std::runtime_error>([&] {
        nova::io::write_transient_heat_checkpoint_3d(
            blocked, mesh, 0.5, {300, 301, 302, 303});
    }));
}

NOVA_TEST(thermal_checkpoint_3d_rejects_different_mesh_with_identical_counts) {
    const auto mesh = unit_mesh();
    const auto text = checkpoint_text(mesh, 0.5, {300, 301, 302, 303});
    auto modified = mesh;
    modified.nodes[1].x = 1.25;
    std::istringstream geometry_input(text);
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)nova::io::read_transient_heat_checkpoint_3d(geometry_input, modified);
    }));
    modified = mesh;
    std::swap(modified.elements[0][1], modified.elements[0][2]);
    std::istringstream connectivity_input(text);
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)nova::io::read_transient_heat_checkpoint_3d(connectivity_input, modified);
    }));
}

NOVA_TEST(thermal_checkpoint_3d_rejects_corruption_version_and_trailing_data) {
    const auto mesh = unit_mesh();
    const std::string good = checkpoint_text(mesh, 4.25, {300, 301, 302, 303});
    const std::vector<std::string> malformed{
        "",
        "NOVA_THERMAL_CHECKPOINT_3D 3\n" + good.substr(good.find('\n') + 1),
        good.substr(0, good.size() - 4),
        good + "unexpected\n",
        good.substr(0, good.find("nodes 4")) +
            "nodes 999999999\n" + good.substr(good.find("nodes 4") + 8),
        good.substr(0, good.find("300\n")) + "nan\n" +
            good.substr(good.find("300\n") + 4)
    };
    for (const auto& text : malformed) {
        std::istringstream input(text);
        NOVA_REQUIRE(raises<std::invalid_argument>([&] {
            (void)nova::io::read_transient_heat_checkpoint_3d(input, mesh);
        }));
    }
}

NOVA_TEST(thermal_checkpoint_3d_restores_transient_solver_without_nodal_drift) {
    using namespace nova::fem;
    for (const auto scheme : {TransientHeat3DScheme::BackwardEuler,
                              TransientHeat3DScheme::CrankNicolson}) {
        TransientHeat3DProblem problem;
        problem.diffusion.mesh = unit_mesh();
        problem.diffusion.cell_diffusivity = {1.0};
        problem.cell_volumetric_capacity = {2.0};
        problem.initial_temperature = {0.0, 0.0, 0.0, 10.0};
        problem.diffusion.dirichlet_constraints = {
            {0, 0.0}, {1, 0.0}, {2, 0.0}
        };
        TransientHeat3DOptions options;
        options.scheme = scheme;
        options.start_time = 1.25;
        options.time_step = 0.05;
        options.steps = 6;
        options.solver_options.relative_tolerance = 1e-12;

        const auto continuous = solve_transient_heat_3d(problem, options);
        options.steps = 2;
        const auto first = solve_transient_heat_3d(problem, options);
        std::istringstream saved(checkpoint_text(
            problem.diffusion.mesh, first.final_time, first.temperature));
        const auto loaded = nova::io::read_transient_heat_checkpoint_3d(
            saved, problem.diffusion.mesh);

        problem.initial_temperature = loaded.temperature;
        options.start_time = loaded.time;
        options.steps = 4;
        const auto resumed = solve_transient_heat_3d(problem, options);
        NOVA_REQUIRE_NEAR(resumed.final_time, continuous.final_time, 1e-12);
        NOVA_REQUIRE(resumed.temperature.size() == continuous.temperature.size());
        for (std::size_t i = 0; i < resumed.temperature.size(); ++i) {
            NOVA_REQUIRE_NEAR(
                resumed.temperature[i], continuous.temperature[i], 1e-11);
        }
    }
}

NOVA_TEST(thermal_checkpoint_3d_streams_canonical_bytes_despite_output_width) {
    const auto mesh=unit_mesh();
    const std::vector<double> temperature{300.25,-0.0,1.5,-4.0};
    const auto canonical=checkpoint_text(mesh,0.5,temperature);
    std::ostringstream out;
    out.imbue(std::locale(std::locale::classic(),new CommaDecimal));
    out << std::fixed << std::setprecision(1) << std::setfill('#') << std::setw(240);
    const auto flags=out.flags();
    const auto buffer_locale=out.rdbuf()->getloc();
    nova::io::write_transient_heat_checkpoint_3d(out,mesh,0.5,temperature);
    NOVA_REQUIRE(out.str()==canonical);
    NOVA_REQUIRE(out.width()==240);
    NOVA_REQUIRE(out.rdbuf()->getloc()==buffer_locale);
    NOVA_REQUIRE(out.flags()==flags && out.precision()==1 && out.fill()=='#');
}

NOVA_TEST(thermal_checkpoint_3d_reports_a_short_write_to_the_caller) {
    class LimitedSink final : public std::streambuf {
    public:
        std::size_t count() const { return count_; }
    protected:
        std::streamsize xsputn(const char* data,std::streamsize n) override {
            std::streamsize written=0;
            while (written<n && !traits_type::eq_int_type(
                    overflow(traits_type::to_int_type(data[written])),traits_type::eof())) ++written;
            return written;
        }
        int_type overflow(int_type value) override {
            if (traits_type::eq_int_type(value,traits_type::eof()) || count_==23) {
                return traits_type::eof();
            }
            ++count_;
            return value;
        }
    private:
        std::size_t count_{};
    };
    for (bool throwing : {false,true}) {
        LimitedSink sink;
        std::ostream out(&sink);
        if (throwing) out.exceptions(std::ios::badbit);
        NOVA_REQUIRE(raises<std::runtime_error>([&] {
            nova::io::write_transient_heat_checkpoint_3d(out,unit_mesh(),0.5,{1,2,3,4});
        }));
        NOVA_REQUIRE(out.bad() && sink.count()==23U);
    }
}

NOVA_TEST(thermal_checkpoint_3d_bounds_token_storage_and_preserves_full_token_validation) {
    const auto mesh=unit_mesh();
    const auto good=checkpoint_text(mesh,1.0,{1.0,2.0,3.0,4.0});
    const auto start=good.find("time 1\n")+5;
    const auto replace_time=[&](const std::string& token) {
        auto text=good;
        text.replace(start,1,token);
        return text;
    };
    {
        std::istringstream valid(replace_time("1."+std::string(126,'0')));
        const auto r=nova::io::read_transient_heat_checkpoint_3d(valid,mesh);
        NOVA_REQUIRE(r.time==1.0);
    }
    {
        std::istringstream long_token(replace_time("1."+std::string(1U<<20U,'0')));
        bool caught=false;
        try { (void)nova::io::read_transient_heat_checkpoint_3d(long_token,mesh); }
        catch (const std::invalid_argument& e) {
            caught=std::string(e.what()).find("token exceeds 128 bytes")!=std::string::npos;
        }
        NOVA_REQUIRE(caught);
        NOVA_REQUIRE(long_token.tellg()==static_cast<std::streamoff>(start+129U));
    }
    {
        const std::string not_a_number("1\0x",3);
        std::istringstream malformed(replace_time(not_a_number));
        NOVA_REQUIRE(raises<std::invalid_argument>([&] {
            (void)nova::io::read_transient_heat_checkpoint_3d(malformed,mesh);
        }));
    }
}

NOVA_TEST(thermal_checkpoint_3d_checksums_canonical_binary_payload_without_breaking_v1) {
    using namespace nova::io;
    const auto mesh=unit_mesh();
    const std::vector<double> values{1.25,-0.0,3.5,-7.25};
    std::ostringstream buffer;
    write_checksummed_transient_heat_checkpoint_3d(buffer,mesh,1.25,values);
    const auto checked=buffer.str();
    const auto legacy=checkpoint_text(mesh,1.25,values);
    // Independent bitwise CRC-64/ECMA-182 vector over typed payload.
    NOVA_REQUIRE(checked.starts_with("NOVA_THERMAL_CHECKPOINT_3D 2\n"));
    NOVA_REQUIRE(checked.ends_with("crc64 02ecbf04171b668b\nend\n"));
    std::istringstream a(checked), b(legacy), c(legacy);
    const auto strict=read_verified_transient_heat_checkpoint_3d(a,mesh);
    NOVA_REQUIRE(strict.time==1.25 && strict.temperature==values);
    NOVA_REQUIRE(std::signbit(strict.temperature[1]));
    NOVA_REQUIRE(read_transient_heat_checkpoint_3d(b,mesh).temperature==values);
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)read_verified_transient_heat_checkpoint_3d(c,mesh);
    }));
    auto alternate=checked;
    alternate.replace(alternate.find("time 1.25"),9,"time 1.250");
    std::istringstream same_value(alternate);
    NOVA_REQUIRE(read_verified_transient_heat_checkpoint_3d(same_value,mesh).time==1.25);
}

NOVA_TEST(thermal_checkpoint_3d_detects_finite_payload_edits_and_missing_integrity_data) {
    using namespace nova::io;
    const auto mesh=unit_mesh();
    std::ostringstream buffer;
    write_checksummed_transient_heat_checkpoint_3d(buffer,mesh,1.25,{1.25,-0.0,3.5,-7.25});
    const auto checked=buffer.str();
    const auto crc=checked.find("crc64 ");
    auto finite=checked;
    finite[finite.find("3.5\n")]='8';
    auto opposite_zero=checked;
    opposite_zero.replace(opposite_zero.find("-0\n"),2,"0");
    auto malformed_crc=checked;
    malformed_crc[crc+6]='g';
    auto wrong_crc=checked;
    wrong_crc[crc+6]='1';
    for (const auto& bad : {finite,opposite_zero,malformed_crc,wrong_crc,checked.substr(0,crc)+"end\n"}) {
        std::istringstream input(bad);
        NOVA_REQUIRE(raises<std::invalid_argument>([&] {
            (void)read_transient_heat_checkpoint_3d(input,mesh);
        }));
    }
    std::istringstream edited(finite);
    bool specifically_mismatched=false;
    try { (void)read_verified_transient_heat_checkpoint_3d(edited,mesh); }
    catch (const std::invalid_argument& e) {
        specifically_mismatched=std::string(e.what())=="3D thermal checkpoint CRC-64 mismatch.";
    }
    NOVA_REQUIRE(specifically_mismatched);
}

NOVA_TEST(thermal_checkpoint_crc_slicing_matches_bitwise_oracle_for_each_prefix) {
    std::uint64_t oracle=0;
    nova::io::detail::CheckpointCrc64 actual;
    const auto add=[&](std::uint64_t word) {
        actual.add_word(word);
        for (unsigned byte=0;byte<8U;++byte) {
            oracle^=(word&0xffU)<<56U;
            for (unsigned bit=0;bit<8U;++bit) {
                const auto feedback=(oracle>>63U)!=0;
                oracle<<=1U;
                if (feedback) oracle^=0x42F0E1EBA9EA3693ULL;
            }
            word>>=8U;
        }
        NOVA_REQUIRE(actual.value()==oracle);
    };
    add(0);
    add(0xffffffffffffffffULL);
    add(0x8000000000000000ULL);
    add(0x0123456789abcdefULL);
    for (unsigned byte=0;byte<8U;++byte) {
        for (std::uint64_t v=0;v<256U;++v) add(v<<(byte*8U));
    }
    std::uint64_t state=0x29f70d7a2265e9afULL;
    for (std::size_t i=0;i<32768U;++i) {
        state^=state<<13U;
        state^=state>>7U;
        state^=state<<17U;
        add(state);
    }
}

NOVA_TEST(thermal_checkpoint_file_3d_matches_stream_bytes_and_atomically_replaces) {
    using namespace nova::io;
    CheckpointDirectory folder;
    const auto mesh = unit_mesh();
    const std::vector<double> first{300.5, -0.0, 302.5, std::nextafter(303.0, 304.0)};
    const std::vector<double> later{304.0, 305.0, 306.0, 307.0};
    std::ostringstream equivalent;
    write_checksummed_transient_heat_checkpoint_3d(equivalent, mesh, -0.0, first);
    save_checksummed_transient_heat_checkpoint_file_3d(folder.file(), mesh, -0.0, first);
    NOVA_REQUIRE(file_bytes(folder.file()) == equivalent.str());
    const auto loaded = load_verified_transient_heat_checkpoint_file_3d(folder.file(), mesh);
    NOVA_REQUIRE(std::signbit(loaded.time));
    NOVA_REQUIRE(loaded.temperature == first && std::signbit(loaded.temperature[1]));

    const double final_time = std::nextafter(0.5, 1.0);
    save_checksummed_transient_heat_checkpoint_file_3d(folder.file(), mesh, final_time, later);
    const auto checked = load_verified_transient_heat_checkpoint_file_3d(folder.file(), mesh);
    NOVA_REQUIRE(checked.time == final_time && checked.temperature == later);
    NOVA_REQUIRE(std::distance(std::filesystem::directory_iterator(folder.root),
                               std::filesystem::directory_iterator{}) == 1);
}

NOVA_TEST(thermal_checkpoint_file_3d_rejects_invalid_replacement_and_corruption) {
    using namespace nova::io;
    CheckpointDirectory folder;
    const auto mesh = unit_mesh();
    const std::vector<double> first{300.5, 301.5, 302.5, 303.5};
    save_checksummed_transient_heat_checkpoint_file_3d(folder.file(), mesh, 0.5, first);
    const auto good = file_bytes(folder.file());
    auto invalid = first;
    invalid[2] = std::numeric_limits<double>::quiet_NaN();
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        save_checksummed_transient_heat_checkpoint_file_3d(folder.file(), mesh, 0.6, invalid);
    }));
    NOVA_REQUIRE(file_bytes(folder.file()) == good);
    NOVA_REQUIRE(std::distance(std::filesystem::directory_iterator(folder.root),
                               std::filesystem::directory_iterator{}) == 1);
    auto changed = mesh;
    changed.nodes[1].x = 1.125;
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)load_verified_transient_heat_checkpoint_file_3d(folder.file(), changed);
    }));

    const auto old = folder.root / "v1.restart";
    {
        std::ofstream out(old, std::ios::binary);
        write_transient_heat_checkpoint_3d(out, mesh, 0.5, first);
    }
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)load_verified_transient_heat_checkpoint_file_3d(old, mesh);
    }));
    auto corrupted = good;
    const auto token = corrupted.find("302.5\n");
    NOVA_REQUIRE(token != std::string::npos);
    corrupted[token] = '8';
    {
        std::ofstream out(folder.file(), std::ios::binary | std::ios::trunc);
        out << corrupted;
    }
    NOVA_REQUIRE(raises<std::invalid_argument>([&] {
        (void)load_verified_transient_heat_checkpoint_file_3d(folder.file(), mesh);
    }));
}

NOVA_TEST(thermal_checkpoint_file_3d_continues_a_transient_heat_solution) {
    using namespace nova::fem;
    using namespace nova::io;
    CheckpointDirectory folder;
    TransientHeat3DProblem problem;
    problem.diffusion.mesh = unit_mesh();
    problem.diffusion.cell_diffusivity = {1.0};
    problem.diffusion.dirichlet_constraints = {{0, 0.0}, {1, 0.0}, {2, 0.0}};
    problem.cell_volumetric_capacity = {2.0};
    problem.initial_temperature = {0.0, 0.0, 0.0, 10.0};
    for (const auto method : {TransientHeat3DScheme::BackwardEuler, TransientHeat3DScheme::CrankNicolson}) {
        TransientHeat3DOptions options;
        options.scheme = method;
        options.time_step = 0.0625;
        options.steps = 5;
        const auto continuous = solve_transient_heat_3d(problem, options);
        options.steps = 2;
        const auto prefix = solve_transient_heat_3d(problem, options);
        save_checksummed_transient_heat_checkpoint_file_3d(
            folder.file(), problem.diffusion.mesh, prefix.final_time, prefix.temperature);
        const auto restored = load_verified_transient_heat_checkpoint_file_3d(
            folder.file(), problem.diffusion.mesh);
        TransientHeat3DProblem resumed_problem = problem;
        resumed_problem.initial_temperature = restored.temperature;
        options.start_time = restored.time;
        options.steps = 3;
        const auto resumed = solve_transient_heat_3d(resumed_problem, options);
        NOVA_REQUIRE(resumed.final_time == continuous.final_time);
        NOVA_REQUIRE(resumed.temperature == continuous.temperature);
    }
}
