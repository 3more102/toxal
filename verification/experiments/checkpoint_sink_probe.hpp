#pragma once

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <streambuf>
#include <unistd.h>

namespace thermal_witness {

inline std::uint64_t resident_kib_now() {
    std::ifstream status("/proc/self/statm");
    std::uint64_t pages{}, resident{};
    const auto page_size = sysconf(_SC_PAGESIZE);
    if (!(status >> pages >> resident) || page_size <= 0) {
        throw std::runtime_error("Cannot measure current resident memory");
    }
    return resident * static_cast<std::uint64_t>(page_size) / 1024U;
}

class CheckpointSinkProbe final : public std::streambuf {
public:
    explicit CheckpointSinkProbe(std::streambuf& sink) : sink_(sink) {}
    std::uint64_t first_write_rss_kib{};
    std::uint64_t largest_write_request{};
    std::uint64_t bytes_written{};
protected:
    std::streamsize xsputn(const char* data,std::streamsize length) override {
        observe(static_cast<std::uint64_t>(length));
        const auto written=sink_.sputn(data,length);
        bytes_written+=static_cast<std::uint64_t>(written);
        return written;
    }
    int_type overflow(int_type ch) override {
        if (traits_type::eq_int_type(ch,traits_type::eof())) return traits_type::not_eof(ch);
        observe(1);
        const auto wrote=sink_.sputc(traits_type::to_char_type(ch));
        if (!traits_type::eq_int_type(wrote,traits_type::eof())) ++bytes_written;
        return wrote;
    }
    int sync() override { return sink_.pubsync(); }
private:
    void observe(std::uint64_t request) {
        if (first_write_rss_kib==0U) first_write_rss_kib=resident_kib_now();
        largest_write_request=std::max(largest_write_request,request);
    }
    std::streambuf& sink_;
};

} // namespace thermal_witness
