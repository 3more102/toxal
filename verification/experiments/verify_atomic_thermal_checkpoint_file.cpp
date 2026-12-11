#include "toxal/io/thermal_checkpoint_3d.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

int main(int argc, char** argv) {
    using namespace toxal::io;
    namespace fs = std::filesystem;
    try {
        if (argc != 4) throw std::invalid_argument("usage: MODE PATH WIDTH");
        const std::string_view mode(argv[1]);
        const fs::path path(argv[2]);
        const auto width = std::stoul(argv[3]);
        if (width < 3U || width > 128U) throw std::invalid_argument("invalid fixture width");
        const auto box = toxal::fem::make_box_mesh_3d(0, 1, 0, 0.5, 0, 0.25, width, width, width);
        std::vector<double> field;
        field.reserve(box.mesh.nodes.size());
        for (const auto& node : box.mesh.nodes) {
            field.push_back(280.0 + 2.0 * node.x + 3.0 * node.y + 4.0 * node.z);
        }
        constexpr double stamp = 0.25;
        const auto begin = std::chrono::steady_clock::now();
        if (mode == "file") {
            save_checksummed_transient_heat_checkpoint_file_3d(path, box.mesh, stamp, field);
        } else if (mode == "manual") {
            // Equivalent old stream workaround with materialized read-back.
            auto staged = path;
            staged += ".partial";
            {
                std::ofstream output(staged, std::ios::binary | std::ios::trunc);
                write_checksummed_transient_heat_checkpoint_3d(output, box.mesh, stamp, field);
                output.close();
                if (!output) throw std::runtime_error("write failed");
            }
            {
                std::ifstream input(staged, std::ios::binary);
                const auto checked = read_verified_transient_heat_checkpoint_3d(input, box.mesh);
                if (checked.time != stamp || checked.temperature != field) {
                    throw std::runtime_error("old read-back mismatch");
                }
            }
            fs::rename(staged, path);
        } else {
            throw std::invalid_argument("invalid mode");
        }
        std::cout << mode << ',' << box.mesh.elements.size() << ',' << field.size() << ','
                  << fs::file_size(path) << ','
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count()
                  << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
