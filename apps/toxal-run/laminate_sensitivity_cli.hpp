#pragma once
#include <filesystem>
namespace toxal::runner {
// Validates a bounded ASCII v1 thermal laminate project, solves the declared
// cell model, and writes one complete JSON response only on success.
int run_laminate_sensitivity(const std::filesystem::path& input);
}
