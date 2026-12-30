// Floating-point exception handling and text output helpers.
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include <fenv.h>

#include "util.hpp"

void enableFPE() {
    feclearexcept(FE_ALL_EXCEPT);
    feenableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
}

void disableFPE() {
    feclearexcept(FE_ALL_EXCEPT);
    fedisableexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW);
}

void toFile(std::string const& content, std::filesystem::path const& filePath) {
    namespace fs = std::filesystem;
    auto parentPath = filePath.parent_path();
    if (!parentPath.empty() && !fs::exists(parentPath)) {
        fs::create_directories(parentPath);
    }
    std::ofstream ofs(filePath, std::ios::out | std::ios::trunc);
    if (!ofs) {
        throw std::runtime_error("Failed to open file: " + filePath.string());
    }
    ofs << content;
    ofs.close();
    if (!ofs) {
        throw std::runtime_error("Failed to write file: " + filePath.string());
    }
}
