#pragma once

#include "test_framework.hpp"

#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <string>

namespace mmcal::tests {

// File-producing suites run serially within one process, each in its own directory.
class TestWorkingDirectory final {
public:
    explicit TestWorkingDirectory(TestRunner& tests)
        : tests_(tests), previous_(std::filesystem::current_path()) {
        const auto base = std::filesystem::absolute(std::filesystem::temp_directory_path());
        const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
        for (int attempt = 0; attempt < 100; ++attempt) {
            directory_ = base / ("mmcal-tests-" + std::to_string(stamp) + "-" + std::to_string(attempt));
            if (!std::filesystem::create_directory(directory_))
                continue;
            try {
                std::filesystem::current_path(directory_);
            } catch (...) {
                std::error_code ignored;
                std::filesystem::remove(directory_, ignored);
                throw;
            }
            return;
        }
        throw std::runtime_error("Could not reserve a private test directory");
    }

    TestWorkingDirectory(const TestWorkingDirectory&) = delete;
    TestWorkingDirectory& operator=(const TestWorkingDirectory&) = delete;

    ~TestWorkingDirectory() {
        std::error_code error;
        std::filesystem::current_path(previous_, error);
        if (error) {
            tests_.expect(false, "Failed to restore the test working directory");
            return;
        }
        std::filesystem::remove_all(directory_, error);
        if (error)
            tests_.expect(false, "Failed to clean up the temporary test directory");
    }

private:
    TestRunner& tests_;
    std::filesystem::path previous_;
    std::filesystem::path directory_;
};

} // namespace mmcal::tests
