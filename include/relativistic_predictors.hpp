// Local predictor scheduling for the standalone (non-HPX) stellar driver.
#pragma once

#include <algorithm>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <thread>
#include <vector>

namespace amr::relativistic {

struct PredictorCounts {
    std::size_t elements = 0, limited = 0, retries = 0;
};

// Only the independent element solves and faces internal to a patch run
// here. The calling thread takes lane zero and performs the ordered
// interface sweep after all other workers have joined.
inline PredictorCounts localPredictors(int blocks, int requested, auto const &predict) {
    if (requested < 1) throw std::invalid_argument("Expected a positive local thread count");
    int const count = std::min(blocks, requested);
    if (count <= 1) return predict(0, 1);

    struct Result {
        PredictorCounts stats;
        std::exception_ptr error;
    };
    std::vector<Result> results(count);
    auto run = [&](int lane) {
        try {
            results[lane].stats = predict(lane, count);
        } catch (...) {
            results[lane].error = std::current_exception();
        }
    };
    {
        std::vector<std::jthread> workers;
        workers.reserve(count - 1);
        for (int lane = 1; lane < count; ++lane) workers.emplace_back(run, lane);
        run(0);
    }
    PredictorCounts total;
    for (auto const &r : results) {
        if (r.error) std::rethrow_exception(r.error);
        total.elements += r.stats.elements;
        total.limited += r.stats.limited;
        total.retries += r.stats.retries;
    }
    return total;
}

} // namespace amr::relativistic
