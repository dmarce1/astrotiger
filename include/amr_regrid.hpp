// Tagging is only safe at a common endpoint of all occupied levels.
#pragma once

#include <algorithm>
#include <cstddef>
#include <limits>

namespace amr {

class RegridSchedule {
    int interval_;
    int offset_;

    static int span(auto const &mesh) {
        if (!mesh.size()) return 0;
        int lo = mesh.region(0).level, hi = lo;
        for (std::size_t p = 1; p < mesh.size(); ++p) {
            int const level = mesh.region(p).level;
            lo = std::min(lo, level);
            hi = std::max(hi, level);
        }
        return hi - lo;
    }

public:
    // A driver that already tracks its occupied levels can pass hi - lo.
    RegridSchedule(auto const &options, int levelSpan, std::size_t origin = 0)
      : interval_(options.regridInterval), offset_(0) {
        if (!options.regridByFineStep || !interval_) return;
        // Use whole cycles up to the fine-step budget, or every synchronization.
        for (int l = 0; l < levelSpan && interval_ > 1; ++l)
            interval_ = std::max(1, interval_ / options.ratio);
        offset_ = int(origin % interval_);
    }

    RegridSchedule(auto const &options, auto const &mesh, std::size_t origin = 0)
        requires requires { mesh.region(0); }
      : RegridSchedule(options, options.regridByFineStep ? span(mesh) : 0, origin) {}

    // Either mesh can determine the cadence at shared endpoints.
    static RegridSchedule coupled(auto const &options, auto const &gas, auto const &light,
        std::size_t origin = 0) {
        RegridSchedule const a(options, gas, origin), b(options, light, origin);
        return a.interval_ <= b.interval_ ? a : b;
    }

    // A coarsening can increase the interval at an odd cycle. Preserve
    // the phase from that layout change, including across restarts.
    int offset() const {
        return offset_;
    }

    int until(std::size_t step) const {
        if (!interval_) return std::numeric_limits<int>::max();
        return interval_ - int((step - offset_) % interval_);
    }

    bool due(std::size_t step) const {
        return interval_ && until(step) == interval_;
    }
};

}    // namespace amr
