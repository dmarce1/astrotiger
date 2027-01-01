// Stream native leaf coordinates and bands in checkpoint order. A block
// can start halfway through a patch, or span several levels.
#pragma once

#include <algorithm>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <span>
#include <stdexcept>
#include <string>

#include "fld_amr.hpp"
#include "pending_output.hpp"

namespace fld {

struct Profile {
    std::ofstream out;
    double length;
    std::size_t groups = 1, patch = 0, used = 0;

    void open(output_detail::PendingOutput &pending) {
        try {
            pending.open(out);
        } catch (std::ios_base::failure const &e) {
            throw std::runtime_error("FLD profile: " + std::string(e.what()));
        }
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << "x,y,z,E,gas_energy";
        for (std::size_t g = 0; g < groups; ++g) out << ",E_g" << g;
        out << ",level,dx\n" << std::setprecision(17);
    }

    void write(Layout const &layout, int width, std::span<double const> rows) {
        auto const stride = groups + 1;
        while (!rows.empty()) {
            auto const &[level, box] = layout[patch];
            double const dx = length / (width * amr::refinementPower(level));
            auto const n = std::min<std::size_t>(rows.size() / stride, box.volume() - used);
            auto offset = used;
            int x[3];
            for (int d = 2; d >= 0; --d) {
                x[d] = box.lowerBound(d) + int(offset % box.span(d));
                offset /= box.span(d);
            }
            for (std::size_t i = 0; i < n; ++i) {
                for (int v : x) out << (v + .5) * dx << ',';
                auto const bands = rows.subspan(stride * i, groups);
                double total = bands.front();
                for (double e : bands.subspan(1)) total += e;
                out << total << ',' << rows[stride * i + groups];
                for (double e : bands) out << ',' << e;
                out << ',' << level << ',' << dx << '\n';
                for (int d = 2; d >= 0 && ++x[d] == box.upperBound(d); --d)
                    x[d] = box.lowerBound(d);
            }
            rows = rows.subspan(stride * n);
            used += n;
            if (used == std::size_t(box.volume())) {
                ++patch;
                used = 0;
            }
        }
    }
};

}    // namespace fld
