// Independent reader for the small executable tests. Compare every modal
// coefficient, including the entropy tracer and every radiation band.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <H5Cpp.h>

namespace {
using Budget = std::array<long double, 5>;
using Data = std::vector<double>;

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

Data read(H5::H5File &file, char const *name, bool spectrum = false) {
    auto data = file.openDataSet(name);
    auto const n = data.getSpace().getSimpleExtentNpoints();
    require(n > 0 && n < 10000000, "Unexpected test dataset size");
    Data values(static_cast<std::size_t>(n));
    data.read(values.data(), H5::PredType::NATIVE_DOUBLE);
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (spectrum && i + 3 == values.size())
            require(values[i] == std::numeric_limits<double>::infinity(), "Open last band");
        else require(std::isfinite(values[i]), "Non-finite field");
    }
    return values;
}

struct State {
    Data header, boxes, fields, bands;
    Budget integral{};
    bool coarse = false, fine = false;

    explicit State(char const *path) {
        H5::H5File file(path, H5F_ACC_RDONLY);
        header = read(file, "fld_euler");
        boxes = read(file, "layout");
        require(header.size() == 18 && (header[0] == 1 || header[0] == 2) &&
            header[1] == 3 && header[2] == 8 &&
            header[4] == 2 && header[5] * 7 == boxes.size() && header[11] == 0, "Bad header");
        std::size_t groups = 1;
        if (header[0] == 2) {
            bands = read(file, "frequency_groups", true);
            groups = bands.size() / 3;
            require(groups > 1 && header[8] == groups && bands.size() == groups * 3, "Group count");
            double lower = 0.;
            for (std::size_t g = 0; g < bands.size(); g += 3) {
                require(bands[g] > lower && bands[g + 1] >= 0 && bands[g + 2] >= 0 &&
                    bands[g + 1] + bands[g + 2] > 0, "Band edge or opacity");
                lower = bands[g];
            }
        }
        fields = read(file, groups == 1 ? "gas_gray" : "gas_groups");
        constexpr int modes = 10;
        auto const stride = modes * 6 + groups;
        std::size_t row = 0;
        double volume = 0.;
        for (std::size_t box = 0; box < boxes.size(); box += 7) {
            double const level = boxes[box];
            require(level == 0 || (level == 1 && header[3] == 1), "Bad leaf level");
            coarse |= level == 0;
            fine |= level == 1;
            double const n = level == 0 ? 8 : 16;
            double const weight = 1. / (n * n * n);
            std::size_t count = 1;
            for (int d = 0; d < 3; ++d) {
                double const lo = boxes[box + 1 + 2 * d], hi = boxes[box + 2 + 2 * d];
                require(0 <= lo && lo < hi && hi <= n && lo == std::floor(lo) && hi == std::floor(hi),
                    "Bad leaf bounds");
                count *= std::size_t(hi - lo);
            }
            volume += count * weight;
            for (std::size_t i = 0; i < count; ++i, row += stride) {
                require(row + stride <= fields.size(), "Missing gas row");
                auto const *u = fields.data() + row;
                double const rho = u[3 * modes], energy = u[4 * modes];
                double p2 = 0.;
                for (int d = 0; d < 3; ++d) p2 += u[d * modes] * u[d * modes];
                require(rho > 0 && energy > .5 * p2 / rho && u[5 * modes] > 0,
                    "Inadmissible cell");
                for (int j = 0; j < 5; ++j) integral[j] += weight * u[j * modes];
                for (std::size_t k = 6 * modes; k < stride; ++k) {
                    require(u[k] >= 0, "Negative radiation band");
                    integral[4] += weight * u[k];
                }
            }
        }
        require(row == fields.size() && volume == 1., "Incomplete field coverage");
    }
};
}    // namespace

int main(int argc, char **argv) {
    try {
        if (argc == 3 && std::string_view(argv[1]) == "--invalidate-edge") {
            H5::H5File file(argv[2], H5F_ACC_RDWR);
            auto bands = read(file, "frequency_groups", true);
            bands[0] = 0.;
            file.openDataSet("frequency_groups").write(bands.data(), H5::PredType::NATIVE_DOUBLE);
            return 0;
        }
        require(argc == 4 || argc == 5, "Expected initial, reference and candidate files");
        State const initial(argv[1]), ref(argv[2]), test(argv[3]);
        require(initial.header[6] == 0 && initial.header[7] == 0 &&
            (initial.header[3] == 0 || initial.fine), "Initial mesh or clock");
        if (argc == 5)
            require(initial.coarse && initial.fine, "Expected a coarse/fine boundary in the adaptive pulse");
        require(initial.bands == ref.bands && ref.bands == test.bands, "Frequency grid drift");
        require(ref.header[6] > 0 && ref.header[7] > 1, "No continuation");
        // A uniform checkpoint can be split into x slabs. The serialization
        // still visits exactly the same x-major rows in that case.
        for (std::size_t j = 0; j < ref.header.size(); ++j)
            if (j != 5 || ref.header[3]) require(ref.header[j] == test.header[j], "Header drift");
        if (ref.header[3]) require(ref.boxes == test.boxes, "Layout drift");
        require(ref.fields.size() == test.fields.size(), "Field count drift");
        double delta = 0., budget = 0.;
        for (std::size_t j = 0; j < ref.fields.size(); ++j)
            delta = std::max(delta, std::abs(ref.fields[j] - test.fields[j]));
        for (auto const *state : {&ref, &test})
            for (int j = 0; j < 5; ++j)
                budget = std::max(budget, double(std::abs(initial.integral[j] - state->integral[j])));
        require(std::abs(initial.integral[3] - 1.) < 1.e-13 && initial.fields != ref.fields,
            "Missing evolution");
        std::printf("{\"max_field_error\":%.15g,\"max_budget_error\":%.15g}\n", delta, budget);
        require(delta <= 2.e-10 && budget <= 2.e-10, "Field or integral mismatch");
        return 0;
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    } catch (H5::Exception const &e) {
        std::fprintf(stderr, "%s\n", e.getDetailMsg().c_str());
        return 1;
    }
}
