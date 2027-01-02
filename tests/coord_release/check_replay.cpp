// Serial control for the five-root contact. Compare fresh processes through
// check_replay.py, optionally using an independently built reference executable.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <filesystem>
#include <ios>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#include <H5Cpp.h>
#include <boost/crc.hpp>

#include "coord/amr_checkpoint.hpp"
#include "coord/geometry_quadrature.hpp"

namespace {

using Run = coord::adaptivity::DiskEuler;
using Checkpoint = coord::adaptivity::DiskCheckpoint;
using Count = Run::Count;
using Index = coord::forest::Index;
using Leaf = coord::forest::Leaf<2>;
constexpr double eps = std::numeric_limits<double>::epsilon();
static_assert(Run::Op::fields == 5 && Run::Op::Cell::count == 3);

void require(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

// Compare the two binary64 limbs specified by v1, never long-double padding.
auto limbs(Run::Amount const &a) {
    std::array<double, 10> result{};
    for (int f = 0; f < 5; ++f) {
        double const hi = double(a[f]), lo = double(a[f] - hi);
        require(std::isfinite(hi) && static_cast<long double>(hi) + lo == a[f],
            "unrepresentable ledger component");
        result[2 * f] = hi;
        result[2 * f + 1] = lo;
    }
    return result;
}

// Disk adjacency from the four Cartesian frames (+x,+y), (-x,-y),
// (+y,-x), (-y,+x). Reverse links carry the negated translation.
auto links() {
    std::array<double, 160> table{};
    auto const set = [&](int r, int f, int kind, int s, int g, int sign, double shift) {
        auto const i = 8 * (4 * r + f);
        table[i] = r;
        table[i + 1] = f;
        table[i + 2] = kind;
        table[i + 3] = s;
        table[i + 4] = g;
        table[i + 5] = sign;
        table[i + 6] = table[i + 7] = shift;
    };
    auto const join = [&](int r, int f, int s, int g, int sign) {
        set(r, f, 1, s, g, sign, 0.);
        set(s, g, 1, r, f, sign, -0.);
    };
    for (int r = 1; r <= 4; ++r) set(r, 1, 0, 0, 0, 1, 0.);
    join(0, 0, 2, 0, -1);
    join(0, 1, 1, 0, 1);
    join(0, 2, 4, 0, 1);
    join(0, 3, 3, 0, -1);
    join(1, 2, 4, 3, 1);
    join(1, 3, 3, 2, 1);
    join(2, 2, 3, 3, 1);
    join(2, 3, 4, 2, 1);
    return table;
}

// Check the writer against live rows before any call to DiskCheckpoint::load.
// Compare only logical tables. HDF5 metadata may differ between processes.
void checkFile(std::string const &path, Run const &run) {
    H5::H5File file(path, H5F_ACC_RDONLY);
    H5G_info_t info{};
    require(H5Gget_info(file.openGroup("/").getId(), &info) >= 0 && info.nlinks == 15,
        "v1 dataset count");
    boost::crc_32_type crc;
    auto const table = [&](char const *name, Index n, auto const &expected) {
        using Row = decltype(expected(Index{}));
        using T = typename Row::value_type;
        static_assert(sizeof(Row) == sizeof(T) * Row{}.size());
        auto const &type = std::is_same_v<T, double> ? H5::PredType::NATIVE_DOUBLE :
            std::is_same_v<T, Count> ? H5::PredType::NATIVE_UINT64 : H5::PredType::NATIVE_UINT32;
        require(file.getLinkInfo(name).type == H5L_TYPE_HARD, name);
        auto data = file.openDataSet(name);
        hsize_t const shape[]{n, Row{}.size()};
        H5::DataSpace const space(2, shape);
        require(H5Sextent_equal(data.getSpace().getId(), space.getId()) > 0 &&
            data.getDataType() == type && data.getCreatePlist().getLayout() == H5D_CONTIGUOUS &&
            !data.getCreatePlist().getExternalCount() && data.getStorageSize() == n * sizeof(Row),
            name);
        std::vector<Row> rows(n);
        data.read(rows.data(), type);
        for (Index i = 0; i < n; ++i) {
            auto const row = expected(i);
            if (std::memcmp(row.data(), rows[i].data(), sizeof(Row))) {
                throw std::runtime_error(std::string(name) + " mismatch at row " + std::to_string(i));
            }
        }
        crc.process_bytes(rows.data(), n * sizeof(Row));
    };
    auto const one = [&](char const *name, auto const &row) {
        table(name, 1, [&](Index) { return row; });
    };
    auto const &op = run.op();
    auto const &h = run.ledger();
    one("octoII_disk_contact_modal_euler_llf_ssprk3", std::array<Count, 9>{1, 1, 2, 2, 5, 3, 5, 3, 8});
    one("parameters", std::array{2., 0.62, 0.25, 0.36, 0.24, -0.14, 0.38, 0.54, 1., 0.3, 0.2,
        32., getOptions().hydro.dualEnergy.pressureSwitch});
    one("disk", std::array{0.5, 2.});
    one("roots", std::array<Count, 10>{0, 0, 1, 4, 2, 4, 3, 4, 4, 4});
    one("connections", links());
    one("counts", std::array<Count, 7>{op.size(), h.steps, h.event, h.splits, h.merges,
        h.limited, h.retries});
    one("clock", std::array{h.time, h.lastDt, h.minTheta});
    one("initial", limbs(h.initial));
    one("boundary", limbs(h.boundary));
    one("source", limbs(h.source));
    one("remap", limbs(h.remap));
    one("limiter", limbs(h.limiter));
    table("leaves", op.size(), [&](Index i) {
        auto const &l = op.leaf(i);
        return std::array{l.root, Index(l.level), Index(l.lower[0]), Index(l.lower[1])};
    });
    table("modes", op.size(), [&](Index i) {
        std::array<double, 15> row{};
        for (int m = 0; m < 3; ++m)
            for (int f = 0; f < 5; ++f) row[5 * m + f] = run.field()[i][m][f];
        return row;
    });
    one("crc32", std::array<Count, 1>{crc.checksum()});
}

// Integrate [1,y,x] using the explicit disk determinant and the independent
// GL12 control of coord_amr_evolution.cpp. Neither chart nor mass code enters.
std::array<long double, 3> moments(Leaf const &l) {
    double const h = 1. / (1 << l.level);
    if (!l.root) return {h * h, 0., 0.};
    std::array<long double, 3> m{};
    coord::quadrature<2, dg_detail::Rule<12, Quadrature::gaussLegendre>>(
        [&](auto const &s, double w) {
            double const a = (2 * l.lower[0] + 1 + s[0]) * h - 1;
            double const b = (2 * l.lower[1] + 1 + s[1]) * h - 1;
            double const extent = 2. / std::sqrt(1 + b * b) - 0.5;
            double const r = 0.5 + 0.5 * (1 + a) * extent;
            double const dv = w * h * h * 0.5 * extent * r;
            m[0] += dv;
            m[1] += dv * s[1];
            m[2] += dv * s[0];
        });
    return m;
}

void budget(Run::Ledger const &h, Run::Amount const &total) {
    for (int f = 0; f < 5; ++f) {
        auto const scale = 1 + std::abs(h.initial[f]) + std::abs(h.boundary[f]);
        auto const defect = total[f] - h.initial[f] + h.boundary[f];
        auto const bound = (128 + 8 * h.steps) * eps * scale;
        // Limiter corrections are already included in the remap.
        if (!(std::isfinite(scale) && h.source[f] == 0 &&
                std::abs(h.remap[f]) <= 128 * eps * scale &&
                std::abs(h.limiter[f]) <= 128 * eps * scale &&
                std::abs(defect) <= bound && std::abs(defect - h.remap[f]) <= bound)) {
            throw std::runtime_error("physical budget at step " + std::to_string(h.steps) +
                " component " + std::to_string(f));
        }
    }
}

auto bits(double x) { return std::bit_cast<std::uint64_t>(x); }

// One record per leaf in root/Morton order. The Python driver compares the
// actual numbers (including signed zeros), not fingerprints of the field.
bool endpoint(Run const &run) {
    auto const &h = run.ledger();
    auto const &op = run.op();
    require(h.steps <= 64 && h.event <= 8 && h.time >= h.event / 32. &&
        h.time < (h.event + 1) / 32. && (h.steps == 0 ? h.time == 0 && h.lastDt == 0 :
            h.time > 0 && h.lastDt > 0), "clock");
    require(h.minTheta == 1 && !h.limited && !h.retries, "unexpected limiting or retry");
    require(h.merges <= h.splits && h.splits <= 17 && op.size() == 80 + 3 * (h.splits - h.merges)
        && op.size() == run.field().size(), "family balance");
    if (h.steps == 9) require(h.event == 1 && h.time > 1. / 32, "between events");
    if (h.steps == 16)
        require(h.event == 2 && h.time == 0.0625 && op.size() == 113, "event two");
    if (h.steps == 64 || run.finished())
        require(h.steps == 64 && h.event == 8 && h.time == 0.25 && h.splits == 17 &&
            h.merges == 3 && run.finished(), "terminal state");

    std::cout << "step " << h.steps << ' ' << h.event << ' ' << bits(h.time) << ' '
              << bits(h.lastDt) << ' ' << bits(h.minTheta) << ' ' << h.splits << ' '
              << h.merges << ' ' << h.limited << ' ' << h.retries << ' ' << op.size()
              << ' ' << op.faces().size() << ' ' << bits(getOptions().hydro.dualEnergy.pressureSwitch)
              << '\n';
    auto const emit = [](char const *name, Run::Amount const &a) {
        std::cout << name;
        for (double x : limbs(a)) std::cout << ' ' << bits(x);
        std::cout << '\n';
    };
    emit("initial", h.initial);
    emit("boundary", h.boundary);
    emit("source", h.source);
    emit("remap", h.remap);
    emit("limiter", h.limiter);

    Run::Amount discrete{}, independent{};
    long double area = 0;
    unsigned next = 0;
    for (Index i = 0; i < op.size(); ++i) {
        auto const &l = op.leaf(i);
        require(l.root < 5 && l.level >= 2 && l.level <= 4 &&
            op.root(i) == coord::Root<2>::disk(l.root, 0.5, 2.), "chart or level");
        // The width-4 problem fits exactly on five 16x16 integer lattices.
        unsigned first = l.root;
        for (int d : l.lower) require(d >= 0 && d < (1 << l.level), "leaf coordinate");
        for (int b = l.level - 1; b >= 0; --b)
            first = 4 * first + ((l.lower[0] >> b) & 1) + 2 * ((l.lower[1] >> b) & 1);
        unsigned const width = 1u << (2 * (4 - l.level));
        require(first * width == next, "gap, duplicate or unordered leaf");
        next += width;
        auto const &modes = run.field()[i];
        auto const integral = op.cell(i).integral(modes);
        auto const m = moments(l);
        area += m[0];
        require(std::abs(m[0] - op.cell(i).volume()) <= 128 * eps * m[0], "physical leaf area");
        for (int f = 0; f < 5; ++f) {
            discrete[f] += integral[f];
            for (int k = 0; k < 3; ++k) independent[f] += m[k] * modes[k][f];
        }
        std::cout << "leaf " << l.root << ' ' << l.level << ' ' << l.lower[0] << ' '
                  << l.lower[1] << ' ' << bits(op.cell(i).volume());
        for (auto const &mode : modes)
            for (double x : mode) std::cout << ' ' << bits(x);
        std::cout << '\n';
    }
    require(next == 5 * 256 && std::abs(area - 4 * std::numbers::pi_v<long double>) <= 256 * eps,
        "incomplete disk");
    budget(h, discrete);
    budget(h, independent);

    // The core occupies [-1/2,1/2]^2. The +Y wedge tangent runs from +x to -x.
    unsigned covered = 0, hanging = 0;
    for (auto const &face : op.faces()) {
        std::cout << "face " << face.owner << ' ' << face.peer << ' ' << int(face.ownerFace)
                  << ' ' << int(face.peerFace) << ' ' << int(face.tile) << ' '
                  << int(face.orientation.axis[0]) << ' ' << face.rootSeam << '\n';
        require(face.owner < op.size() && face.peer < op.size(), "mortar outside layout");
        auto const &a = op.leaf(face.owner);
        auto const &b = op.leaf(face.peer);
        if (!((a.root == 0 && b.root == 3) || (a.root == 3 && b.root == 0))) continue;
        require(face.rootSeam && face.orientation.axis[0] == -1 &&
            (a.root ? a.lower[0] == 0 : a.lower[1] + 1 == (1 << a.level)) &&
            (b.root ? b.lower[0] == 0 : b.lower[1] + 1 == (1 << b.level)) &&
            face.ownerFace == (a.root ? 0 : 3) && face.peerFace == (a.root ? 3 : 0),
            "incorrect core to +Y seam");
        bool const split = b.level == a.level + 1;
        require((split && (face.tile == 0 || face.tile == 1)) ||
            (a.level == b.level && face.tile == -1), "incorrect seam tile");
        auto const left = [](Leaf const &cell) {
            int const width = 16 >> cell.level;
            return cell.root ? 16 - (cell.lower[1] + 1) * width : cell.lower[0] * width;
        };
        int const width = 16 >> b.level;
        int const tile = split ? (a.root ? 1 - face.tile : face.tile) : 0;
        require(left(a) + tile * width == left(b), "misaligned seam tile");
        unsigned const mask = ((1u << width) - 1) << left(b);
        require(!(covered & mask), "overlapping seam tiles");
        covered |= mask;
        if (split) hanging |= mask;
    }
    require(covered == 0xffffu, "incomplete core to +Y seam");
    constexpr int crossing = int(16 * (0.5 - 0.14 + 0.54 * 0.12));
    return (hanging & (1u << crossing)) != 0;
}

void replay(bool writing, char const *restart) {
    Run::Parameters const p{};
    int passes = 0;
    auto run = restart ? Checkpoint::load(restart, p) : Run(p, [&](auto const &) { ++passes; });
    require(run.parameters() == p && (restart || (passes == 2 && run.ledger().steps == 0)),
        "initial conditions");
    if (writing) require(std::filesystem::create_directory("snapshots"), "occupied output path");
    auto const &h = run.ledger();
    Count const start = h.steps;
    bool crossed = false;
    int later = 0;
    Run::Op::Scratch work;
    for (;;) {
        bool const hanging = endpoint(run);
        if (writing && (h.steps == 0 || h.steps == 9 || h.steps == 16 || h.steps == 64)) {
            auto const path = "snapshots/" + std::to_string(h.steps) + ".h5";
            Checkpoint::save(path, run);
            checkFile(path, run);
        }
        if (run.finished()) break;
        auto const old = h;
        run.advance(work);
        double const stop = (old.event + 1) / 32.;
        bool const tick = h.time == stop;
        bool const changed = h.splits != old.splits || h.merges != old.merges;
        require(h.steps == old.steps + 1 && h.time > old.time && h.time <= stop &&
            h.lastDt <= stop - old.time &&
            h.time == (h.lastDt == stop - old.time ? stop : old.time + h.lastDt) &&
            h.event == old.event + tick && (!changed || tick) &&
            h.splits >= old.splits && h.merges >= old.merges, "step or event repeated");
        if (h.steps == 16) require(changed, "missing event-two transfer");
        if (changed && h.steps > 16) ++later;
        if (old.time < 0.12 && h.time >= 0.12) crossed = hanging;
    }
    if (start <= 16) require(crossed && later == 4, "incomplete moving seam replay");
}

}    // namespace

int main(int argc, char **argv) {
    H5::Exception::dontPrint();
    try {
        std::cout.exceptions(std::ios::badbit | std::ios::failbit);
        std::string_view const mode = argc > 1 ? argv[1] : "";
        if (argc == 2 && (mode == "reference" || mode == "write"))
            replay(mode == "write", nullptr);
        else if (argc == 3 && mode == "read")
            replay(false, argv[2]);
        else
            throw std::invalid_argument("expected reference, write, or read FILE");
        std::cout.flush();
        return 0;
    } catch (H5::Exception const &e) {
        std::cerr << e.getDetailMsg() << '\n';
    } catch (std::exception const &e) {
        std::cerr << e.what() << '\n';
    }
    return 1;
}
