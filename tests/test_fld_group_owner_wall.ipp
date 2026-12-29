// A uniform scattering ramp gives an independent control-volume check:
// take the change of each boundary plane and subtract its interior flux.
// Check both ends separately, since even a periodic solve conserves energy.
// See FLASH User's Guide §25.1, reflecting (zero normal flux), and the
// Levermore-Pomraning rational limiter used by the native FLD discretization.
namespace fixture {

constexpr double ramp(int g, int i) {
    return 1. + (g ? width - 1 - i : i) / 8.;
}

struct WallPlanes {
    std::array<double, 2 * width> sum{};
    std::size_t bytes = 0, packets = 0, faceBytes = 0, facePackets = 0;
    bool ok = true;
    void serialize(auto &ar, unsigned) {
        ar & sum & bytes & packets & faceBytes & facePackets & ok;
    }
};

WallPlanes wallOwner(Token key, Token next, int axis, bool reflect) {
    Problem const p(2);
    auto &a = globalOptions.amr;
    a.threshold = .4;
    a.regridInterval = 1;
    auto const mesh = fld::initialLayout(width);
    auto const initial = [axis](int, Point const &x, std::span<double> row) {
        for (int g : {0, 1}) row[g] = ramp(g, x[axis]);
        row.back() = heat;
    };
    auto options = controls;
    if (reflect) options.boundary = fld::Boundary::reflecting;
    auto &slot = fld::groupOwners();
    double const dt = p.dt;
    if (!axis && reflect) {
        auto wrong = options;
        wrong.boundary = static_cast<fld::Boundary>(-1);
        auto const refuse = [&] {
            return rejected([&] { fld::GroupOwner invalid(mesh, width, 1., p.medium(), initial, wrong); });
        };
        require(refuse(), "unsupported FLD boundary");
        if (d::sites() > 1) {
            bool const last = d::rank() + 1 == d::sites();
            wrong.boundary = last ? fld::Boundary::periodic : fld::Boundary::reflecting;
            require(refuse(), "inconsistent FLD boundaries");
            fld::GroupOwner opened(mesh, width, 1., p.medium(), initial, controls);
            fld::GroupOwner closed(mesh, width, 1., p.medium(), initial, options);
            auto &mixed = last ? opened : closed;
            require(rejected([&] { mixed.advance(dt, 1); }) && !mixed.haloBytes() &&
                !mixed.steps(), "mixed FLD calls reached a halo");
        }
    }
    slot.open(key, std::make_unique<fld::GroupOwner>(mesh, width, 1., p.medium(), initial, options));
    auto &owner = slot.get(key);
    auto const work = owner.advance(dt, 1);
    WallPlanes out;
    out.ok = work.diffusion.relativeResidual <= controls.tolerance && !work.materialSolves;
    out.bytes = work.haloBytes;
    out.packets = work.haloPackets;
    auto const values = owner.values();
    auto const peers = d::partition<3>(mesh, a.levels, d::sites(), false);
    std::size_t j = 0;
    for (std::size_t i = 0; i < mesh.size(); ++i) {
        if (peers[i] != d::rank()) continue;
        forEach(mesh[i].box, [&](Point const &x) {
            for (int g : {0, 1}) out.sum[g * width + x[axis]] += values[j + g];
            out.ok &= values[j + 2] == heat;
            j += 3;
        });
    }
    // Interior jumps are below half threshold. A wrap introduces a
    // large jump in each band, even though the gray sum is constant.
    auto const grid = fld::adaptGroups(key, next);
    out.ok &= grid.changed == !reflect;
    out.faceBytes = grid.faces.bytes;
    out.facePackets = grid.faces.packets;
    slot.close(grid.changed ? next : key);
    return out;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::wallOwner, groupWall_action);

namespace fixture {

void wallBalance(bool reflect) {
    auto const &sites = d::workerTargets();
    double defect = 0., smallest = 1., largest = 0., drift = 0.;
    std::size_t bytes = 0, packets = 0, faceBytes = 0, facePackets = 0;
    for (int axis = 0; axis < 3; ++axis) {
        auto const key = d::nextMeshToken(), next = d::nextMeshToken();
        std::vector<hpx::future<WallPlanes>> peers;
        for (std::size_t p = 1; p < sites.size(); ++p)
            peers.push_back(hpx::async<groupWall_action>(sites[p], key, next, axis, reflect));
        std::array<double, 2 * width> plane{};
        for (std::size_t p = 0; p < sites.size(); ++p) {
            auto const out = p ? peers[p - 1].get() : wallOwner(key, next, axis, reflect);
            require(out.ok, "wall gas, solve or tag mismatch");
            bytes += out.bytes;
            packets += out.packets;
            faceBytes += out.faceBytes;
            facePackets += out.facePackets;
            for (std::size_t j = 0; j < plane.size(); ++j)
                plane[j] += out.sum[j] / (width * width);
        }
        for (int g : {0, 1}) {
            double const tau = (g ? 3. : 100.) / width;
            auto const now = [&](int i) { return plane[g * width + i]; };
            // Transverse gradients vanish. Opacities and travel are
            // prescribed independently of the solver and never hit its cap.
            auto const flux = [&](int i, int j) {
                double const x = ramp(g, i), y = ramp(g, j);
                double const r = 2 * std::abs(x - y) / ((x + y) * tau);
                double const lambda = (2 + r) / (6 + 3 * r + r * r);
                return .0025 * width * lambda / tau * (now(i) - now(j));
            };
            double initial = 0., total = 0.;
            for (int i = 0; i < width; ++i) {
                require(std::isfinite(now(i)) && now(i) > 0., "bad wall plane");
                initial += ramp(g, i);
                total += now(i);
                double balance = ramp(g, i) - now(i);
                if (i) balance -= flux(i, i - 1);
                if (i + 1 < width) balance -= flux(i, i + 1);
                if (!i || i + 1 == width) {
                    smallest = std::min(smallest, std::abs(balance));
                    largest = std::max(largest, std::abs(balance));
                    if (!reflect) balance -= flux(i, width - 1 - i);
                }
                defect = std::max(defect, std::abs(balance));
            }
            drift = std::max(drift, std::abs(total / initial - 1.));
        }
    }
    std::printf("wall_balance=%s sites=%zu min_flux=%.9g max_flux=%.9g defect=%.9g drift=%.9g "
        "halo=%zu/%zu faces=%zu/%zu changed=%d\n", reflect ? "reflecting" : "periodic",
        sites.size(), smallest, largest, defect, drift, bytes, packets, faceBytes, facePackets, int(!reflect));
    require(defect < 5.e-12 && drift < 5.e-13 && (reflect ? largest < 5.e-12 : smallest > 1.e-5),
        "exterior flux or band energy");
    if (sites.size() > 1) require(bytes && packets && faceBytes && facePackets, "no remote wall work");
}

// fld::adapt is periodic. Independently enumerate the interior neighbors
// of each leaf for this small reflecting octree. Visit equal faces from
// the left and unequal faces from the fine side, without an exchange plan.
bool wallAdapt(fld::Layout &mesh, Fields &field, std::size_t stride) {
    auto const &a = getOptions().amr;
    auto const index = amr::validateLayout(mesh, width, a.levels);
    std::vector<std::size_t> offsets;
    std::size_t size = 0;
    for (auto const &patch : mesh) {
        offsets.push_back(size);
        size += stride * patch.box.volume();
    }
    require(size == field.size(), "invalid wall oracle");
    auto const row = [&](int p, Point const &x) {
        return field.data() + offsets[p] + stride * mesh[p].box.flatten(x);
    };
    std::vector<std::vector<Point>> tags(a.levels);
    auto const mark = [&](int level, Point const &x, double jump) {
        if (level && jump >= .5 * a.threshold) tags[level - 1].push_back(amr::parent(x));
        if (level < a.levels && jump >= a.threshold) tags[level].push_back(x);
    };
    for (int p = 0; p < int(mesh.size()); ++p) {
        auto const &[level, box] = mesh[p];
        int const n = width * amr::refinementPower(level);
        forEach(box, [&](Point const &x) {
            auto const u = row(p, x);
            for (int d = 0; d < 3; ++d) for (int dir : {-1, 1}) {
                Point y = x;
                y[d] += dir;
                if (y[d] < 0 || y[d] >= n) continue;
                int const q = box.contains(y) ? p : index.locate(mesh, level, y);
                int const other = mesh[q].level;
                if (other > level || (other == level && dir < 0)) continue;
                if (other < level) y = amr::parent(y);
                auto const v = row(q, y);
                double jump = 0.;
                for (std::size_t g = 0; g + 1 < stride; ++g)
                    if (u[g] != v[g]) jump = std::max(jump, std::abs(u[g] - v[g]) / std::max(u[g], v[g]));
                mark(level, x, jump);
                mark(other, y, jump);
            }
        });
    }
    auto next = amr::makeLayout<3>(width, std::move(tags), amr::LayoutMode::octree, a.blockSize);
    if (same(mesh, next)) return false;

    // Integrate the old piecewise-constant field over each new cell.
    // One sample per finest voxel reproduces volume weighting without
    // building a dense level or using the owner's recursive transfer.
    // Cf. Stone et al. (2020), doi:10.3847/1538-4365/ab929b.
    Fields mapped;
    mapped.reserve(next.size() * next.front().box.volume() * stride);
    std::vector<long double> sum(stride);
    for (auto const &[level, box] : next) {
        int const scale = amr::refinementPower(a.levels - level);
        amr::Region<3> const voxels(scale);
        forEach(box, [&](Point const &x) {
            std::fill(sum.begin(), sum.end(), 0.L);
            forEach(voxels, [&](Point y) {
                for (int d = 0; d < 3; ++d) y[d] += x[d] * scale;
                int const p = index.locate(mesh, a.levels, y);
                int const side = amr::refinementPower(a.levels - mesh[p].level);
                for (int &i : y) i /= side;
                auto const u = row(p, y);
                for (std::size_t g = 0; g < stride; ++g) sum[g] += u[g];
            });
            for (auto const s : sum) mapped.push_back(double(s / voxels.volume()));
        });
    }
    mesh.swap(next);
    field.swap(mapped);
    return true;
}

void wallTests(std::string const &mode) {
    wallBalance(true);
    wallBalance(false);
    evolutionCase(wallCase, mode);
}

}    // namespace fixture
