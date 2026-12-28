// Replay the first diffusion step on the twice-refined spectral spike.
// The small serial oracle supplies identical inputs before material exchange.
// Only norms, iteration counts and traffic return from each owner.
namespace fixture {

constexpr std::array spikeTolerance{fld::Options{}.tolerance, 1.e-12, controls.tolerance};
constexpr std::size_t spikeBands = 4, spikeWidth = spikeBands * (1 + spikeTolerance.size());

struct BandCheck {
    double residual = 0., point = 0., error2 = 0., input2 = 0.;
    std::size_t cycles = 0, bytes = 0, packets = 0;

    void serialize(auto &ar, unsigned) {
        ar & residual & point & error2 & input2 & cycles & bytes & packets;
    }
};

using SpikeChecks = std::array<BandCheck, spikeBands * spikeTolerance.size()>;

SpikeChecks spikeOwner(Token key, double travel, Fields const &rows) {
    auto &slot = fld::groupOwners();
    bool const valid = key && key == slot.key() && slot.get(key).steps() == 4 &&
        slot.get(key).fields() == spikeBands + 1 && rows.size() == slot.get(key).cells() * spikeWidth;
    require(!d::maximum({double(!valid), 0., 0., 0.})[0], "wrong spike replay");
    auto const &owner = slot.get(key);
    auto const &mesh = owner.layout();
    auto const setup = owner.setup();
    auto const peers = d::partition<3>(mesh, getOptions().amr.levels, d::sites(), false);
    auto const n = owner.cells();
    SpikeChecks result{};
    Fields band(2 * n);
    for (std::size_t t = 0; t < spikeTolerance.size(); ++t) {
        auto options = setup.options;
        options.tolerance = spikeTolerance[t];
        fld::Composite solver(mesh, width, 1., true, options);
        for (std::size_t g = 0; g < spikeBands; ++g) {
            for (std::size_t i = 0; i < n; ++i) band[2 * i] = rows[i * spikeWidth + g];
            auto &r = result[t * spikeBands + g];
            auto const bytes = solver.bytes(), packets = solver.packets();
            std::array const opacity{setup.medium.bands[g].extinction()};
            auto const solve = solver.advance(band, opacity, travel);
            r.residual = solve.relativeResidual;
            r.cycles = solve.cycles;
            r.bytes = solver.bytes() - bytes;
            r.packets = solver.packets() - packets;
            std::size_t i = 0;
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (peers[p] != d::rank()) continue;
                double const h = 1. / amr::refinementPower(mesh[p].level);
                double const volume = h * h * h;
                for (int j = 0; j < mesh[p].box.volume(); ++j, ++i) {
                    double const input = rows[i * spikeWidth + g];
                    double const serial = rows[i * spikeWidth + spikeBands * (1 + t) + g];
                    double const error = band[2 * i] - serial;
                    r.input2 += volume * input * input;
                    r.error2 += volume * error * error;
                    r.point = std::max(r.point, std::abs(error) / std::max(serial, 1.e-16));
                }
            }
        }
    }
    return result;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::spikeOwner, testSpikeOwner_action);

namespace fixture {

void spikeReplay(Token key, Adaptive const &p, Fields const &input) {
    auto const &mesh = fld::groupOwners().get(key).layout();
    auto const peers = d::partition<3>(mesh, getOptions().amr.levels, d::sites(), false);
    std::vector<Fields> rows(d::sites());
    double const travel = getCodeConstants().c * p.dt / p.physics.medium().lightRatio;
    std::vector<std::size_t> sizes(d::sites());
    std::size_t cells = 0, sent = 0;
    for (std::size_t j = 0; j < mesh.size(); ++j) {
        sizes[peers[j]] += spikeWidth * mesh[j].box.volume();
        cells += mesh[j].box.volume();
    }
    for (std::size_t i = 0; i < rows.size(); ++i) rows[i].resize(sizes[i]);
    require(cells == 2024 && input.size() == cells * (spikeBands + 1), "spike mesh control");
    // Stream one band through the serial solver. Store just each site's
    // four inputs and the three matching reference spectra per cell.
    std::array<fld::Result, spikeBands * spikeTolerance.size()> serialChecks;
    Fields band(2 * cells);
    std::vector<std::size_t> cursor(d::sites());
    for (std::size_t t = 0; t < spikeTolerance.size(); ++t) {
        auto options = p.options;
        options.tolerance = spikeTolerance[t];
        fld::Composite serial(mesh, width, 1., false, options);
        for (std::size_t g = 0; g < spikeBands; ++g) {
            for (std::size_t i = 0; i < cells; ++i) band[2 * i] = input[(spikeBands + 1) * i + g];
            std::array const opacity{p.physics.spectrum.bands[g].extinction()};
            serialChecks[t * spikeBands + g] = serial.advance(band, opacity, travel);
            std::fill(cursor.begin(), cursor.end(), g);
            std::size_t i = 0;
            for (std::size_t j = 0; j < mesh.size(); ++j) {
                auto const peer = peers[j];
                auto &at = cursor[peer];
                for (int k = 0; k < mesh[j].box.volume(); ++k, ++i) {
                    if (!t) rows[peer][at] = input[(spikeBands + 1) * i + g];
                    rows[peer][at + (t + 1) * spikeBands] = band[2 * i];
                    at += spikeWidth;
                }
            }
        }
    }
    std::vector<hpx::future<SpikeChecks>> pending;
    auto const &targets = d::workerTargets();
    for (std::size_t site = 1; site < d::sites(); ++site) {
        sent += rows[site].size() * sizeof(double);
        pending.push_back(hpx::async<testSpikeOwner_action>(targets[site], key, travel, std::move(rows[site])));
    }
    auto all = spikeOwner(key, travel, rows.front());
    for (auto &f : pending) {
        auto const from = f.get();
        for (std::size_t i = 0; i < all.size(); ++i) {
            auto &r = all[i];
            auto const &a = from[i];
            require(r.cycles == a.cycles && r.residual == a.residual, "inconsistent spike PCG");
            r.point = std::max(r.point, a.point);
            r.input2 += a.input2;
            r.error2 += a.error2;
            r.bytes += a.bytes;
            r.packets += a.packets;
        }
    }
    auto const *mode = std::getenv("OCTOII_GROUP_SPIKE");
    bool const diagonal = std::string(mode) == "diagonal";
    std::printf("spike_input=%s sites=%zu cells=%zu oracle_bytes=%zu\n", mode, d::sites(), cells, sent);
    for (std::size_t i = 0; i < all.size(); ++i) {
        auto const &r = all[i];
        auto const ref = serialChecks[i];
        auto const tol = spikeTolerance[i / spikeBands];
        double const l2 = std::sqrt(r.error2 / r.input2);
        std::printf("spike_band=%zu sites=%zu preconditioner=%s tol=%.0e residual=%.9g "
            "serial=%.9g l2=%.9g point=%.9g cycles=%zu/%zu halo=%zu/%zu pointwise=%s\n", 1 + i % spikeBands,
            d::sites(), mode, tol, r.residual, ref.relativeResidual, l2, r.point, r.cycles,
            ref.cycles, r.bytes, r.packets, r.point <= 5.e-10 ? "PASS" : "FAIL");
        // On this shared input, A = V + positive semidefinite face terms.
        // Each volume norm error is bounded by its residual, up to roundoff.
        require(r.input2 > 0 && r.residual <= tol && ref.relativeResidual <= tol &&
            l2 <= r.residual + ref.relativeResidual + 32 * std::numeric_limits<double>::epsilon(),
            "common-input spike norm");
        if (diagonal || d::sites() == 1) require(r.point <= 1.e-13, "diagonal or serial control");
        if (i >= spikeBands) require(r.point <= 5.e-10, "tight spike pointwise error");
        if (i % spikeBands == 2) require(!r.cycles && !r.point, "constant scattering band changed");
        else require(r.cycles && (d::sites() == 1 || (r.bytes && r.packets)), "missing spike work");
    }
}

void spikeTests(std::string const &mode) {
    require(mode == "owner" || mode == "diagonal", "unknown spike control");
    auto const nominal = checkAdaptive(1, false, spikeReplay);
    auto const tight = checkAdaptive(1, true);
    std::printf("spike_trajectory=%s sites=%zu nominal=%.12g tight=%.12g\n",
        mode.c_str(), d::sites(), nominal, tight);
    if (mode == "diagonal") require(nominal <= 1.e-13 && tight <= 1.e-13, "diagonal spike trajectory");
}

}    // namespace fixture
