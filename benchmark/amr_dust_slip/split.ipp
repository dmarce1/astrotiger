// Matched linear controls for the right-going mode of Laibe & Price
// (2011), eq. 24. See README for the error decomposition and limitations.
namespace split {

using wave::Complex;
using wave::Fields;

Fields difference(Fields a, Fields const &b) {
    for (int i = 0; i < 4; ++i) a[i] -= b[i];
    return a;
}

void add(Fields &a, Fields const &b) {
    for (int i = 0; i < 4; ++i) a[i] += b[i];
}

// Exact gas acoustics and free pressureless dust transport of a Fourier
// coefficient. Drag preserves the sum and scales the velocity difference.
struct Interval {
    double cosine, beta, exactBeta;
    Complex sine, drift;

    Interval(double dt, double K)
      : cosine(std::cos(wave::k * dt)), beta(1 / (1 + 2 * K * dt)),
        exactBeta(std::exp(-2 * K * dt)), sine(0., -std::sin(wave::k * dt)),
        drift(0., -wave::k * dt) {}

    Fields transport(Fields const &q) const {
        return {cosine * q[0] + sine * q[1], cosine * q[1] + sine * q[0],
            q[2] + drift * q[3], q[3]};
    }

    Fields source(Fields q, double factor) const {
        Complex const impulse = (.5 * (1 - factor)) * (q[1] - q[3]);
        q[1] -= impulse;
        q[3] += impulse;
        return q;
    }

    Fields step(Fields const &q) const { return source(transport(q), beta); }
};

// Same two-column fit as wave::measure. The Gram matrix is global and
// geometry-only. Each owner applies its inverse to just its own moments.
// Consequently the sums are linear even if ownership changes on a remap.
Fields project(Run const &run) {
    Fields result;
    auto const fit = [&](auto const &mesh, int offset, auto const &read) {
        long double cc = 0, cs = 0, ss = 0, rc = 0, rs = 0, mc = 0, ms = 0;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            auto const &[level, box] = mesh.region(p);
            int const width = mesh.baseWidth() * amr::refinementPower(level);
            long double const dv = 1.L / (width * width * width);
            long double const area = box.span(0) * box.span(1);
            for (int z = box.lowerBound(2); z < box.upperBound(2); ++z) {
                auto const basis = wave::cell(width, z);
                long double const c = basis.real(), s = -basis.imag();
                long double const wc = dv * c, ws = dv * s;
                cc += area * wc * c;
                cs += area * wc * s;
                ss += area * ws * s;
                if (!mesh.owns(p)) continue;
                long double r = 0, m = 0;
                forEach(box.slice(2, z), [&](Point const &x) {
                    auto const [rho, momentum] = read(p, box.flatten(x));
                    r += rho - 1.;
                    m += momentum;
                });
                rc += wc * r;
                rs += ws * r;
                mc += wc * m;
                ms += ws * m;
            }
        }
        long double const inverse = 1 / (wave::amplitude * (cc * ss - cs * cs));
        auto const solve = [&](long double x, long double y) {
            return Complex{double((ss * x - cs * y) * inverse), double((cc * y - cs * x) * inverse)};
        };
        result[offset] = solve(rc, rs);
        result[offset + 1] = solve(mc, ms);
    };
    auto const &gas = run.gas();
    auto const &mesh = run.leaves();
    fit(gas, 0, [&](auto p, auto i) {
        auto const &u = gas.state(p);
        return std::pair{u[3][0][i], u[2][0][i]};
    });
    fit(mesh, 2, [&](auto p, auto i) {
        auto const &u = mesh.state(p)[i];
        return std::pair{u.rho, u.momentum[2]};
    });
    return result;
}

struct Audit {
    enum { Initial, Grid, Transport, Source, Count };
    std::array<Fields, Count> error{};
    Fields lie{}, implicit{}, prior{}, advected{};
    double K = 0;

    void begin(Run const &run, wave::Mode const &mode) {
        K = mode.K;
        prior = project(run);
        error[Initial] = prior;
        auto const scale = std::exp(mode.s * run.time());
        for (int i = 0; i < 4; ++i) lie[i] = implicit[i] = mode.field[i] * scale;
        if (!d::rank()) error[Initial] = difference(prior, implicit);
    }

    void regrid(Run const &run) {
        auto const q = project(run);
        add(error[Grid], difference(q, prior));
        prior = q;
    }

    void advance(Run const &run, double dt) {
        Interval const op(dt, K);
        lie = op.source(op.transport(lie), op.exactBeta);
        implicit = op.step(implicit);
        for (auto &e : error) e = op.step(e);
        // Transport defects still undergo this interval's implicit drag.
        add(error[Transport], op.source(difference(advected, op.transport(prior)), op.beta));
        prior = project(run);
        add(error[Source], difference(prior, op.source(advected, op.beta)));
    }

    void finish(Links const &links, Run const &run, wave::Mode const &mode,
        Fields const &fit, double start, bool frozen) const {
        std::vector<std::vector<double>> rows(links.sites);
        rows[0].reserve(8 * Count);
        for (auto const &field : error)
            for (auto const &v : field) {
                rows[0].push_back(v.real());
                rows[0].push_back(v.imag());
            }
        auto const all = d::exchange(std::move(rows));
        Links::checked([&] {
            if (links.me) return;
            std::array<Fields, Count> delta{};
            for (auto const &row : all) {
                require(row.size() == 8 * Count, "Incomplete split diagnostics");
                std::size_t i = 0;
                for (auto &field : delta)
                    for (auto &v : field) {
                        v += Complex{row[i], row[i + 1]};
                        i += 2;
                    }
            }
            Fields analytic, measured, reconstructed = implicit;
            for (auto const &e : delta) add(reconstructed, e);
            double closure = 0;
            for (int i = 0; i < 4; ++i) {
                analytic[i] = mode.field[i] * std::exp(mode.s * run.time());
                measured[i] = fit[i] / wave::amplitude;
                double const residual = std::abs(measured[i] - reconstructed[i]);
                require(residual < 1.e-12, "Split coefficients do not reconstruct the endpoint");
                closure = std::max(closure, residual);
            }
            auto const total = [](Fields const &q) { return q[1] + q[3]; };
            auto const damping = [&](Fields const &q) {
                return -std::log(std::abs(total(q) / total(mode.field))) / run.time();
            };
            // Signed in-phase amplitude deficits, additive unlike log rates.
            auto const loss = [&](Fields const &e) { return -(total(e) / total(analytic)).real(); };
            double const splitting = loss(difference(lie, analytic));
            double const integration = loss(difference(implicit, lie));
            double const full = loss(difference(measured, analytic));
            double sum = splitting + integration;
            for (auto const &e : delta) sum += loss(e);
            std::printf("split sites=%zu n=%d steps=%zu start=%g frozen=%d "
                        "alpha=%.10g lie=%.10g be=%.10g measured=%.10g "
                        "split=%g integration=%g initial=%g grid=%g transport=%g source=%g "
                        "total=%g closure=%g diagnostic_bytes=%zu\n",
                links.sites, run.gas().baseWidth(), run.steps(), start, int(frozen),
                -mode.s.real(), damping(lie), damping(implicit), damping(measured),
                splitting, integration, loss(delta[Initial]), loss(delta[Grid]),
                loss(delta[Transport]), loss(delta[Source]), full, closure,
                (links.sites - 1) * 8 * Count * sizeof(double));
            require(std::abs(sum - full) < 1.e-12 && damping(lie) > 0 && damping(implicit) > 0 &&
                (!frozen || loss(delta[Grid]) == 0.), "Invalid split budget");
        });
    }
};

}    // namespace split
