// Laibe & Price (2011), MNRAS 418, 1491, equations (19)-(24).
// https://arxiv.org/abs/1106.1736  Use one right-going acoustic root,
// with rho_g = rho_d = c_s = 1. The four perturbations below are
// gas density, gas axial momentum, dust density and dust axial momentum.
// At this equilibrium the linear momentum and velocity modes coincide.
using Complex = std::complex<double>;
using Fields = std::array<Complex, 4>;
constexpr double k = 2 * std::numbers::pi;
constexpr double amplitude = 1.e-4;
constexpr double gamma = Gas::State::kGamma;

struct Mode {
    double K;
    Complex s;
    Fields field;

    explicit Mode(double drag = 1.) : K(drag) {
        // With exp(s t + i k z), s^3 + 2K s^2 + k^2 (s + K) = 0.
        // Isolate the real root and factor it out by Vieta's relations.
        double lo = -2 * K, hi = -K;
        for (int i = 0; i < 54; ++i) {
            double const r = .5 * (lo + hi);
            if (std::fma(r * r, r + 2 * K, k * k * (r + K)) < 0) lo = r;
            else hi = r;
        }
        double const r = .5 * (lo + hi);
        // For large K the fast root approaches -2K. Use the cubic
        // itself to evaluate -(r+2K)/2 without subtractive cancellation.
        double const decay = K > k ? .5 * k * k * (r + K) / (r * r) : -.5 * (r + 2 * K);
        s = {decay, -std::sqrt(std::fma(-decay, decay, -k * k * K / r))};
        Complex const velocity = Complex{0., 1.} * s / k;
        Complex const ratio = K / (s + K);
        field = {1., velocity, ratio, ratio * velocity};
        require(s.real() < 0 && s.imag() < 0 &&
            std::abs(s * (field[1] + field[3]) + Complex{0., k}) < 1.e-14 &&
            std::abs((1. + s / K) * field[2] - 1.) < 1.e-14 &&
            (K != 1. || std::abs((s + 1.) * field[1] + Complex{0., k} - field[3]) < 1.e-14),
            "Incorrect DUSTYWAVE branch");
    }

    double heat(double first, double last) const {
        // Integral of K (vg - vd)^2 over the periodic volume and time.
        double const rate = 2 * s.real();
        return .5 * K * amplitude * amplitude * std::norm(field[1] - field[3]) *
            std::exp(rate * first) * std::expm1(rate * (last - first)) / rate;
    }
};

// Exact average of exp(i k z) on a leaf of width 1 / width.
Complex cell(int width, int z) {
    double const half = .5 * k / width;
    return std::polar(std::sin(half) / half, (2 * z + 1) * half);
}

// Each locality contributes just seven scalars per mesh. Fit the two
// cell-averaged basis functions in the volume norm. On unequal cells
// these columns need neither be orthogonal nor have the same norm.
struct Fit {
    long double cc = 0, cs = 0, ss = 0, rc = 0, rs = 0, mc = 0, ms = 0;

    void add(Complex basis, long double volume, double rho, double momentum) {
        long double const c = basis.real(), b = -basis.imag();
        long double const wc = volume * c, wb = volume * b;
        cc += wc * c;
        cs += wc * b;
        ss += wb * b;
        rc += wc * (rho - 1.);
        rs += wb * (rho - 1.);
        mc += wc * momentum;
        ms += wb * momentum;
    }

    void append(std::vector<double> &row) const {
        for (auto x : {cc, cs, ss, rc, rs, mc, ms}) row.push_back(double(x));
    }
};

struct Error {
    double magnitude = 0, phase = 0, relative = 0;
};

Error measure(Links const &links, Run const &run, Mode const &mode, Fields *measured = nullptr) {
    auto const &gas = run.gas();
    auto const &dust = run.leaves();
    int const base = gas.baseWidth();
    std::vector<std::vector<double>> rows(links.sites);
    rows[0].reserve(14);
    auto const collect = [&](auto const &mesh, auto const &read) {
        Fit fit;
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &[level, box] = mesh.region(p);
            int const width = base * amr::refinementPower(level);
            long double const volume = 1.L / (width * width * width);
            for (int z = box.lowerBound(2); z < box.upperBound(2); ++z) {
                auto const basis = cell(width, z);
                forEach(box.slice(2, z), [&](Point const &x) {
                    auto const [rho, momentum] = read(p, box.flatten(x));
                    fit.add(basis, volume, rho, momentum);
                });
            }
        }
        fit.append(rows[0]);
    };
    collect(gas, [&](auto p, auto i) {
        auto const &u = gas.state(p);
        return std::pair{u[3][0][i], u[2][0][i]};
    });
    collect(dust, [&](auto p, auto i) {
        auto const &u = dust.state(p)[i];
        return std::pair{u.rho, u.momentum[2]};
    });

    auto const values = d::exchange(std::move(rows));
    Error worst;
    Links::checked([&] {
        if (links.me) return;
        std::array<double, 14> a{};
        for (auto const &row : values) {
            require(row.size() == a.size(), "Missing wave fit");
            for (std::size_t i = 0; i < a.size(); ++i) a[i] += row[i];
        }
        constexpr char const *names[] = {"gas_rho", "gas_mz", "dust_rho", "dust_mz"};
        Complex const factor = amplitude * std::exp(mode.s * run.time());
        for (int f = 0; f < 4; ++f) {
            auto const *p = a.data() + 7 * (f / 2);
            auto const *q = p + 3 + 2 * (f % 2);
            double const det = std::fma(p[0], p[2], -p[1] * p[1]);
            require(det > .1, "Degenerate wave fit");
            Complex const fit{std::fma(p[2], q[0], -p[1] * q[1]) / det,
                std::fma(p[0], q[1], -p[1] * q[0]) / det};
            if (measured) (*measured)[f] = fit;
            Complex const target = factor * mode.field[f];
            Complex const relative = fit / target;
            double const mag = std::abs(relative) - 1., phase = std::arg(relative);
            require(std::isfinite(mag) && std::isfinite(phase), "Nonfinite wave mode");
            worst.magnitude = std::max(worst.magnitude, std::abs(mag));
            worst.phase = std::max(worst.phase, std::abs(phase));
            worst.relative = std::max(worst.relative, std::abs(relative - 1.));
            std::printf("mode sites=%zu n=%d t=%g %s amp=%.10g ref=%.10g phase=%.10g "
                        "ref_phase=%.10g amp_err=%g phase_err=%g\n",
                links.sites, base, run.time(), names[f], std::abs(fit), std::abs(target),
                std::arg(fit), std::arg(target), mag, phase);
        }
    });
    return worst;
}
