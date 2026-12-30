#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "grrad.hpp"
#include "grrad_boost.hpp"
#include "grrad_validated.hpp"

namespace grrad {
namespace {

fo_ccz4::AdmData physical(fo_ccz4::State const &g) {
    using namespace fo_ccz4;
    AdmData a;
    a.lapse = std::exp(g[logAlpha]);
    double const scale = std::exp(-2 * g[logPhi]);
    for (int i = 0; i < 3; ++i) {
        a.shift[i] = g[beta + i];
        a.dLapse[i] = a.lapse * g[A + i];
        for (int j = 0; j < 3; ++j) {
            a.dShift[i][j] = g[B(i, j)];
        }
        for (int j = i; j < 3; ++j) {
            int const ij = metric(i, j);
            a.spatial[ij] = scale * g[ij];
            a.extrinsic[ij] = scale * g[at(i, j)] + a.spatial[ij] * g[K] / 3;
            for (int k = 0; k < 3; ++k) {
                a.dSpatial[k][ij] = 2 * scale * (g[D(k, i, j)] - g[P + k] * g[ij]);
            }
        }
    }
    return a;
}

Vec multiply(Mat const &a, Vec const &x) {
    return {dot(a[0], x), dot(a[1], x), dot(a[2], x)};
}

Vec transpose(Mat const &a, Vec const &x) {
    Vec out{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[j] += a[i][j] * x[i];
        }
    }
    return out;
}

// Differentiate L L^T = gamma in lower triangle order.
Mat derivative(Mat const &l, Mat const &dg) {
    Mat dl{};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = dg[i][j];
            for (int k = 0; k < j; ++k) {
                sum -= dl[i][k] * l[j][k] + l[i][k] * dl[j][k];
            }
            dl[i][j] = i == j ? sum / (2 * l[i][i]) : (sum - l[i][j] * dl[j][j]) / l[j][j];
        }
    }
    return dl;
}

} // namespace

double dot(Vec const &a, Vec const &b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

double lorentz(Vec const &v) {
    double const v2 = dot(v, v);
    if (!(v2 < 1)) {
        throw std::domain_error("Radiation requires a timelike material velocity");
    }
    return 1 / std::sqrt(1 - v2);
}

Force boost(Force const &f, Vec const &v) {
    return detail::boostVector(f, v, lorentz(v));
}

Moments boost(Moments const &m, Vec const &v) {
    // R' = Lambda R Lambda^T. The spatial block of Lambda is I + a v v^T.
    double const w = lorentz(v), a = w * (w / (w + 1));
    Vec const pv = multiply(m.pressure, v);
    double const vpv = dot(v, pv), vf = dot(v, m.flux);
    double const b = w * w * m.energy + 2 * w * a * vf + a * a * vpv;
    // Each mixed component contributes to a whole row and column.
    Vec mixed{};
    for (int i = 0; i < 3; ++i) {
        mixed[i] = w * m.flux[i] + a * pv[i];
    }
    double const factor = w * (m.energy + vf) + a * (vf + vpv);
    Moments out;
    out.energy = w * w * (m.energy + 2 * vf + vpv);
    for (int i = 0; i < 3; ++i) {
        out.flux[i] = w * (m.flux[i] + pv[i] + v[i] * factor);
        for (int j = 0; j < 3; ++j) {
            out.pressure[i][j] = m.pressure[i][j] + b * v[i] * v[j]
                + v[i] * mixed[j] + v[j] * mixed[i];
        }
    }
    return out;
}

Frame::Frame(fo_ccz4::State const &g) : Frame(physical(g)) {}

Frame::Frame(fo_ccz4::AdmData const &data) : adm(data), volume(1) {
    if (!(adm.lapse > 0 && std::isfinite(adm.lapse))) {
        throw std::domain_error("Invalid radiation lapse");
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j <= i; ++j) {
            int const ij = fo_ccz4::metric(i, j);
            double entry = adm.spatial[ij];
            metric[i][j] = metric[j][i] = entry;
            for (int k = 0; k < j; ++k) {
                entry -= L[i][k] * L[j][k];
            }
            if (i == j) {
                if (!(entry > 0 && std::isfinite(entry))) {
                    throw std::domain_error("Radiation metric must be positive definite");
                }
                L[i][i] = std::sqrt(entry);
                volume *= L[i][i];
            } else {
                L[i][j] = entry / L[j][j];
            }
        }
        invL[i][i] = 1 / L[i][i];
        for (int j = 0; j < i; ++j) {
            for (int k = j; k < i; ++k) {
                invL[i][j] -= L[i][k] * invL[k][j] / L[i][i];
            }
        }
    }
#ifndef NDEBUG
    for (int i = 0; i < 3; ++i) {
        if (!std::isfinite(adm.shift[i]) || !std::isfinite(adm.dLapse[i])) {
            throw std::domain_error("Invalid radiation gauge");
        }
        for (int j = 0; j < 3; ++j) {
            int const ij = fo_ccz4::metric(i, j);
            if (!std::isfinite(adm.dShift[i][j]) || !std::isfinite(adm.extrinsic[ij])) {
                throw std::domain_error("Invalid radiation shift derivative or curvature");
            }
            for (int k = 0; k < 3; ++k) {
                if (!std::isfinite(adm.dSpatial[k][ij])) {
                    throw std::domain_error("Invalid radiation metric derivative");
                }
            }
        }
    }
#endif
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int k = 0; k < 3; ++k) {
                inverse[i][j] += invL[k][i] * invL[k][j];
            }
        }
    }
    if (!(volume > 0 && std::isfinite(volume))) {
        throw std::domain_error("Invalid radiation volume");
    }
}

Vec Frame::toLocal(Vec const &x) const { return transpose(L, x); }
Vec Frame::toCoord(Vec const &x) const { return transpose(invL, x); }
Vec Frame::lower(Vec const &x) const { return multiply(L, x); }
Vec Frame::fromCov(Vec const &x) const { return multiply(invL, x); }

double Frame::speed(int d) const {
    double const b = adm.shift.at(d);
    return std::abs(b) + adm.lapse * std::sqrt(inverse[d][d]);
}

// Hamiltonian H = alpha |p| - beta^i p_i. Differentiate p_i = nu L_ia n^a
// along the ray. The advective beta*d gamma cancels in the ADM metric rate.
Ray Frame::ray(Vec const &n) const {
    Ray r;
    Vec const l = toCoord(n), p = lower(n);
    Vec dp{};
    Mat dg{};
    double const alpha = adm.lapse;
    Vec streaming{};
    for (int i = 0; i < 3; ++i) {
        streaming[i] = alpha * l[i];
        r.velocity[i] = streaming[i] - adm.shift[i];
        r.drift -= l[i] * adm.dLapse[i];
        dp[i] = -adm.dLapse[i] + dot(p, adm.dShift[i]);
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            int const ij = fo_ccz4::metric(i, j);
            r.drift += streaming[i] * l[j] * adm.extrinsic[ij];
            dg[i][j] = -2 * alpha * adm.extrinsic[ij]
                + dot(metric[i], adm.dShift[j]) + dot(metric[j], adm.dShift[i]);
            for (int k = 0; k < 3; ++k) {
                dg[i][j] += streaming[k] * adm.dSpatial[k][ij];
                dp[k] += 0.5 * alpha * l[i] * l[j] * adm.dSpatial[k][ij];
            }
        }
    }
    Vec const dl = multiply(derivative(L, dg), n);
    for (int i = 0; i < 3; ++i) {
        dp[i] -= dl[i] + r.drift * p[i];
    }
    r.angular = fromCov(dp);
    return r;
}

State Frame::pack(double energy, Vec const &flux) const {
    Vec const p = lower(flux);
    return {volume * energy, volume * p[0], volume * p[1], volume * p[2]};
}

State Frame::source(Force const &f) const {
    State s = pack(f.energy, f.momentum);
    for (double &v : s) {
        v *= adm.lapse;
    }
    return s;
}

State Frame::flux(Moments const &m, int axis) const {
    double const b = adm.shift.at(axis);
    // Only the normal component of each transformed vector enters a face.
    Vec const normal{invL[0][axis], invL[1][axis], invL[2][axis]};
    Vec row{};
    for (int i = 0; i < 3; ++i) {
        row[i] = adm.lapse * dot(normal, m.pressure[i]) - b * m.flux[i];
    }
    return pack(adm.lapse * dot(normal, m.flux) - b * m.energy, row);
}

State Frame::geometry(Moments const &m) const {
    Vec const p = lower(m.flux), f = toCoord(m.flux);
    State s{};
    Mat mixed{};
    for (int i = 0; i < 3; ++i) {
        mixed[i] = toCoord(m.pressure[i]);
        s[i + 1] = dot(p, adm.dShift[i]) - m.energy * adm.dLapse[i];
    }
    s[0] = -dot(f, adm.dLapse);
    for (int i = 0; i < 3; ++i) {
        Vec const row = toCoord({mixed[0][i], mixed[1][i], mixed[2][i]});
        for (int j = 0; j <= i; ++j) {
            int const ij = fo_ccz4::metric(i, j);
            double const stress = (i == j ? 1 : 2) * adm.lapse * row[j];
            s[0] += stress * adm.extrinsic[ij];
            for (int k = 0; k < 3; ++k) {
                s[k + 1] += 0.5 * stress * adm.dSpatial[k][ij];
            }
        }
    }
    for (double &v : s) {
        v *= volume;
    }
    return s;
}

Moments Frame::m1(State const &u) const {
    return grrad::m1(u[0] / volume, fromCov({u[1] / volume, u[2] / volume, u[3] / volume}));
}

Moments m0(double energy, Vec const &v) {
    double const w = lorentz(v);
    if (!(energy >= 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M0 radiation energy");
    }
    double const j = 3 * energy / (4 * w * w - 1);
    Moments rest{j};
    for (int i = 0; i < 3; ++i) {
        rest.pressure[i][i] = j / 3;
    }
    return boost(rest, v);
}

Moments m1(double energy, Vec const &flux) {
    // Three-argument hypot may return zero when the leading component
    // vanishes and an unordered component is skipped by the scale search.
    for (double component : flux) {
        if (!std::isfinite(component)) {
            throw std::domain_error("M1 requires finite radiation flux");
        }
    }
    double const norm = std::hypot(flux[0], flux[1], flux[2]);
    if (!(energy >= 0 && std::isfinite(energy) && std::isfinite(norm)
            && norm <= energy * (1 + 64 * std::numeric_limits<double>::epsilon()))) {
        throw std::domain_error("M1 requires 0 <= |F| <= E");
    }
    if (energy == 0) {
        return {};
    }
    // Levermore's boosted isotropic field. This form is regular at F = 0.
    double const f = std::min(norm / energy, 1.0);
    double const root = std::sqrt(4 - 3 * f * f);
    Moments out{energy, flux};
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out.pressure[i][j] = (3 / (2 + root)) * (flux[i] / energy) * flux[j];
        }
        out.pressure[i][i] += energy * (root - 1) / 3;
    }
    return out;
}

void Material::validate() const {
    detail::validateThermal(*this);
    detail::validateOpacity(absorption, scattering);
}

Force interaction(Moments const &m, Material const &matter) {
    matter.validate();
    return detail::interactionValidated(m, matter);
}

Force detail::interactionValidated(Moments const &m, Material const &matter) {
    Vec const &v = matter.velocity;
    auto const rest = boost(m, {-v[0], -v[1], -v[2]});
    Force s{matter.absorption * (matter.equilibrium - rest.energy)};
    for (int i = 0; i < 3; ++i) {
        s.momentum[i] = -(matter.scattering + matter.absorption) * rest.flux[i];
    }
    return boost(s, v);
}

template <int unit>
static void addStress(fo_ccz4::State &rhs, fo_ccz4::State const &g, Frame const &frame,
    Moments const &m, fo_ccz4::Parameters const &p) {
    using namespace fo_ccz4;
    double const scale = 8 * std::numbers::pi * frame.adm.lapse;
    double const phi2 = std::exp(2 * g[logPhi]);
    // Massless radiation has stress trace S=E. Project the trace-free part
    // after lowering both indices, as in valencia::detail::matterTerms.
    rhs[K] = unit * (rhs[K] / unit - scale * m.energy);
    rhs[theta] = unit * (rhs[theta] / unit - scale * p.e * p.e * m.energy);
    Vec const f = frame.toCoord(m.flux);
    Mat mixed{};
    for (int i = 0; i < 3; ++i) {
        mixed[i] = frame.lower(m.pressure[i]);
    }
    for (int i = 0; i < 3; ++i) {
        double const source = -2 * scale * f[i] / phi2;
        rhs[gammaHat + i] = unit * (rhs[gammaHat + i] / unit + source);
        if (!p.frozenShift) {
            rhs[driver + i] = unit * (rhs[driver + i] / unit + source);
        }
        Vec const row = frame.lower({mixed[0][i], mixed[1][i], mixed[2][i]});
        for (int j = i; j < 3; ++j) {
            auto &rate = rhs[at(i, j)];
            double const traceFree = row[j] - frame.metric[i][j] * m.energy / 3;
            rate = unit * (rate / unit - scale * phi2 * traceFree);
        }
    }
}

void addMatter(fo_ccz4::State &rhs, fo_ccz4::State const &g, Frame const &frame,
    Moments const &m, fo_ccz4::Parameters const &p) {
    // Lower both pressure indices and remove the trace in the same units.
    if (m.energy >= 0x1p1016) [[unlikely]] {
        Moments small = m;
        small.energy /= 256;
        for (int i = 0; i < 3; ++i) {
            small.flux[i] /= 256;
            for (double &x : small.pressure[i]) {
                x /= 256;
            }
        }
        return addStress<256>(rhs, g, frame, small, p);
    }
    addStress<1>(rhs, g, frame, m, p);
}

} // namespace grrad
