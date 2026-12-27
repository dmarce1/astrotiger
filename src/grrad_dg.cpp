#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "grrad_dg.hpp"
#include "grrad_spectrum.hpp"

namespace grrad {

Nodal::Rule Nodal::rule(std::size_t n) {
    Rule r;
    // Nodes and weights on [0,1]. Barycentric differentiation is exact
    // for degree n-1, including the endpoint derivative rows.
    switch (n) {
    case 1:
        r.x = {0.5};
        r.w = {1};
        break;
    case 2:
        r.x = {0, 1};
        r.w = {0.5, 0.5};
        break;
    case 3:
        r.x = {0, 0.5, 1};
        r.w = {1. / 6, 2. / 3, 1. / 6};
        break;
    case 4:
        r.x = {0, 0.5 - 0.5 / std::sqrt(5.), 0.5 + 0.5 / std::sqrt(5.), 1};
        r.w = {1. / 12, 5. / 12, 5. / 12, 1. / 12};
        break;
    default:
        throw std::invalid_argument("GR radiation DG requires 1..4 nodes per direction");
    }
    std::array<double, 4> b{};
    for (std::size_t i = 0; i < n; ++i) {
        b[i] = 1;
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j) {
                b[i] /= r.x[i] - r.x[j];
            }
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i != j) {
                r.d[i][j] = (b[j] / b[i]) / (r.x[i] - r.x[j]);
                r.d[i][i] -= r.d[i][j];
            }
        }
    }
    return r;
}

Nodal::Nodal(Transport &transport, Shape dims, Shape order, Vec const &dx)
  : tr(transport), cells(dims), orders(order), width(dx), flux(3 * tr.fields()), local(tr.fields()) {
    for (int d = 0; d < 3; ++d) {
        rules[d] = rule(orders[d]);
        stride[d] = nodes;
        nodes *= orders[d];
    }
    points = nodes;
    for (int d = 0; d < 3; ++d) {
        if (!cells[d] || !(width[d] > 0 && std::isfinite(width[d])) ||
            points > std::numeric_limits<std::size_t>::max() / cells[d]) {
            throw std::invalid_argument("Invalid radiation DG mesh");
        }
        step[d] = points;
        points *= cells[d];
    }
}

Vec Nodal::position(std::size_t point) const {
    if (point >= points) {
        throw std::out_of_range("Invalid radiation DG point");
    }
    Vec x{};
    for (int d = 0; d < 3; ++d) {
        auto const cell = point / step[d] % cells[d], j = point / stride[d] % orders[d];
        x[d] = width[d] * (cell + rules[d].x[j]);
    }
    return x;
}

double Nodal::volume(std::size_t point) const {
    if (point >= points) {
        throw std::out_of_range("Invalid radiation DG point");
    }
    double result = 1;
    for (int d = 0; d < 3; ++d) {
        result *= width[d] * rules[d].w[point / stride[d] % orders[d]];
    }
    return result;
}

double Nodal::rhs(std::span<fo_ccz4::State const> geometry, std::span<double const> u,
    std::span<double> rate, std::span<Material const> matter,
    std::span<radiation::FrequencyGroup const> groups, std::span<State> gasGain,
    std::span<Moments> stress) {
    auto const nf = tr.fields(), bands = std::max<std::size_t>(1, groups.size());
    if (u.data() == rate.data() || u.size() != rate.size() || u.size() % points ||
        u.size() / points / bands != nf || (u.size() / points) % bands ||
        (geometry.size() != 1 && geometry.size() != points)
        || (!matter.empty() && matter.size() != 1 && matter.size() != points)
        || (!gasGain.empty() && gasGain.size() != points)
        || (!stress.empty() && stress.size() != points)) {
        throw std::invalid_argument("Inconsistent GR radiation DG stage storage");
    }
    std::size_t const count = bands * nf;
    bool const spectral = bands > 1;
    if (!groups.empty()) {
        (void)spectralFactor(groups);
    }
    if (spectral) {
        red.resize(count);
        blue.resize(count);
        transfer.resize(count);
    }
    std::ranges::fill(rate, 0);
    std::ranges::fill(gasGain, State{});
    std::ranges::fill(stress, Moments{});
    Vec speed{};
    for (auto const &g : geometry) {
        Frame const frame(g);
        for (int d = 0; d < 3; ++d) {
            speed[d] = std::max(speed[d], frame.speed(d));
        }
    }
    double inverseStep = 0;
    for (int d = 0; d < 3; ++d) {
        if (cells[d] != 1 || orders[d] != 1) {
            inverseStep += orders[d] * orders[d] * speed[d] / width[d];
        }
    }
    for (std::size_t i = 0; i < points; ++i) {
        Frame const frame(geometry[geometry.size() == 1 ? 0 : i]);
        Material const mat = matter.empty() ? Material{} : matter[matter.size() == 1 ? 0 : i];
        if (!groups.empty() && (mat.absorption != 0 || mat.scattering != 0)) {
            throw std::invalid_argument("Use spectrumRate at each multigroup DG node");
        }
        for (std::size_t b = 0; b < bands; ++b) {
            auto const offset = i * count + b * nf;
            auto const part = [&](auto &buffer) {
                return spectral ? std::span<double>(buffer).subspan(b * nf, nf) : std::span<double>{};
            };
            State recoil{};
            auto const m = tr.evaluate(frame, u.subspan(offset, nf), local, flux, mat, &recoil,
                part(blue), part(red));
            if (!gasGain.empty()) {
                for (int k = 0; k < 4; ++k) {
                    gasGain[i][k] += recoil[k];
                }
            }
            if (!stress.empty()) {
                stress[i].energy += m.energy;
                for (int k = 0; k < 3; ++k) {
                    stress[i].flux[k] += m.flux[k];
                    for (int l = 0; l < 3; ++l) {
                        stress[i].pressure[k][l] += m.pressure[k][l];
                    }
                }
            }
            for (std::size_t k = 0; k < nf; ++k) {
                rate[offset + k] += local[k];
            }
            for (int d = 0; d < 3; ++d) {
                auto const n = orders[d], h = stride[d], j = i / h % n;
                if (cells[d] == 1 && n == 1) {
                    continue;
                }
                auto const &r = rules[d];
                auto const line = i - j * h;
                auto const scatter = [&](std::size_t point, double factor) {
                    auto const dest = point * count + b * nf;
                    for (std::size_t k = 0; k < nf; ++k) {
                        rate[dest + k] += factor * flux[d * nf + k];
                    }
                };
                // Assemble by columns. At every interface the two endpoints
                // supply half of the same central flux and share one LLF jump.
                if (n > 1) {
                    for (std::size_t row = 0; row < n; ++row) {
                        scatter(line + row * h, -r.d[row][j] / width[d]);
                    }
                }
                auto const cell = i / step[d] % cells[d];
                double const lift = 0.5 / (width[d] * r.w[j]);
                if (j == 0) {
                    std::size_t const left = (cell ? line - step[d] :
                        line + (cells[d] - 1) * step[d]) + (n - 1) * h;
                    scatter(i, -lift);
                    scatter(left, -lift);
                }
                if (j == n - 1) {
                    std::size_t const right = cell + 1 < cells[d] ? line + step[d] :
                        line - (cells[d] - 1) * step[d];
                    scatter(i, lift);
                    scatter(right, lift);
                    auto const other = right * count + b * nf;
                    for (std::size_t k = 0; k < nf; ++k) {
                        double const jump = lift * speed[d] * (u[other + k] - u[offset + k]);
                        rate[offset + k] += jump;
                        rate[other + k] -= jump;
                    }
                }
            }
        }
        if (spectral) {
            std::ranges::fill(transfer, 0);
            redshift(groups, blue, red, transfer);
            for (std::size_t b = 0; b < bands; ++b) {
                tr.pack(frame, std::span<double const>(transfer).subspan(b * nf, nf), local);
                for (std::size_t k = 0; k < nf; ++k) {
                    rate[i * count + b * nf + k] += local[k];
                }
            }
        }
    }
    return inverseStep == 0 ? std::numeric_limits<double>::infinity() : 1 / inverseStep;
}

} // namespace grrad
