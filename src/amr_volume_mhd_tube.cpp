#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_volume_mhd_tube.hpp"
#include "amr_volume_mhd_tube_mesh.hpp"
#include "amr_workers.hpp"

namespace amr::volume_mhd_tube {

using Packets = std::vector<std::vector<double>>;

static void localPhase(auto const& operation) {
    bool failed = false;
    try {
        operation();
    } catch (...) {
        failed = true;
    }
    if (distributed::maximum({0, 0, 0, double(failed)})[3])
        throw std::runtime_error("3D MHD tube owner failed");
}

// Match ConstrainedGrid::initialize, including the native sphere cutoff
// and the order of all 64 midpoint samples. Sheet values are point data.
static State initialMean(Shock kind, ref::Point const& x, double h) {
    if (ref::tube(kind) || kind == Shock::sheet) return ref::shockState(kind, x);
    if (kind != Shock::ot) {
        double const r = std::hypot(x[0] - .5, x[1] - .5, x[2] - .5);
        double const reach = .5 * std::numbers::sqrt3 * h;
        if (r > .115 + reach || r < .1 - reach) return ref::shockState(kind, x);
    }
    State mean{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            for (int k = 0; k < 4; ++k) {
                auto const u = ref::shockState(kind, {x[0] + h * (i - 1.5) / 4,
                    x[1] + h * (j - 1.5) / 4, x[2] + h * (k - 1.5) / 4});
                for (int f = 0; f < 8; ++f) mean[f] += u[f] / 64;
            }
    return mean;
}

// Balsara (2001), section IV and eq. (5.4), https://arxiv.org/abs/astro-ph/0112150.
// Use the same subface areas and (y,z) order as the synchronized CT update.
static double restricted(int j, int k, auto const& field) {
    double b = 0;
    for (int y = 2 * j; y < 2 * j + 2; ++y)
        for (int z = 2 * k; z < 2 * k + 2; ++z)
            b += .25 * field(y, z);
    return b;
}

Grid::Grid(Shock shock, int w, bool refine) : width(w), kind(shock) {
    std::optional<Builder> plan;
    localPhase([&] { plan.emplace(*this, refine); });
    if (distributed::sites() > 1) plan->requests();
    auto slot = std::move(plan->slot);
    plan.reset();
    localPhase([&] {
        cells.shrink_to_fit();
        std::vector<double> bx;
        if (refine && kind == Shock::ot && layers.front().n == w) {
            // Orszag-Tang Bx is independent of x. Match the fine quadrature
            // along the whole coarse column, not just at the level change.
            double const h = .5 / w;
            auto const fine = [&](int y, int z) {
                return initialMean(kind, {0., (y + .5) * h, (z + .5) * h}, h)[5];
            };
            bx.resize(w * w);
            for (int j = 0; j < w; ++j)
                for (int k = 0; k < w; ++k) bx[j * w + k] = restricted(j, k, fine);
        }
        for (int p = 0; p < owned; ++p) {
            auto& c = cells[p];
            auto const q = coords[p];
            int const n = layers[q[0]].n;
            c.u = initialMean(kind, center(q), 1. / n);
            if (!bx.empty() && n == w) c.u[5] = bx[q[1] * w + q[2]];
            c.b = {c.u[5], c.u[6], c.u[7], c.u[5]};
        }
        // Only a coarse high x-face has a duplicate stored value. Its
        // fine neighbours own the four low x-faces in slot 3. Re-evaluate
        // remote initial data at those same fine centres to avoid a halo.
        if (refine) {
            for (int p = 0; p < owned; ++p) {
                auto const q = coords[p];
                int const i = q[0] + 1;
                if (i == int(layers.size()) || layers[i].n <= layers[i - 1].n) continue;
                auto const& fine = layers[i];
                cells[p].b[0] = restricted(q[1], q[2], [&](int y, int z) {
                    int const donor = slot[fine.id(y, z)];
                    if (donor < owned) return cells.at(donor).b[3];
                    return initialMean(kind, center({i, y, z}), 1. / fine.n)[5];
                });
            }
        }
        std::vector<int>{}.swap(slot);
        next.resize(owned);
        change.resize(owned);
        divergence.resize(owned);
        electric.resize(edges.size());
        emf.resize(faces.size());
    });
}

void Grid::exchange() {
    if (distributed::sites() == 1) return;
    Packets out;
    localPhase([&] {
        out.resize(send.size());
        for (std::size_t peer = 0; peer < send.size(); ++peer) {
            auto& row = out[peer];
            std::size_t size = 0;
            for (auto word : send[peer]) size += 8 + std::popcount(word & 15);
            row.reserve(size);
            for (auto word : send[peer]) {
                auto const& c = cells[word >> 4];
                row.insert(row.end(), c.u.begin(), c.u.begin() + 8);
                for (int i = 0; i < 4; ++i)
                    if (word & (1u << i)) row.push_back(c.b[i]);
            }
            bytes += size * sizeof(double);
            packets += !row.empty();
        }
    });
    auto const in = distributed::exchange(std::move(out));
    localPhase([&] {
        for (std::size_t peer = 0; peer < receive.size(); ++peer) {
            auto const& row = in.at(peer);
            std::size_t pos = 0;
            for (auto word : receive[peer]) {
                auto& c = cells[word >> 4];
                for (int i = 0; i < 8; ++i) c.u[i] = row.at(pos++);
                for (int i = 0; i < 4; ++i)
                    if (word & (1u << i)) c.b[i] = row.at(pos++);
            }
            if (pos != row.size()) throw std::logic_error("MHD donor count");
        }
    });
}

static State trace(State u, int d, double bn) {
    double& b = u[5 + d];
    u[4] += .5 * (bn - b) * (bn + b);
    b = bn;
    return u;
}

double Grid::fluxes() {
    std::fill(trialBoundary.begin(), trialBoundary.end(), Integral{});
    std::fill(change.begin(), change.end(), std::array<double, 5>{});
    double rate = 0;
    for (int id : order) {
        auto const& f = faces[id];
        int const l = f.left, r = f.right, d = f.axis;
        State flux;
        double speed = 0;
        double const bn = cells[f.donor()].b[f.field];
        if (l < 0 || r < 0) {
            bool const high = r < 0;
            auto const& u = cells[high ? l : r].u;
            flux = kind == Shock::brio ? u.flux(0, 0.) :
                ref::shockState(kind, {double(high), 0, 0}).flux(0, 0.);
            if (high) {
                // The native outlet also includes the wrapped low state
                // in its CFL maximum. That trace is already on face 1.
                auto const sl = trace(u, 0, bn).eigenvalues(0);
                speed = std::max(-sl.lower(), sl.upper());
            }
        } else {
            flux = State::ctFlux(trace(cells[l].u, d, bn), trace(cells[r].u, d, bn), d, speed);
        }
        emf[id] = {.5 * flux[5 + (d + 2) % 3], -.5 * flux[5 + (d + 1) % 3]};
        if (id >= int(curl.size())) continue;
        auto const n = layers[coords[l >= 0 && l < owned ? l : r][0]].n;
        rate = std::max(rate, (f.jump ? 2 : n / width) * speed);
        if (l < 0 || r < 0) {
            double const h = 1. / n;
            auto& net = trialBoundary[wall(coords[l < 0 ? r : l], r < 0)];
            for (int k = 0; k < 8; ++k) net[k] += h * h * flux[k];
        }
        for (int k = 0; k < 5; ++k) {
            if (l >= 0 && l < owned) change[l][k] -= f.leftWeight() * flux[k];
            if (r >= 0 && r < owned) change[r][k] += f.rightWeight() * flux[k];
        }
    }
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto const& edge = edges[i];
        int const a = (edge.axis + 1) % 3, b = (edge.axis + 2) % 3;
        double sum = 0;
        for (int j = 0; j < edge.count; ++j) {
            int const t = edge.terms[j];
            if (t < 0) {
                sum += emf[(-t - 1) / 2][(-t - 1) % 2];
            } else {
                auto const& u = cells[t].u;
                sum -= .25 * ((u[b] * u[5 + a] - u[a] * u[5 + b]) / u[3]);
            }
        }
        electric[i] = sum;
    }
    return rate;
}

// Advance each incident face by the circulation around its boundary.
// Restrict the four normal fluxes onto the coarse side. Coarse averages
// are never used as the input trace of a fine Riemann problem.
bool Grid::trial(double dt, double& div) {
    std::fill(divergence.begin(), divergence.end(), 0.);
    std::fill(next.begin(), next.end(), Zone{});
    // All jumps use the fine spacing. Keep dt / h rounded as in the
    // native update and recompute both scales on every rejected-step retry.
    std::array const h{1. / width, 1. / (2 * width)};
    std::array const scale{dt / h[0], dt / h[1]};
    // Face attachment depends on ownership, even for open tubes. Use
    // the global flux order and skip faces used only by edge stencils.
    for (int id : order) {
        if (id >= int(curl.size())) continue;
        auto const& f = faces[id];
        int const d = f.axis, l = f.left, r = f.right;
        auto const& t = curl[id];
        auto const line = [&](int m) {
            double const first = electric[t[m]];
            if (d != 0 && ((d + 1 + m / 2) % 3 == 0) && t[4 + m % 2] >= 0)
                return .5 * (first + electric[t[4 + m % 2]]);
            return first;
        };
        double const da = line(0) - line(1), db = line(2) - line(3);
        bool const fine = f.jump || layers[coords[l >= 0 && l < owned ? l : r][0]].n != width;
        double b = cells[f.donor()].b[f.field];
        if (l >= 0) b += scale[fine] * (db - da);
        if (l >= 0 && l < owned) {
            next[l].b[d] += f.leftWeight() * b;
            next[l].u[5 + d] += f.leftWeight() * b;
            divergence[l] += f.leftWeight() * b;
        }
        if (r >= 0 && r < owned) {
            if (f.field == 3) next[r].b[3] = b;
            next[r].u[5 + d] += f.rightWeight() * b;
            divergence[r] -= f.rightWeight() * b;
        }
    }
    bool valid = true;
    for (int p = 0; p < owned; ++p) {
        auto& u = next[p].u;
        bool const fine = layers[coords[p][0]].n != width;
        for (int k = 0; k < 5; ++k) u[k] = cells[p].u[k] + scale[fine] * change[p][k];
        for (int k = 5; k < 8; ++k) u[k] *= .5;
        div = std::max(div, std::abs(divergence[p]) / h[fine]);
        valid &= u.sanityCheck();
    }
    return valid;
}

double Grid::advance(double remaining) {
    exchange();
    double rate = 0;
    bool failed = false;
    try {
        rate = fluxes();
    } catch (...) {
        failed = true;
    }
    auto const result = distributed::maximum({rate, 0, 0, double(failed)});
    if (result[3] || !(result[0] > 0)) throw std::runtime_error("3D MHD flux failure");
    double dt = std::min(remaining, .22 * (1. / width) / result[0]);
    for (int retry = 0; retry < 12 && dt > 0; ++retry, dt *= .5) {
        double div = 0;
        bool const valid = trial(dt, div);
        auto const status = distributed::maximum({div, 0, 0, double(!valid)});
        if (status[3]) {
            ++retries;
            continue;
        }
        if (!(status[0] < 1.e-9 * width)) throw std::runtime_error("3D MHD face divergence");
        divMax = std::max(divMax, status[0]);
        for (int p = 0; p < owned; ++p) cells[p] = next[p];
        for (std::size_t i = 0; i < boundary.size(); ++i)
            for (int k = 0; k < 8; ++k) boundary[i][k] += dt * trialBoundary[i][k];
        return dt;
    }
    throw std::runtime_error("3D MHD CT step has no admissible update");
}

void Grid::releaseScratch() {
    auto release = []<class T>(std::vector<T>& v) { std::vector<T>{}.swap(v); };
    release(next);
    release(trialBoundary);
    release(change);
    release(divergence);
    release(send);
    release(receive);
    release(faces);
    release(order);
    release(edges);
    release(curl);
    release(emf);
    release(electric);
}

struct Job {
    std::string name;
    double end;
    int width;
    bool output;

    void serialize(auto& ar, unsigned) {
        ar & name & end & width & output;
    }
};

namespace {

namespace lit = mhd::literature;
using Waves = std::array<lit::Tube, 8>;

State reference(Waves const& waves, double x, double h, double t) {
    State result{};
    auto const mean = lit::tubeMean(waves, x - .5 * h, x + .5 * h, t);
    std::copy(mean.begin(), mean.end(), result.begin());
    return result;
}

void visit(Grid const& grid, Index start, auto const& fn) {
    int const b = getOptions().amr.blockSize;
    for (int i = start[0]; i < start[0] + b; ++i) {
        auto const& layer = grid.layers[i];
        for (int j = start[1]; j < start[1] + b; ++j) {
            int const id = layer.id(j, start[2]);
            int const p = int(std::lower_bound(grid.local.begin(), grid.local.end(), id) - grid.local.begin());
            for (int k = 0; k < b; ++k) fn(p + k, Index{i, j, start[2] + k});
        }
    }
}

// A cut through the upper domain faces measures the periodic magnetic
// flux. For d=y,z the first moment of div B includes the transverse
// offset of the fine centre from its coarse neighbour. Thus the simple
// volume sum of Bd can differ from this flux even at zero divergence.
static void magnetic(Grid const& g, Index q, Zone const& c, ref::Point& cut, ref::Point& offset) {
    auto const& l = g.layers[q[0]];
    double const h = 1. / l.n, area = h * h;
    if (l.x + 1 == l.n) cut[0] += area * c.b[0];
    for (int d = 1; d < 3; ++d) {
        if (q[d] + 1 == l.n) cut[d] += area * c.b[d];
        if (l.n == g.width) continue;
        double const delta = (q[d] % 2 ? .5 : -.5) * h;
        if (q[0] && g.layers[q[0] - 1].n == g.width) offset[d] -= delta * area * c.b[3];
        if (q[0] + 1 < int(g.layers.size()) && g.layers[q[0] + 1].n == g.width)
            offset[d] += delta * area * c.b[0];
    }
}

void initialBudget(Grid& g) {
    for (auto const& start : g.tiles) {
        auto const& l = g.layers[start[0]];
        if (g.owner[l.id(start[1], start[2])] != int(distributed::rank())) continue;
        auto& sums = g.initial.emplace_back();
        ref::Point cut{}, offset{};
        visit(g, start, [&](int p, Index q) {
            auto const& c = g.cells[p];
            for (int k = 0; k < 5; ++k) sums[k] += c.u[k];
            magnetic(g, q, c, cut, offset);
        });
        double const h = 1. / l.n;
        for (int k = 0; k < 5; ++k) sums[k] *= h * h * h;
        for (int d = 0; d < 3; ++d) sums[5 + d] = cut[d];
    }
}

// Preserve tile reduction order across locality counts. Silent runs send
// no cell data. With output, keep local fields in place on the console.
std::vector<double> pack(Job const& job, Grid const& g, Waves const& waves) {
    int const b = getOptions().amr.blockSize;
    bool const periodic = !ref::tube(g.kind);
    double const bx = ref::shockState(g.kind, {})[5];
    std::size_t tile = 0;
    double vz = 0;
    double rho = std::numeric_limits<double>::infinity(), pressure = rho, error = 0, psi = 0;
    std::vector<double> row{double(g.remote), double(g.mixed), double(g.transverse), double(g.bytes),
        double(g.packets), double(g.planBytes), double(g.planPackets), double(g.owned), 0, 0, 0, 0};
    if (periodic) row.insert(row.end(), {double(g.seams), double(g.remoteSeams), 0.});
    for (auto const& start : g.tiles) {
        auto const& l = g.layers[start[0]];
        if (g.owner[l.id(start[1], start[2])] != int(distributed::rank())) continue;
        double const h = 1. / l.n, volume = h * h * h;
        std::array<double, 11> sums{};
        ref::Point cut{}, offset{};
        double angular = 0, absBx = 0;
        visit(g, start, [&](int p, Index q) {
            auto const& u = g.cells[p].u;
            if (!u.sanityCheck()) throw std::runtime_error("Invalid MHD tube state");
            rho = std::min(rho, u[3]);
            pressure = std::min(pressure, u.getPressure());
            if (periodic) {
                auto const x = g.center(q);
                magnetic(g, q, g.cells[p], cut, offset);
                angular += (x[0] - .5) * u[1] - (x[1] - .5) * u[0];
                absBx += std::abs(u[5]);
                vz = std::max(vz, std::abs(u[2] / u[3]));
            } else error = std::max(error, std::abs(u[5] - bx));
            psi = std::max(psi, std::abs(u[8]));
            for (int k = 0; k < 8; ++k) sums[k] += u[k];
            sums[8] += .5 * u.magneticSquared();
            sums[9] += .5 * u.momentumSquared() / u[3];
            if (g.kind == Shock::ryu)
                sums[10] += std::abs(u[3] - reference(waves, g.center(q)[0], h, job.end)[3]);
            if (job.output && distributed::rank()) row.insert(row.end(), u.begin(), u.begin() + 8);
        });
        for (double val : sums) row.push_back(val * volume);
        if (periodic) {
            auto const& initial = g.initial.at(tile++);
            row.insert(row.end(), initial.begin(), initial.end());
            row.insert(row.end(), cut.begin(), cut.end());
            row.insert(row.end(), {offset[1], offset[2], angular * volume, absBx * volume});
        } else if (l.x == 0 || l.x + b == l.n) {
            auto const& flow = g.boundary[g.wall(start, l.x != 0)];
            row.insert(row.end(), flow.begin(), flow.end());
        }
    }
    row[8] = rho;
    row[9] = pressure;
    row[10] = error;
    row[11] = psi;
    if (periodic) row[14] = vz;
    return row;
}

void report(Job const& job, Grid const& g, int steps, Waves const& waves, Packets const& rows) {
    bool const periodic = !ref::tube(g.kind);
    std::size_t seams = 0, remoteSeams = 0;
    double vz = 0;
    std::array<std::size_t, 8> counts{};
    double rho = std::numeric_limits<double>::infinity(), pressure = rho, bx = 0, psi = 0;
    std::size_t bytes = 0, fine = 0;
    for (std::size_t site = 0; site < rows.size(); ++site) {
        auto const& row = rows[site];
        for (int k = 0; k < 8; ++k) counts[k] += std::size_t(row.at(k));
        rho = std::min(rho, row.at(8));
        pressure = std::min(pressure, row.at(9));
        bx = std::max(bx, row.at(10));
        psi = std::max(psi, row.at(11));
        if (periodic) {
            seams += std::size_t(row.at(12));
            remoteSeams += std::size_t(row.at(13));
            vz = std::max(vz, row.at(14));
        }
        if (site) bytes += row.size() * sizeof(double);
    }
    auto const [cross, cf, transverse, halo, buffers, setup, plans, count] = counts;
    if (count != g.owner.size() || !(rho > 0 && pressure > 0 && bx < 1.e-9 && psi == 0))
        throw std::runtime_error("MHD tube state or magnetic field mismatch");
    bool const ryu = g.kind == Shock::ryu;
    std::ofstream csv;
    if (job.output) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open(job.name + ".csv");
        csv << std::setprecision(17) << "time,x,y,z,h,rho,vx,vy,vz,p,Bx,By,Bz,E";
        if (ryu) csv << ",rho_ref,vx_ref,vy_ref,vz_ref,p_ref,Bx_ref,By_ref,Bz_ref";
        csv << '\n';
    }
    auto const print = [&](State const& u) {
        auto const q = u.primitive();
        csv << ',' << q.rho;
        for (double v : q.velocity) csv << ',' << v;
        csv << ',' << q.pressure;
        for (double v : q.magnetic) csv << ',' << v;
    };
    std::vector<std::size_t> at(rows.size(), periodic ? 15 : 12);
    int const b = getOptions().amr.blockSize;
    std::array<double, 11> sums{};
    Integral low{}, high{}, residual{}, initial{};
    ref::Point cut{}, offset{};
    double angular = 0, absBx = 0;
    for (auto const& start : g.tiles) {
        auto const& l = g.layers[start[0]];
        int const s = g.owner[l.id(start[1], start[2])];
        auto const& row = rows[s];
        auto& pos = at[s];
        double const h = 1. / l.n;
        if (l.n > g.width) fine += b * b * b;
        if (job.output) visit(g, start, [&](int p, Index q) {
            State u{};
            if (s)
                for (int k = 0; k < 8; ++k) u[k] = row.at(pos++);
            else u = g.cells[p].u;
            auto const x = g.center(q);
            csv << job.end << ',' << x[0] << ',' << x[1] << ',' << x[2] << ',' << h;
            print(u);
            csv << ',' << u[4];
            if (ryu) print(reference(waves, x[0], h, job.end));
            csv << '\n';
        });
        for (auto& sum : sums) sum += row.at(pos++);
        if (periodic) {
            for (auto& v : initial) v += row.at(pos++);
            for (auto& v : cut) v += row.at(pos++);
            offset[1] += row.at(pos++);
            offset[2] += row.at(pos++);
            angular += row.at(pos++);
            absBx += row.at(pos++);
        } else if (l.x == 0 || l.x + b == l.n)
            for (auto& v : (l.x ? high : low)) v += row.at(pos++);
    }
    if (job.output) csv.close();
    for (std::size_t s = 0; s < rows.size(); ++s)
        if (at[s] != rows[s].size()) throw std::runtime_error("MHD tube report size");
    auto const left = ref::shockState(g.kind, {}), right = ref::shockState(g.kind, {1, 0, 0});
    for (int k = 0; k < 8; ++k) {
        if (!periodic) initial[k] = .5 * (left[k] + right[k]);
        residual[k] = sums[k] - initial[k] - (low[k] - high[k]);
        if (periodic && k >= 5) {
            int const d = k - 5;
            residual[k] -= offset[d];
            if (!(std::abs(cut[d] - initial[k]) <= 1.e-10))
                throw std::runtime_error("MHD periodic cut flux mismatch");
            if (!d) bx = std::abs(cut[0] - initial[k]);
        }
        if (!(std::abs(residual[k]) <= 1.e-10 * std::max(1., std::abs(sums[k]))))
            throw std::runtime_error("MHD tube flux budget");
    }
    std::printf("case=%s steps=%d t=%.17g nx=%d ny=%d nz=%d gamma=%.17g order=1 dimensions=3"
                " localities=%zu cells=%zu fine_cells=%zu updates=%zu remote_cells=%zu remote_updates=%zu"
                " remote_faces=%zu remote_cf=%zu remote_transverse=%zu halo_bytes=%zu halo_buffers=%zu"
                " setup_bytes=%zu setup_buffers=%zu report_bytes=%zu report_buffers=%zu retries=%zu"
                " min_rho=%.17g min_p=%.17g divB_max=%.17g bx_error=%.17g psi_max=%.17g"
                " magnetic_energy=%.17g kinetic_energy=%.17g thermal_energy=%.17g",
        job.name.c_str(), steps, job.end, g.width, g.width, g.width, State::adiabaticIndex(),
        rows.size(), count, fine, count * steps, count - g.owned, (count - g.owned) * steps, cross, cf,
        transverse, halo, buffers, setup, plans, bytes, rows.size() - 1, g.retries, rho, pressure, g.divMax,
        bx, psi, sums[8], sums[9], sums[4] - sums[8] - sums[9]);
    if (ryu) std::printf(" rho_l1=%.17g", sums[10]);
    if (periodic)
        std::printf(" seam_faces=%zu remote_seam=%zu max_abs_vz=%.17g mean_abs_Bx=%.17g Lz=%.17g",
            seams, remoteSeams, vz, absBx, angular);
    char const* names[] = {"mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"};
    for (int k = 0; k < 8; ++k)
        std::printf(" %s=%.17g x0_%s=%.17g x1_%s=%.17g %s_error=%.17g",
            names[k], sums[k], names[k], low[k], names[k], high[k], names[k], residual[k]);
    if (periodic) {
        for (int k = 0; k < 8; ++k) std::printf(" initial_%s=%.17g", names[k], initial[k]);
        for (int d = 0; d < 3; ++d)
            std::printf(" cut_%s=%.17g offset_%s=%.17g", names[d + 5], cut[d], names[d + 5], offset[d]);
    }
    std::puts("");
}

}    // namespace

distributed::WorkerReply worker(Job job) {
    Grid grid(ref::identify(job.name), job.width, true);
    if (!ref::tube(grid.kind)) localPhase([&] { initialBudget(grid); });
    int steps = 0;
    double time = 0;
    while (time < job.end) {
        double const target = grid.kind == Shock::sheet ? std::min(job.end, std::floor(time) + 1.) : job.end;
        double const remaining = target - time, dt = grid.advance(remaining);
        if (!(time + dt > time) || steps == std::numeric_limits<int>::max())
            throw std::runtime_error("MHD volume step stalled");
        time = dt == remaining ? target : time + dt;
        ++steps;
    }
    grid.releaseScratch();
    Waves const waves = grid.kind == Shock::ryu ? lit::plateaus() : Waves{};
    Packets out;
    localPhase([&] {
        out.resize(distributed::sites());
        out[0] = pack(job, grid, waves);
    });
    auto const rows = distributed::exchange(std::move(out));
    if (!distributed::rank()) report(job, grid, steps, waves, rows);
    distributed::WorkerReply reply{};
    reply.result.time = time;
    reply.result.cycles = steps;
    reply.result.updates = grid.owned * std::size_t(steps);
    return reply;
}

}    // namespace amr::volume_mhd_tube

HPX_PLAIN_ACTION(amr::volume_mhd_tube::worker, amrVolumeMhdTube_action);

namespace problems {

void runAmrVolumeMhdTube(Run const& run) {
    namespace d = amr::distributed;
    namespace tube = amr::volume_mhd_tube;
    auto const& a = getOptions().amr;
    auto const& h = getOptions().hydro;
    bool const brio = run.name == "brio_wu_3d";
    auto const kind = mhd::volume::identify(run.name);
    using mhd::volume::Shock;
    double const end = brio ? .08 : kind == Shock::ot ? .5 : kind == Shock::sheet ? 10. : .2;
    if (kind == Shock::rotor || !(run.finalTime > 0 && run.finalTime <= end) ||
        (kind == Shock::ryu && run.finalTime * mhd::literature::tubeSpeed.back() >= .5) ||
        run.srhd || run.integrator != "rk" ||
        run.order != 1 || !run.restart.empty() || run.outputEvery || getOptions().grid.boxLength != 1 ||
        h.gamma != (brio ? 2. : 5. / 3.) || h.mhdCleaning != MhdCleaning::ct || h.mhdSolver != RiemannSolver::hlld ||
        h.reconstruction != "modal" || h.eos != "ideal" || h.integrator != "rk" || getOptions().reacting() ||
        a.layout != "octree" || a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level || (d::sites() > 1 && !a.distributed))
        throw std::invalid_argument("Invalid synchronized 3D MHD tube run");
    tube::Job job{std::string(run.name), run.finalTime, run.width, run.output};
    if (d::sites() == 1) {
        tube::worker(std::move(job));
        return;
    }
    d::execute<amrVolumeMhdTube_action>(std::vector<tube::Job>(d::sites(), job), tube::worker);
}

}    // namespace problems
