// Included by dust_phase.cpp. Grain balances are per particle to avoid
// dividing the momentum or energy of a new population by its old mass.
namespace dust {
namespace {

constexpr Real pi = std::numbers::pi_v<Real>;
constexpr Real sphere = 4 * pi / 3;

Real volume(PhaseMixture const &mix, Real inert, std::span<double const> masses) {
    require(masses.size() == mix.materials.size());
    Real v = inert / mix.coreDensity;
    for (std::size_t m = 0; m < masses.size(); ++m)
        v += Real(masses[m]) / mix.materials[m].density;
    return v;
}

Real heatContent(PhaseMixture const &mix, Real t, Real inert, auto masses) {
    Real u = inert * mix.coreHeat.energy(t);
    for (std::size_t m = 0; m < mix.materials.size(); ++m)
        u += masses[m] * mix.materials[m].heat.energy(t);
    return u;
}

Real logPressure(Condensate const &m, Real t) {
    return std::log(Real(m.referencePressure)) +
        m.activationTemperature * (1.L / m.referenceTemperature - 1 / t);
}

struct Birth {
    Real count{}, mass{};    // Per gas volume during the step.
};

// Nozawa & Kozasa (2013), eq. 59 for one effective vapor per solid.
Birth nucleate(Condensate const &m, Real vapor, Real t, Real dt) {
    if (!m.nucleation || !m.sticking || vapor <= 0 || !t) return {};
    Real const logS = std::log(vapor * m.vaporConstant * t) - logPressure(m, t);
    if (!(logS > 0)) return {};
    Real const sigma = m.surfaceTension, molecule = m.moleculeMass;
    Real const v = molecule / m.density, kt = molecule * m.vaporConstant * t;
    Real const critical = 2 * sigma * v / (kt * logS);
    Real const barrier = sphere * sigma * critical * critical / kt;
    Real const molecules = vapor / molecule;
    Real const count = dt * m.nucleation * m.sticking * v * std::sqrt(2 * sigma / (pi * molecule)) *
        molecules * molecules * std::exp(-barrier);
    if (!double(count)) return {};
    return {count, count * std::max(molecule, sphere * m.density * cube(critical))};
}

struct Population {
    std::size_t bin, source;
    Real initial, inert, number, radius;
    Real massScale, tScale, vScale;
    Vec old;
};

struct Medium {
    Real carrier, heat, tScale, vScale;
    Vec old;
};

struct Kinematics {
    Real rho, t, area, swept;
    Vec v;
};

struct Surface {
    Real saturation, gain, loss, fraction;
};

struct MixExchange {
    MixtureSystem &s;
    ThermalModel const &law;
    PhaseMixture const &mix;
    Real const gm;
    std::size_t const bins, count, stride, cells;
    std::vector<Medium> gas;
    std::vector<Population> grains;
    std::vector<std::size_t> first;
    std::vector<Kinematics> state;
    std::vector<Birth> births;
    std::vector<Surface> surface;
    std::vector<Photons> photons;
    std::vector<PhaseBand> spectrum;
    Array incoming, mass, number, seed, factor, vaporScale, gasR;

    MixExchange(MixtureSystem &sys, ThermalModel const &model, PhaseMixture const &p, Real gamma)
      : s(sys), law(model), mix(p), gm(gamma), bins(law.bins()), count(mix.materials.size()),
        stride(count + 4), cells(s.dust.size() / bins), gas(s.gas.size()), first(cells + 1),
        births(s.vapor.size()), photons(s.light.size()), incoming(s.vapor.size()),
        factor(count), vaporScale(s.vapor.begin(), s.vapor.end()), gasR(gas.size()) {
        for (std::size_t m = 0; m < count; ++m) {
            auto const &a = mix.materials[m];
            factor[m] = a.sticking / std::sqrt(2 * pi * a.vaporConstant);
        }
    }

    std::size_t offset(std::size_t i) const { return (gas.size() + i) * stride; }

    void neighbors(auto const &function) const {
        for (auto const &l : s.gasLinks)
            for (auto i = first[l.dustCell]; i < first[l.dustCell + 1]; ++i)
                function(l, i, l.partner);
    }

    void setup() {
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const &u = s.gas[j];
            auto &g = gas[j];
            g.carrier = u.rho;
            for (std::size_t m = 0; m < count; ++m) {
                Real const y = s.vapor[j * count + m];
                require(y >= 0 && std::isfinite(y));
                g.carrier -= y;
                g.heat += y * mix.materials[m].vaporConstant;
            }
            require(g.carrier > 0);
            g.heat = (g.heat + g.carrier * mix.gasConstant) / gm;
            g.tScale = u.thermal / g.heat;
            g.vScale = std::sqrt(mix.gasConstant * g.tScale);
            for (int a = 0; a < 3; ++a) {
                g.old[a] = Real(u.momentum[a]) / u.rho;
                g.vScale = std::max(g.vScale, std::abs(g.old[a]));
            }
        }
        // Only populated sizes and enabled embryo species need a row.
        // Keep births distinct until after convergence. Crossing a size
        // boundary cannot change the dimension of the nonlinear system.
        for (std::size_t c = 0; c < cells; ++c) {
            first[c] = grains.size();
            for (auto k = c * bins; k < (c + 1) * bins; ++k) {
                if (!s.number[k]) continue;
                auto const &u = s.dust[k];
                Real const n = s.number[k], w = u.rho / n;
                Real const t = s.temperature(k);
                Population b{k, count, w, s.core[k] / n, n, s.radius(k), w,
                    t ? t : mix.materials.front().referenceTemperature, 0, {}};
                b.vScale = std::sqrt(mix.gasConstant * b.tScale);
                for (int a = 0; a < 3; ++a) {
                    b.old[a] = Real(u.momentum[a]) / u.rho;
                    b.vScale = std::max(b.vScale, std::abs(b.old[a]));
                }
                grains.push_back(b);
            }
            for (std::size_t m = 0; m < count; ++m) {
                auto const &a = mix.materials[m];
                if (a.nucleation && a.sticking)
                    grains.push_back({c * bins, m, 0, 0, 0, 0, a.moleculeMass,
                        a.referenceTemperature, std::sqrt(Real(mix.gasConstant) * a.referenceTemperature), {}});
            }
        }
        first.back() = grains.size();
        auto const n = grains.size();
        require(n <= mass.max_size() / count && gas.size() + n <= mass.max_size() / stride);
        state.resize(n + gas.size());
        if (!s.light.empty()) spectrum.resize(spectrumSize(n, law.groups()));
        seed.resize(n);
        number.resize(n);
        mass.resize(n * count);
        surface.resize(mass.size());
        neighbors([&](auto const &l, auto i, auto j) {
            auto const &b = grains[i];
            if (!b.initial) return;
            for (std::size_t m = 0; m < count; ++m)
                vaporScale[j * count + m] += l.partnerFraction * s.solid[b.bin * count + m];
        });
        for (std::size_t k = 0; k < vaporScale.size(); ++k)
            if (!vaporScale[k]) vaporScale[k] = s.gas[k / count].rho;
    }

    void mixtureState(Array const &x, Real dt) {
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const &g = gas[j];
            auto &u = state[j];
            auto const o = j * stride;
            u.t = std::max(0.L, x[o + count]) * g.tScale;
            u.rho = g.carrier;
            Real pressure = g.carrier * mix.gasConstant;
            for (std::size_t m = 0; m < count; ++m) {
                auto const k = j * count + m;
                Real const y = std::max(0.L, x[o + m]) * vaporScale[k];
                u.rho += y;
                Real const r = y * mix.materials[m].vaporConstant;
                pressure += r;
                incoming[k] = r * std::sqrt(u.t);
                births[k] = nucleate(mix.materials[m], y, u.t, dt);
            }
            gasR[j] = pressure / u.rho;
            for (int a = 0; a < 3; ++a) u.v[a] = x[o + count + 1 + a] * g.vScale;
        }
        for (std::size_t i = 0; i < grains.size(); ++i) {
            number[i] = grains[i].number;
            seed[i] = 0;
        }
        neighbors([&](auto const &l, auto i, auto j) {
            auto const m = grains[i].source;
            if (m == count) return;
            auto const &birth = births[j * count + m];
            number[i] += l.dustFraction * birth.count;
            seed[i] += l.dustFraction * birth.mass;
        });
    }

    Real initial(std::size_t i, std::size_t m) const {
        auto const &b = grains[i];
        if (b.initial) return s.solid[b.bin * count + m] / b.number;
        return b.source == m ? seed[i] / number[i] : 0;
    }

    Real transfer(std::size_t i, std::size_t j, std::size_t m) const {
        return factor[m] * state[gas.size() + i].swept *
            (incoming[j * count + m] - surface[i * count + m].saturation);
    }

    void prepare(Array const &x, Real dt) {
        mixtureState(x, dt);
        for (std::size_t i = 0; i < grains.size(); ++i) {
            if (!number[i]) continue;
            auto const &b = grains[i];
            auto &u = state[gas.size() + i];
            auto const o = offset(i);
            u.t = std::max(0.L, x[o + count]) * b.tScale;
            for (int a = 0; a < 3; ++a) u.v[a] = x[o + count + 1 + a] * b.vScale;
            u.rho = b.inert;
            Real vol = b.inert / mix.coreDensity;
            for (std::size_t m = 0; m < count; ++m) {
                auto const k = i * count + m;
                auto const &p = mix.materials[m];
                auto const y = mass[k] = std::max(0.L, x[o + m]) * b.massScale;
                u.rho += y;
                vol += y / p.density;
                auto &q = surface[k];
                q.saturation = u.t && p.sticking ? std::exp(logPressure(p, u.t)) / std::sqrt(u.t) : 0;
                q.gain = initial(i, m);
                q.loss = 0;
            }
            auto const a = std::cbrt(vol / sphere);
            auto const r = b.initial ? b.radius :
                std::cbrt(seed[i] / (number[i] * sphere * mix.materials[b.source].density));
            u.area = pi * a * a;
            u.swept = dt * sphere * (a * a + a * r + r * r);
        }
        // Limit evaporation across all overlaps together, including
        // material supplied to the same grain by other gas cells.
        neighbors([&](auto const &l, auto i, auto j) {
            if (!number[i]) return;
            for (std::size_t m = 0; m < count; ++m) {
                auto &q = surface[i * count + m];
                Real const dm = l.dustFraction * transfer(i, j, m);
                if (dm > 0) q.gain += dm;
                else q.loss -= dm;
            }
        });
        for (auto &q : surface) q.fraction = q.loss > q.gain ? q.gain / q.loss : 1;
    }

    // Convert opacity per reference mass back to efficiency, then apply
    // the actual geometric cross section. No composition mixing rule here.
    void sampleBands(std::size_t i, auto const &emit) const {
        auto const sizes = law.grains();
        auto const &u = state[gas.size() + i];
        Real const r = std::sqrt(u.area / pi);
        auto const it = std::upper_bound(sizes.begin(), sizes.end(), r,
            [](Real x, Grain const &b) { return x < b.radius; });
        auto const k = std::size_t(it - sizes.begin());
        auto const left = k ? k - 1 : 0, right = std::min(k, bins - 1);
        Real const w = left == right ? 0 :
            (r - sizes[left].radius) / (sizes[right].radius - sizes[left].radius);
        for (std::size_t g = 0; g < law.groups(); ++g) {
            auto const sample = [&](std::size_t h) {
                auto const b = law.band(h, g, u.t);
                Real const scale = (4.L / 3) * u.area * sizes[h].radius * sizes[h].materialDensity;
                return std::array{scale * b.absorption, scale * b.pressure};
            };
            auto b = sample(left);
            if (w) {
                auto const hi = sample(right);
                for (int a = 0; a < 2; ++a) b[a] = std::lerp(b[a], hi[a], w);
            }
            Real black = 0;
            if (b[1] && b[0] && u.t) {
                auto const share = radiation::planckBand(g ? double(law.upper(g - 1) / u.t) : 0.,
                    double(law.upper(g) / u.t));
                black = law.aR() * cube(u.t) * u.t * share.fraction;
            }
            emit(g, PhaseBand{b[0], b[1], black});
        }
    }

    void visitLight(auto const &fn) const {
        for (auto const &l : s.lightLinks) {
            for (auto i = first[l.dustCell]; i < first[l.dustCell + 1]; ++i) {
                auto const &u = state[gas.size() + i];
                if (!number[i] || !u.area) continue;
                auto const apply = [&](std::size_t g, PhaseBand const &b) {
                    if (!b.pressure) return;
                    auto const j = l.partner * law.groups() + g;
                    Real work = 0;
                    for (int a = 0; a < 3; ++a) work += s.light[j][a] * u.v[a];
                    fn(l, i, j, b.absorption, b.pressure, b.black, work);
                };
                if (spectrum.empty()) sampleBands(i, apply);
                else for (std::size_t g = 0; g < law.groups(); ++g)
                    apply(g, spectrum[i * law.groups() + g]);
            }
        }
    }

    void radiation(Real dt, Array &f) {
        if (s.light.empty()) return;
        if (!spectrum.empty()) {
            for (std::size_t i = 0; i < grains.size(); ++i) {
                if (!number[i] || !state[gas.size() + i].area) continue;
                sampleBands(i, [&](std::size_t g, PhaseBand const &b) {
                    spectrum[i * law.groups() + g] = b;
                });
            }
        }
        std::fill(photons.begin(), photons.end(), Photons{});
        visitLight([&](auto const &l, auto i, auto j, Real abs, Real pr, Real black, Real work) {
            auto &p = photons[j];
            Real const w = dt * l.partnerFraction * number[i] / law.ratio();
            p.absorption += w * law.c() * abs;
            p.emission += w * law.c() * abs * black;
            p.pressure += w * law.c() * pr;
            p.work += w * (pr - abs) * work;
        });
        for (auto &p : photons) p.work /= 1 + p.pressure;
        visitLight([&](auto const &l, auto i, auto j, Real abs, Real pr, Real black, Real work) {
            auto const &p = photons[j];
            auto const o = offset(i) + count;
            Real const w = dt * l.dustFraction;
            for (int a = 0; a < 3; ++a)
                f[o + 1 + a] -= w * pr * s.light[j][a] / (1 + p.pressure);
            Real const net = (s.light[j][3] - p.work - black +
                (p.emission - p.absorption * black)) / (1 + p.absorption);
            f[o] += w * abs * (work / (1 + p.pressure) - law.c() * net);
        });
    }

    void evaluate(Array const &x, Array &f, Real dt) {
        prepare(x, dt);
        // The implicit momentum defect goes into sensible heat. A new
        // grain has no old momentum. Its donor is the gas that formed it.
        for (std::size_t h = 0; h < state.size(); ++h) {
            auto const o = h * stride;
            auto const &u = state[h];
            Real old;
            Vec velocity;
            if (h < gas.size()) {
                old = s.gas[h].rho;
                velocity = gas[h].old;
                for (std::size_t m = 0; m < count; ++m) {
                    auto const k = h * count + m;
                    f[o + m] = x[o + m] * vaporScale[k] - s.vapor[k];
                }
                f[o + count] = gas[h].heat * u.t - s.gas[h].thermal;
            } else {
                auto const i = h - gas.size();
                auto const &b = grains[i];
                if (!number[i]) {
                    for (std::size_t a = 0; a < stride; ++a) f[o + a] = x[o + a];
                    continue;
                }
                old = b.initial;
                velocity = b.old;
                for (std::size_t m = 0; m < count; ++m) {
                    auto const &q = surface[i * count + m];
                    f[o + m] = x[o + m] - std::max(0.L, q.gain - q.loss) / b.massScale;
                }
                f[o + count] = heatContent(mix, u.t, b.inert, mass.data() + i * count) -
                    (old ? s.dust[b.bin].thermal / b.number : 0);
            }
            for (int a = 0; a < 3; ++a) {
                Real const dv = u.v[a] - velocity[a];
                f[o + count + 1 + a] = old * dv;
                f[o + count] -= .5L * old * dv * dv;
            }
        }
        radiation(dt, f);
        neighbors([&](auto const &l, auto i, auto j) {
            if (!number[i]) return;
            auto const &d = state[gas.size() + i], &g = state[j];
            auto const od = offset(i) + count, og = j * stride + count;
            Real const weight = l.partnerFraction * number[i];
            Real cond = 0, evap = 0;
            for (std::size_t m = 0; m < count; ++m) {
                auto const k = j * count + m;
                auto const &p = mix.materials[m];
                Real const dm = transfer(i, j, m);
                Real const birth = grains[i].source == m ? births[k].mass / number[i] : 0;
                Real const in = std::max(0.L, dm) + birth;
                Real const out = std::max(0.L, -dm) * surface[i * count + m].fraction;
                cond += in;
                evap += out;
                f[j * stride + m] += weight * (in - out);
                Real const cv = p.vaporConstant / gm;
                f[og] += weight * out * cv * (g.t - d.t);
                f[od] -= l.dustFraction * (in * (cv * g.t + p.latentHeat) -
                    out * (cv * d.t + p.latentHeat));
            }
            Real const incident = dt * d.area * g.rho * std::sqrt(8 / pi * gasR[j] * g.t);
            Real const drag = mix.drag ? (4.L / 3) * incident : 0;
            Real const heat = 2 * mix.accommodation * incident * gasR[j] * (g.t - d.t);
            Real slip = 0;
            for (int a = 0; a < 3; ++a) {
                Real const dv = g.v[a] - d.v[a];
                slip += dv * dv;
                f[od + 1 + a] -= l.dustFraction * (drag + cond) * dv;
                f[og + 1 + a] += weight * (drag + evap) * dv;
            }
            f[og] += weight * (heat - (drag + .5L * evap) * slip);
            f[od] -= l.dustFraction * (heat + .5L * cond * slip);
        });
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const o = j * stride;
            for (std::size_t m = 0; m < count; ++m) f[o + m] /= vaporScale[j * count + m];
            f[o + count] /= s.gas[j].thermal;
            for (int a = 0; a < 3; ++a)
                f[o + count + 1 + a] /= s.gas[j].rho * gas[j].vScale;
        }
        for (std::size_t i = 0; i < grains.size(); ++i) {
            if (!number[i]) continue;
            auto const &b = grains[i];
            auto const o = offset(i) + count;
            f[o] /= b.massScale * mix.gasConstant * b.tScale;
            for (int a = 0; a < 3; ++a) f[o + 1 + a] /= b.massScale * b.vScale;
        }
    }

    void run(double dt) {
        setup();
        if (!dt || grains.empty()) return;
        Array x(state.size() * stride);
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const o = j * stride;
            for (std::size_t m = 0; m < count; ++m)
                x[o + m] = s.vapor[j * count + m] / vaporScale[j * count + m];
            x[o + count] = 1;
            for (int a = 0; a < 3; ++a) x[o + count + 1 + a] = gas[j].old[a] / gas[j].vScale;
        }
        mixtureState(x, dt);
        for (std::size_t i = 0; i < grains.size(); ++i) {
            if (!number[i]) continue;
            auto &b = grains[i];
            auto const o = offset(i);
            if (!b.initial) b.massScale = seed[i] / number[i];
            for (std::size_t m = 0; m < count; ++m)
                x[o + m] = initial(i, m) / b.massScale;
            x[o + count] = b.initial && !s.dust[b.bin].thermal ? 0 : 1;
            for (int a = 0; a < 3; ++a) x[o + count + 1 + a] = b.old[a] / b.vScale;
        }
        auto const project = [&](Array &z) {
            for (std::size_t o = 0; o < z.size(); o += stride)
                for (std::size_t m = 0; m <= count; ++m)
                    z[o + m] = std::max(0.L, z[o + m]);
        };
        phase_detail::Newton solver(x.size());
        auto const attempt = [&](Real step) {
            return solver.solve(x, [&](auto const &z, auto &f) { evaluate(z, f, step); }, project);
        };
        auto const start = x;
        if (!attempt(dt)) {
            Real step = dt;
            int cuts = 0;
            do {
                if (++cuts > 32) throw std::runtime_error("Dust mixture iteration stalled");
                x = start;
                step *= .5L;
            } while (!attempt(step));
            while (step < dt) {
                step *= 2;
                if (!attempt(step)) throw std::runtime_error("Dust mixture continuation stalled");
            }
        }
        finish(x);
    }

    // Fixed volume pivots (Kumar & Ramkrishna). Number weights are
    // linear in particle volume. Mass weights include the target volume.
    // Keep the true mean size at either open end of the grid.
    void redistribute(MixtureSystem &out, std::size_t i) {
        if (!number[i]) return;
        auto const &b = grains[i];
        auto const &u = state[gas.size() + i];
        Real vol = b.inert / mix.coreDensity, total = b.inert;
        auto *y = mass.data() + i * count;
        for (std::size_t m = 0; m < count; ++m) {
            auto const &q = surface[i * count + m];
            if (q.loss >= q.gain) y[m] = 0;
            vol += y[m] / mix.materials[m].density;
            total += y[m];
        }
        if (!total) return;
        Real const e = heatContent(mix, u.t, b.inert, y);
        auto const add = [&](std::size_t k, Real share, Real weight) {
            if (!share) return;
            auto &a = out.dust[k];
            Real const particles = number[i] * weight;
            Real const dm = particles * total;
            // Thermalize only the kinetic energy lost when two streams
            // share one bin. This relative-velocity form is nonnegative.
            Real extra = 0;
            for (int d = 0; d < 3; ++d) {
                if (a.rho) {
                    Real const dv = u.v[d] - Real(a.momentum[d]) / a.rho;
                    extra += .5L * a.rho * (dm / (a.rho + dm)) * dv * dv;
                }
                a.momentum[d] += double(dm * u.v[d]);
            }
            a.thermal += double(particles * e + extra);
            a.rho += double(dm);
            out.number[k] += double(share * number[i]);
            out.core[k] += double(particles * b.inert);
            for (std::size_t m = 0; m < count; ++m)
                out.solid[k * count + m] += double(particles * y[m]);
        };
        if (!mix.rebin && b.initial) return add(b.bin, 1, 1);
        auto const start = b.bin / bins * bins;
        auto const sizes = law.grains();
        Real const v = vol / sphere;
        auto const it = std::upper_bound(sizes.begin(), sizes.end(), v,
            [](Real x, Grain const &grain) { return x < cube(grain.radius); });
        auto const k = std::size_t(it - sizes.begin());
        if (!k || k == bins) return add(start + (k ? bins - 1 : 0), 1, 1);
        Real const lo = cube(sizes[k - 1].radius), hi = cube(sizes[k].radius);
        Real const left = (hi - v) / (hi - lo), right = (v - lo) / (hi - lo);
        if (!mix.rebin) return add(start + k - (left > right), 1, 1);
        add(start + k - 1, left, left * lo / v);
        add(start + k, right, right * hi / v);
    }

    void finish(Array const &x) {
        MixtureSystem out(law, mix, double(gm));
        out.number.resize(s.number.size());
        out.core.resize(s.core.size());
        out.solid.resize(s.solid.size());
        out.dust.resize(s.dust.size());
        for (std::size_t i = 0; i < grains.size(); ++i) redistribute(out, i);
        for (std::size_t k = 0; k < out.dust.size(); ++k) {
            validate(out.dust[k]);
            require(bool(out.number[k]) == bool(out.dust[k].rho) && std::isfinite(out.number[k]));
        }
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const &u = state[j];
            MixtureGas a{double(u.rho), {}, double(u.rho * gasR[j] * u.t / gm)};
            for (int d = 0; d < 3; ++d) a.momentum[d] = double(u.rho * u.v[d]);
            require(a.rho > 0 && a.thermal > 0);
            validate({a.rho, a.momentum, a.thermal});
            out.gas.push_back(a);
        }
        out.light = s.light;
        for (std::size_t j = 0; j < out.light.size(); ++j) {
            auto const &p = photons[j];
            auto &u = out.light[j];
            u[3] = double((u[3] - p.work + p.emission) / (1 + p.absorption));
            for (int a = 0; a < 3; ++a) u[a] = double(u[a] / (1 + p.pressure));
            checkLight(u);
        }
        for (std::size_t k = 0; k < s.vapor.size(); ++k)
            s.vapor[k] = double(x[k / count * stride + k % count] * vaporScale[k]);
        s.gas.swap(out.gas);
        s.light.swap(out.light);
        s.dust.swap(out.dust);
        s.core.swap(out.core);
        s.solid.swap(out.solid);
        s.number.swap(out.number);
    }
};

}    // namespace

MixtureSystem::MixtureSystem(ThermalModel const &law, PhaseMixture const &mix, double gm)
  : model_(law), mix_(mix), gm_(gm) {
    require(!mix.materials.empty() && mix.accommodation >= 0 && mix.accommodation <= 1);
    for (double v : {gm, mix.gasConstant, mix.coreDensity})
        require(v > 0 && std::isfinite(v));
    for (auto const &p : mix.materials) {
        for (double v : {p.density, p.vaporConstant, p.referenceTemperature, p.referencePressure,
                 p.activationTemperature, p.moleculeMass, p.surfaceTension})
            require(v > 0 && std::isfinite(v));
        require(p.latentHeat >= 0 && std::isfinite(p.latentHeat) && p.sticking >= 0 &&
            p.sticking <= 1 && p.nucleation >= 0 && std::isfinite(p.nucleation));
    }
    for (std::size_t k = 1; k < law.bins(); ++k)
        require(law.grains()[k - 1].radius < law.grains()[k].radius);
}

void MixtureSystem::clear() {
    gas.clear();
    vapor.clear();
    dust.clear();
    number.clear();
    core.clear();
    solid.clear();
    light.clear();
    gasLinks.clear();
    lightLinks.clear();
}

double MixtureSystem::radius(PhaseMixture const &p, double n, double inert, std::span<double const> y) {
    return n ? double(std::cbrt(volume(p, inert, y) / (sphere * n))) : 0;
}

double MixtureSystem::temperature(PhaseMixture const &p, double e, double inert, std::span<double const> y) {
    require(p.materials.size() == y.size() && std::isfinite(e) && e >= 0);
    if (!e) return 0;
    // Bracket by the temperature each component would reach if it
    // absorbed the entire sensible energy. Constant laws need no iteration.
    Real high = std::numeric_limits<Real>::infinity();
    Real cv = 0;
    bool constant = true;
    auto const add = [&](HeatCapacity const &law, Real rho) {
        if (!rho) return;
        high = std::min(high, law.temperature(e / rho));
        cv += rho * law.knots().front().cv;
        constant &= law.constant();
    };
    add(p.coreHeat, inert);
    for (std::size_t m = 0; m < y.size(); ++m) add(p.materials[m].heat, y[m]);
    require(std::isfinite(high));
    if (constant) return double(e / cv);
    Real low = 0;
    for (int it = 0; it < 64; ++it) {
        Real const t = (low + high) * .5L;
        if (heatContent(p, t, inert, y) < e) low = t;
        else high = t;
    }
    return double(high);
}

double MixtureSystem::radius(std::size_t i) const {
    auto const n = mix_.materials.size();
    require(i < solid.size() / n);
    return radius(mix_, number.at(i), core.at(i), std::span(solid).subspan(i * n, n));
}

double MixtureSystem::temperature(std::size_t i) const {
    auto const n = mix_.materials.size();
    require(i < solid.size() / n);
    return temperature(mix_, dust.at(i).thermal, core.at(i), std::span(solid).subspan(i * n, n));
}

void MixtureSystem::solve(double dt) {
    auto const n = mix_.materials.size();
    require(dt >= 0 && std::isfinite(dt) && !gas.empty() && !dust.empty() &&
        dust.size() % model_.bins() == 0 && light.size() % model_.groups() == 0 &&
        vapor.size() / n == gas.size() && !(vapor.size() % n) &&
        solid.size() / n == dust.size() && !(solid.size() % n) &&
        core.size() == dust.size() && number.size() == dust.size());
    auto const cells = dust.size() / model_.bins();
    coverage(gasLinks, cells, gas.size());
    if (light.empty()) require(lightLinks.empty());
    else coverage(lightLinks, cells, light.size() / model_.groups());
    for (auto const &g : gas) {
        require(g.rho > 0 && g.thermal > 0);
        validate({g.rho, g.momentum, g.thermal});
    }
    for (std::size_t k = 0; k < dust.size(); ++k) {
        validate(dust[k]);
        require(number[k] >= 0 && std::isfinite(number[k]) && bool(number[k]) == bool(dust[k].rho));
        Real sum = core[k];
        require(sum >= 0);
        for (std::size_t m = 0; m < n; ++m) {
            auto const y = solid[k * n + m];
            require(y >= 0);
            sum += y;
        }
        require(std::abs(sum - dust[k].rho) <= 1.e-12L * dust[k].rho);
    }
    for (auto const &u : light) checkLight(u);
    MixExchange(*this, model_, mix_, gm_).run(dt);
}

}    // namespace dust
