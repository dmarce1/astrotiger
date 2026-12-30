#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <numbers>
#include <ostream>
#include <stdexcept>

#include <fftw3.h>

#include "coherent_radio_detail.hpp"

namespace radiation::radio {
namespace detail {
    namespace {

        using Complex = std::complex<double>;
        constexpr double tau = 2 * std::numbers::pi;

        struct Transform {
            int nx, nt;
            std::vector<Complex> data;

            Transform(std::vector<double> &signal, int width)
              : nx(width)
              , nt(static_cast<int>(signal.size()) / nx)
              , data(nt * (nx / 2 + 1)) {
                // Short cosine ramps. Account for the actual tapered energy without
                // assuming a stationary source or compensating the missing tails.
                for (int t = 0; t < nt; ++t) {
                    double const distance = std::min(t + .5, nt - t - .5);
                    if (distance < nt / 6.) {
                        double const w = .5 - .5 * std::cos(3 * tau * distance / nt);
                        for (int i = 0; i < nx; ++i) {
                            signal[t * nx + i] *= w;
                        }
                    }
                }
                auto plan = fftw_plan_dft_r2c_2d(nt, nx, signal.data(),
                    reinterpret_cast<fftw_complex *>(data.data()), FFTW_ESTIMATE);
                if (!plan) {
                    throw std::runtime_error("Radio FFT plan failed");
                }
                fftw_execute(plan);
                fftw_destroy_plan(plan);
            }

            // Coefficient of exp(i kx x - i omega t), omega > 0.
            Complex operator()(int m, int l) const {
                int const stride = nx / 2 + 1;
                return m >= 0 ? data[(nt - l) * stride + m] : std::conj(data[l * stride - m]);
            }
        };

    }    // namespace

    void analyze(Case const &p, Plane &near, Plane &far, Result &out) {
        int const r = p.resolution, nx = p.width * r;
        int const rate = r * p.subcycles, nt = window * rate;
        double cross = 0, half = 0, full = 0, autoPower = 0;
        for (int t = 0; t < nt; ++t) {
            auto const *row = far.ex.data() + t * nx;
            for (int i = 0; i < nx; ++i) {
                autoPower += row[i] * row[i];
                cross += row[i] * row[(i + r / 4) % nx];
                half += row[i] * row[(i + r / 2) % nx];
                full += row[i] * row[(i + r) % nx];
            }
        }
        if (autoPower > 0) {
            out.correlation = cross / autoPower;
            out.halfLag = half / autoPower;
            out.fullLag = full / autoPower;
        }

        Transform const e1(near.ex, nx), b1(near.by, nx), e2(far.ex, nx), b2(far.by, nx);
        double const scale = 2. * p.width * window / std::pow(double(nx) * nt, 2);
        double error = 0, reference = 0;
        for (int l = 1; l * tau <= 16 * window; ++l) {
            double const omega = tau * l / window;
            double const w = 2 * rate * std::sin(.5 * omega / rate);
            for (int m = 1 - nx / 2; m < nx / 2; ++m) {
                double const kx = tau * m / p.width;
                double const sx = 2 * r * std::sin(.5 * kx / r) / w;
                // Require both continuum and Yee propagation and avoid the
                // ill-conditioned projection at grazing incidence.
                if (std::abs(kx) >= omega || std::abs(sx) >= .95) {
                    out.rejected += .5 * scale * (std::norm(e2(m, l)) + std::norm(b2(m, l)));
                    continue;
                }
                double const mu = std::sqrt(1 - sx * sx);
                double const kz = 2 * r * std::asin(.5 * w * mu / r);
                double const center = std::cos(.5 * omega / rate) * std::cos(.5 * kz / r);
                Complex const incoming = .5 * (b2(m, l) / center - e2(m, l) / mu);
                Complex const outgoing = .5 * (b2(m, l) / center + e2(m, l) / mu);
                Complex const upstream = .5 * (b1(m, l) / center + e1(m, l) / mu);
                double const energy = scale * mu * std::norm(outgoing);
                double const back = scale * mu * std::norm(incoming);
                out.outward += energy;
                out.inward += back;
                if (2 * std::abs(m) == p.width) {
                    out.fundamental += energy;
                }
                // The far window starts one h/c later, one h farther out.
                error += mu * std::norm(outgoing - std::polar(1., kz - omega) * upstream);
                reference += mu * std::norm(upstream);
                if (energy > 0 || back > 0) {
                    out.spectrum.push_back({m, l, sx, mu, energy, back});
                }
            }
        }
        out.phaseError = reference > 0 ? std::sqrt(error / reference) : 0;
    }

}    // namespace detail

void writePackets(std::ostream &output, Case const &p, Result const &result) {
    using namespace detail;
    validate(p);
    double const energy = field * field * height * height * height / (2 * tau);
    double const dnu = gap::c / (height * window);
    double const time = (4 + .5 * window) * height / gap::c;
    output << "schema,frame,t_s,phase_cycles,x_cm,y_cm,z_cm,nx,ny,nz,e1x,e1y,e1z,nu_hz,"
              "dnu_hz,I_erg,Q_erg,U_erg,V_erg,normalization,escape,provenance\n";
    auto const old = output.precision(17);
    for (auto const &mode : result.spectrum) {
        if (mode.outward <= 0) {
            continue;
        }
        double const intensity = energy * mode.outward;
        // Local coordinates only. Example period 1 s. A single TM
        // polarization gives Q=I by construction, not by a fit.
        output << "radio_v1,local_static," << time << ',' << time << ",0,0," << 5 * height << ','
               << mode.nx << ",0," << mode.nz << ',' << mode.nz << ",0," << -mode.nx << ','
               << mode.bin * dnu << ',' << dnu << ',' << intensity << ',' << intensity
               << ",0,0,patch_energy,control,local_patch_prescribed_front_"
               << static_cast<int>(p.front) << "_layer_" << p.layer << "_r_" << p.resolution
               << "_s_" << p.subcycles << "_ppc_" << p.sampling << "_width_" << p.width << "_seed_"
               << p.seed << "_pad_" << p.padding << '\n';
    }
    output.precision(old);
    if (!output) {
        throw std::runtime_error("Radio packet output failed");
    }
}

}    // namespace radiation::radio
