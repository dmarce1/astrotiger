// One observation per accepted Euler–Poisson step. See gravity_observer.py.
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include "self_gravity_frames.inc"

namespace problems {
namespace {

// Only the separate, full-resolution radial reference has bins == n.
void radialFrame(Grid const &u, double t, double end) {
    static std::ofstream file;
    static int frame = 0;
    if (t < end * frame / 144 && t < end)
        return;
    if (!frame) {
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file.open("radial.bin", std::ios::binary);
    }
    std::vector<float> data(3 * u.size());
    for (std::size_t i = 0; i < u.size(); ++i) {
        auto const &s = u[i];
        data[i] = s[3];
        data[i + u.size()] = s[0] / s[3];
        data[i + 2 * u.size()] = s.getPressure() / std::pow(s[3], gammaGas);
    }
    file.write(reinterpret_cast<char const *>(&t), sizeof(t));
    file.write(reinterpret_cast<char const *>(data.data()), data.size() * sizeof(float));
    if (t >= end)
        file.close();
    ++frame;
}

void gravityFrame(auto const &sim, auto const &start, auto const &q, int step, double t, double defect) {
    static_assert(std::endian::native == std::endian::little);
    int const n = sim.mesh.n;
    auto const plane = std::size_t(n) * n;
    auto const &frame = sim.frame;
    auto const &budget = sim.budget;
    // One production evolution per process. The separate preflight never enters this observer.
    static std::string const name = sim.binary ? getOptions().run.mode : "evrard";
    static std::ofstream table, radial;
    static std::vector<float> fields(3 * plane);
    static int split = 0;
    static double transferred = 0, lost = 0, initialRight = 0;
    if (!step) {
        table.exceptions(std::ios::failbit | std::ios::badbit);
        table.open(name + ".csv");
        table << std::setprecision(17)
              << "step,time,n,h,rho_center,rho_max,mass,energy_defect,mass_out,energy_repair";
        if (sim.binary) {
            while (split < n && sim.mesh.point(split, 0, 0)[0] <= frame.l1)
                ++split;
            if (split == 0 || split == n)
                throw std::runtime_error("No interior face at initial L1");
            table << ",axis,omega,l1,face_x,separation,accretor_mass,donor_mass,J_total,dJ_drive,"
                     "J_defect,net_transfer,donor_out,J_out,work_drive\n";
        } else {
            table << ",compression_radius\n";
            radial.exceptions(std::ios::failbit | std::ios::badbit);
            radial.open("evrard_shells.csv");
            radial << std::setprecision(17) << "step,time,r,rho,v_r,entropy\n";
        }
    }
    table << step << ',' << t << ',' << n << ',' << sim.h << ',' << q.center << ',' << q.peak
          << ',' << q.mass << ',' << defect << ',' << budget.mass << ',' << budget.repair;
    if (sim.binary) {
        // The final midpoint sweep retains dt/dx times the signed numerical flux.
        // The movie measures a fixed face flux. Its control volumes must
        // remain fixed even as the inferred stellar surfaces move.
        double left = 0, right = 0;
        for (std::size_t p = 0; p < split * plane; ++p)
            left += sim.dv * sim.u[p][3];
        for (std::size_t p = split * plane; p < sim.u.size(); ++p)
            right += sim.dv * sim.u[p][3];
        if (!step)
            initialRight = right;
        if (step) {
            for (std::size_t p = (split - 1) * plane; p < split * plane; ++p)
                transferred -= sim.dv * sim.transport[p][0];
            for (auto const &item : sim.escaping)
                if (item.p >= split * plane)
                    lost += item.mass;
        }
        double const residual = right - initialRight + lost + transferred;
        if (!(std::abs(residual) < 1.e-8))
            throw std::runtime_error("Donor half-space mass budget failed");
        double const angularError = q.angular() + budget.angular - start.angular() - budget.torque;
        table << ',' << frame.axis << ',' << frame.omega << ',' << frame.l1
              << ',' << (split - n / 2) * sim.h << ',' << q.separation << ',' << left
              << ',' << right << ',' << q.angular() << ',' << budget.torque
              << ',' << angularError << ',' << transferred << ',' << lost << ',' << budget.angular
              << ',' << budget.work;
    } else {
        table << ',' << q.shockRadius;
    }
    // Use the production radial binning and mass-weighted entropy proxy.
    Profile shells(sim.evrard ? n / 2 : 0);
    sim.mesh.each([&](std::size_t p, int i, int j, int k) {
        auto const &u = sim.u[p];
        auto const xy = std::size_t(j) * n + i;
        if (sim.evrard) {
            auto const x = sim.mesh.point(i, j, k);
            double const r = std::sqrt(self_gravity::norm2(x));
            int const bin = int(r / sim.h);
            if (bin >= n / 2 && k != n / 2)
                return;
            double const vr = (x[0] * u[0] + x[1] * u[1] + x[2] * u[2]) / (r * u[3]);
            if (bin < n / 2)
                shells[bin].accumulate(sim.dv, vr, u);
            if (k == n / 2) {
                fields[plane + xy] = vr;
                fields[2 * plane + xy] = u.getPressure() / std::pow(u[3], gammaGas);
            }
        } else if (k == n / 2) {
            fields[plane + xy] = u[0] / u[3];
            fields[2 * plane + xy] = u[1] / u[3];
        }
        if (k == n / 2)
            fields[xy] = u[3];
    });
    for (std::size_t i = 0; i < shells.size(); ++i) {
        radial << step << ',' << t << ',' << (i + 0.5) * sim.h;
        for (double value : shells[i].average())
            radial << ',' << value;
        radial << '\n';
    }
    if (sim.evrard)
        radial.flush();
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(name + "." + std::to_string(step) + ".xy.bin", std::ios::binary);
    out.write(reinterpret_cast<char const *>(&t), sizeof(t));
    out.write(reinterpret_cast<char const *>(fields.data()), fields.size() * sizeof(float));
    out.close();
    table << '\n' << std::flush;
}

}    // namespace
}    // namespace problems

int main(int argc, char **argv) {
    std::string const mode = argc == 4 ? argv[1] : "";
    if (mode != "radial" && mode != "evrard" && mode != "control" && mode != "driven") {
        std::fprintf(stderr, "Usage: gravity_movie {radial|evrard|control|driven} width end_time\n");
        return 2;
    }
    bool const binary = mode != "evrard";
    int const n = std::stoi(argv[2]);
    double const end = std::stod(argv[3]);
    if (n < 8 || !std::has_single_bit(unsigned(n)) || !(end > 0 && std::isfinite(end)))
        throw std::invalid_argument("Expected a power-of-two width >= 8 and finite positive end time");
    if (mode == "radial") {
        problems::radialReference(n, n, end);
        return 0;
    }
    if (binary)
        globalOptions.run.mode = mode;
    std::string const restart;
    problems::Run const run{binary ? "synchronized_binary" : "evrard", end, n, 2, false, 0, restart, 0};
    problems::runSelfGravity(run);
}
