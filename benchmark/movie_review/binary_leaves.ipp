// Included inside the Euler-Poisson namespace by gravity_cuts.py.
// One independent state per leaf. A coarse cell occupies eight equal quadrature
// slots on the finest lattice. Internal fluxes cancel in its volume integral.
// Keep the lattice for the existing isolated Poisson solve and rotation terms.
int frames = 0;
bool adaptive = false, allFine = false;

struct Composite {
    std::vector<std::array<std::size_t, 8>> coarse;
    std::vector<unsigned char> fine;
    std::ofstream table;
    int changes = 0;
    double rotationError = 0;

    void restrictToLeaves(Grid &u) const {
        for (auto const &slots : coarse) {
            Gas mean(0.);
            for (auto p : slots)
                for (int f = 0; f < Gas::kFields; ++f)
                    mean[f] += u[p][f];
            for (int f = 0; f < Gas::kFields; ++f)
                mean[f] *= .125;
            for (auto p : slots)
                u[p] = mean;
        }
    }

    // With piecewise constant prolongation P, R = P^T/8 on each coarse cell.
    // Apply the same orthogonal projector PR to the endpoint potential in
    // the mass-flux work as to the density increment entering the Poisson solve.
    void averagePotential(std::vector<double> &phi) const {
        for (auto const &slots : coarse) {
            double value = 0;
            for (auto p : slots) value += phi[p];
            for (auto p : slots) phi[p] = .125 * value;
        }
    }

    void adapt(Mesh3 const &m, Grid &u, int step) {
        if (!adaptive) return;
        int const n = m.n;
        std::vector<std::vector<amr::PointD<3>>> tags(1);
        m.each([&](std::size_t p, int i, int j, int k) {
            if (allFine || u[p][3] > (step ? 1.02e-6 : 1.e-6))
                tags[0].push_back({i/2, j/2, k/2});
        });
        auto const leaves = amr::makeLayout<3>(n/2, std::move(tags), amr::LayoutMode::octree, 2);
        std::vector<unsigned char> next(m.size(), 2);
        coarse.clear();
        for (auto const &[l, box] : leaves) {
            int const h = 2 - l;
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i)
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j)
                    for (int k = box.lowerBound(2); k < box.upperBound(2); ++k) {
                        std::array<std::size_t, 8> slots{};
                        int s = 0;
                        for (int a = h*i; a < h*(i+1); ++a)
                            for (int b = h*j; b < h*(j+1); ++b)
                                for (int c = h*k; c < h*(k+1); ++c) {
                                    std::size_t const p = (a*n+b)*n+c;
                                    if (next[p] != 2) throw std::runtime_error("Overlapping leaves");
                                    next[p] = l;
                                    slots[s++] = p;
                                }
                        if (!l) coarse.push_back(slots);
                    }
        }
        if (coarse.empty() != allFine || coarse.size()*8 == m.size() || std::ranges::find(next, 2) != next.end())
            throw std::runtime_error("Need complete coverage and both levels");
        if (step && fine != next) ++changes;
        fine.swap(next);
        restrictToLeaves(u);
    }

    void save(auto const &s, auto const &initial, auto const &state, int step, double t,
              double defect, int frame) {
        int const n = s.mesh.n;
        if (!frame) {
            table.exceptions(std::ios::failbit | std::ios::badbit);
            table.open("log.csv");
            table << "time,step,width,leaves,changes,mass,dm,energy,J,torque,dJ,separation,peak,sine,cosine,raw,repair,frame_projection\n"
                  << std::setprecision(17);
        }
        std::vector<float> slice(2*n*n);
        double a = 0, b = 0;
        if (!s.binary) {
            // Integrated mode of a piecewise constant field. Report the phase
            // and normalize both projections to their initial amplitude.
            std::vector<std::array<double, 2>> basis(n);
            for (int i = 0; i < n; ++i) {
                double const phase = 2*pi*(i + 2.5 - n/2)/n;
                basis[i] = {std::sin(phase), std::cos(phase)};
            }
            s.mesh.each([&](std::size_t p, int i, int j, int k) {
                auto const &v = basis[(i+2*j+2*k)%n];
                a += (s.u[p][3]-1)*v[0];
                b += (s.u[p][3]-1)*v[1];
            });
            a *= 2./s.u.size();
            b *= 2./s.u.size();
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                auto const p = (i*n+j)*n+n/2;
                slice[j*n+i] = s.binary ? s.u[p][3] : s.u[p][3]-1;
                slice[n*n+j*n+i] = fine.empty() ? 0 : fine[p];
            }
        std::ofstream file;
        file.exceptions(std::ios::failbit | std::ios::badbit);
        file.open(std::to_string(frame)+".bin", std::ios::binary);
        file.write(reinterpret_cast<char const *>(slice.data()), sizeof(float)*slice.size());
        file.close();
        auto const &q = s.budget;
        double const dm = state.mass + q.mass - initial.mass;
        if (!(std::abs(dm) < 1.e-8 * initial.mass))
            throw std::runtime_error("Mass balance check failed");
        table << t << ',' << step << ',' << n << ',' << s.u.size()-7*coarse.size() << ',' << changes
              << ',' << state.mass << ',' << dm << ',' << defect << ',' << state.angular()
              << ',' << q.torque << ',' << state.angular()+q.angular-initial.angular()-q.torque
              << ',' << state.separation << ',' << state.peak << ',' << a << ',' << b << ',' << defect+q.repair
              << ',' << q.repair << ',' << rotationError << '\n' << std::flush;
    }
};
