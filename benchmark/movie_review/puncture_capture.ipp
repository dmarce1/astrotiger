// Included in a private, instrumented copy of the OctoII puncture driver.
// Evaluate DG polynomials on the same plane as the native WENO samples.
void capture(Mesh const &mesh, Fields const &u, Result const &r) {
    static_assert(std::endian::native == std::endian::little && fd == 7 && dg == 4);
    int const n = mesh.cells * fd;
    std::size_t const area = std::size_t(n) * n;
    std::vector<double> plane(3 * area, -1.);
    State work[2 * fd * fd], trace[2 * fd * fd];
    for (auto const &e : mesh.elements) {
        if (e.index[2] != mesh.cells / 2)
            continue;
        if (e.n == dg)
            transfer(trace, work, u.data() + e.base, 2, 1, lobatto, centers);
        for (int i = 0; i < fd; ++i) {
            for (int j = 0; j < fd; ++j) {
                auto const &sample = e.n == fd ? u[e.base + offset({i, j, 0}, strides(fd))]
                                               : trace[i * fd + j];
                std::size_t const k = std::size_t(e.index[1] * fd + j) * n + e.index[0] * fd + i;
                if (plane[k + 2 * area] != -1.)
                    throw std::logic_error("Duplicate sample");
                plane[k] = std::exp(sample[logAlpha]);
                plane[k + area] = sample[K];
                plane[k + 2 * area] = e.n;
            }
        }
    }
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open("puncture." + std::to_string(r.steps) + ".xy.bin", std::ios::binary);
    out.write(reinterpret_cast<char const *>(&r.time), sizeof(r.time));
    out.write(reinterpret_cast<char const *>(plane.data()), plane.size() * sizeof(double));
    out.close();
}
