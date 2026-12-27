// Diagnostic replacement for configure() on a single uniform diagonal wave.
// Store one Cartesian cell per phase. Moving across any positive face
// increases i+j+k by one. The x interior faces are already local.
if constexpr (D == 3 && N == 3) {
    if (levels_ || !ct_ || !layout_.empty())
        throw std::logic_error("Diagonal strip requires a fresh uniform CT mesh");
    int const n = width_;
    layout_ = {{0, Region<3>(Point{n, 1, 1})}};
    u_.resize(1);
    a_.resize(1);
    plan_.interfaces.push_back({{0, n - 1}, {0, 0}, 0, -1});
    for (int d : {1, 2})
        for (int c = 0; c < n; ++c)
            plan_.interfaces.push_back({{0, c}, {0, (c + 1) % n}, d, -1});
    for (int c = 0; c < n; ++c)
        for (int i = 0; i < 2; ++i)
            for (int j = i + 1; j < 3; ++j)
                for (int q = 0; q < 4; ++q) {
                    int const x = q & 1, y = q >> 1;
                    int const slot = Basis::index(i, j, x * N, y * N);
                    edges_.push_back({{0, (c + n - x - y) % n}, slot, -1});
                }
    return;
}
