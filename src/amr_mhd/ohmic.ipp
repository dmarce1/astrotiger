// Constant scalar magnetic diffusivity in the periodic modal DG solver.
// Included inside namespace amr by amr_mhd.cpp.

// In permeability-one units F_i(B_j) gains eta*(d_j B_i - d_i B_j).
// Differentiate the actual CT curl, including its highest normal mode.
// The tensor is zero in the absent spatial direction, but Bz in 2D
// is a transported total-degree polynomial and must still diffuse.
template <int D, int N>
auto MHD<D, N>::ohmicFlux(Cell c, Magnetic const &b, int i, int j) const -> Tensor {
    Tensor result{};
    auto const derivative = [&](int axis, Tensor const &field, double scale) {
        int const s = stride<D, Q>(axis);
        for (int m = s; m < int(field.size()); ++m) {
            int const k = m / s % Q;
            for (int l = k - 1; l >= 0; l -= 2)
                result[m + (l - k) * s] += (2 * l + 1) * scale * field[m];
        }
    };
    double const scale = 2 * diffusivity_ / h(c.patch);
    if (j < D) {
        derivative(j, b[i], scale);
        derivative(i, b[j], -scale);
    } else {
        Tensor bz{};
        auto const modes = fieldModes(c, 7);
        for (int m = 0; m < M; ++m)
            bz[tensorIndex<D, Q>(m)] = modes[m];
        derivative(i, bz, -scale);
    }
    return result;
}

template <int D, int N>
void MHD<D, N>::ohmicVolume(Cell c, int i, Nodes const &values, Nodes &flux, bool edgeOnly) const {
    if (edgeOnly && i + 1 == D)
        return;
    auto const b = magnetic(c);
    for (int j = edgeOnly ? i + 1 : 0; j < (edgeOnly ? D : 3); ++j) {
        if (i == j)
            continue;
        auto const x = evaluate<D, Q>(ohmicFlux(c, b, i, j));
        for (size_t q = 0; q < x.size(); ++q) {
            flux[5 + j][q] += x[q];
            if (!edgeOnly)
                flux[4][q] += values[5 + j][q] * x[q];
        }
    }
}

// A single penalized induction flux per mortar feeds both the CT edge
// construction and the conservative resistive Poynting flux eta J x B.
// Ohmic heat is the loss of magnetic energy at fixed total energy, so
// adding it again to the total-energy equation would double count it.
template <int D, int N>
void MHD<D, N>::ohmicFace(Interface const &f, Face const &left, Face const &right, Face &flux) const {
    int const i = f.axis;
    int const delta = region(f.right.patch).level - region(f.left.patch).level;
    auto const bl = magnetic(f.left), br = magnetic(f.right);
    double const penalty = N * N * diffusivity_ / std::min(h(f.left.patch), h(f.right.patch));
    auto const gradient = [&](Cell c, Magnetic const &b, int j, int sign, int half) {
        auto const v = dgTrace<double, D, Q, Degree::tensor>(
            dg::toFace(i, sign), ohmicFlux(c, b, i, j));
        return half >= 0 && !childMaps_.empty() ?
            Basis::evaluateTrace(v, half, childMaps_) : evaluate<D - 1, Q>(v, half);
    };
    for (int j = 0; j < 3; ++j) {
        if (i == j)
            continue;
        auto const l = gradient(f.left, bl, j, 1, delta > 0 ? f.half : -1);
        auto const r = gradient(f.right, br, j, -1, delta < 0 ? f.half : -1);
        for (size_t q = 0; q < l.size(); ++q) {
            double const a = left[5 + j][q], b = right[5 + j][q];
            double const x = 0.5 * (l[q] + r[q]) + penalty * (a - b);
            flux[5 + j][q] += x;
            flux[4][q] += (0.5 * (a + b)) * x;
        }
    }
}
