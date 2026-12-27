// Experiment only. Included inside the private copy of Tree. Each lane is
// one octant of the same parent. Reflections preserve the scalar Green index.
using Lane = double __attribute__((vector_size(64)));

template <int first = 0>
static void packet(Green const &g, Lane const *m, Lane *l) {
#ifdef FIXED_SLOTS
    fixedSlots(g.data(), m, l);
#else
    constexpr auto a = Basis::indices[Basis::slots[first]];
    constexpr int terms = Basis::count(Basis::degree - rank(a));
    constexpr int columns = a[1] + 1;
    Lane row[columns];
    for (int k = 0; k < columns; ++k)
        row[k] = l[first + k];
    for (int j = 0; j < terms; ++j) {
        auto const *kernel = g.data() + Basis::sums[first][j];
        for (int k = 0; k < columns; ++k)
            row[k] += kernel[k] * m[j];
    }
    for (int k = 0; k < columns; ++k)
        l[first + k] = row[k];
    if constexpr (first + columns < Basis::size)
        packet<first + columns>(g, m, l);
#endif
}

void siblings(Mesh &mesh, std::span<double const> rho, int depth, Index box,
    Green const &parent, Level const &level) const requires (D == 3) {
    static_assert(Basis::size == 170 && children == 8);
    auto &t = profile::totals;
    auto const start = profile::now();
    Index target[8];
    Tensor field[8];
    cube<3>(0, 2, [&](Index child) {
        int const c = int(offset<3>(child, 2));
        target[c] = box + box + child;
        field[c] = Basis::shiftLocal(parent, table.shift[c]);
    });
    t.local += profile::ms(start);
    auto const far = profile::now();
    auto const *folded = periodic && level.width <= 4 ? &table.folded(level.width) : nullptr;
    auto const &groups = folded ? folded->far : table.far;
    auto const &green = folded ? folded->green : table.green;
    Tensor const empty{};
    for (int mask = 0; mask < children; ++mask) {
        if (groups[mask].empty())
            continue;
        Lane part[Basis::size]{}, sign[Basis::size];
        for (int i = 0; i < Basis::size; ++i)
            for (int c = 0; c < children; ++c)
                sign[i][c] = table.signs[mask ^ c][i];
        for (auto const &entry : groups[mask]) {
            Tensor const *input[8];
            int live = 0;
            for (int c = 0; c < children; ++c) {
                auto const delta = Tables<3>::reflect(entry.delta, c);
                auto const s = sourceBox(level, target[c] - delta);
                bool const active = s < level.active.size() && level.active[s];
                input[c] = active ? &level.moments[s] : &empty;
                live += int(active);
            }
            if (!live)
                continue;
            t.calls[depth] += live;
            t.occupied[depth] += live;
            ++t.packets[depth];
            Lane source[Basis::size];
            for (int i = 0; i < Basis::size; ++i) {
                Lane gathered;
                for (int c = 0; c < children; ++c)
                    gathered[c] = (*input[c])[i];
                source[i] = gathered * sign[i];
            }
            packet(green[entry.kernel], source, part);
        }
        for (int i = 0; i < Basis::size; ++i) {
            auto const reflected = part[i] * sign[i];
            for (int c = 0; c < children; ++c)
                field[c][i] += reflected[c];
        }
    }
    t.m2l[depth] += profile::ms(far);
    for (int c = 0; c < children; ++c)
        downward(mesh, rho, depth + 1, target[c], field[c]);
}
