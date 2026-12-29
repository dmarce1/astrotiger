// Build this same file against each checkout, then compare matching output
// files with cmp. Only the include directory selects the implementation.
// c++ -O2 -std=c++23 -I<checkout>/include precision_particles.cpp -o probe
// ./probe equal equal.bin    (also unequal, mixed, packet, wide)
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <malloc.h>

#if __has_include("amr_particle_ids.hpp")
#include "amr_particle_ids.hpp"
#define OCTOII_PACKED_PARTICLE_PROBE
#endif
#include "dark_matter.hpp"

namespace {

using dark_matter::Particle;
static_assert(sizeof(Particle) == 7 * sizeof(double));
constexpr std::size_t count = 65536;

long long used() {
    auto const info = mallinfo2();
    return info.uordblks + info.hblkhd;
}

Particle source(std::size_t i, bool unequal, bool mixed = false) {
    double const x = double(i) / count;
    double const mass = ((unequal && i == count - 1) || (mixed && i % 2)) ? std::nextafter(.025, 1.) : .025;
    return {{x, 0.5 * x, 0.75}, {-0., x - 0.5, -2. * x}, mass};
}

void emit(std::ofstream &out, Particle const &row, Particle const &expected) {
    if (std::memcmp(&row, &expected, sizeof(row)))
        throw std::runtime_error("Particle row changed");
    out.write(reinterpret_cast<char const *>(&row), sizeof(row));
}

void storage(bool unequal, std::ofstream &out, bool mixed = false) {
    auto const start = used();
#ifdef OCTOII_PACKED_PARTICLE_PROBE
    dark_matter::ParticleBlock rows;
    rows.resize(count);
    for (std::size_t i = 0; i < count; ++i)
        rows.put(i, source(i, unequal, mixed));
    auto const payload = rows.bytes();
#else
    std::vector<Particle> rows(count);
    for (std::size_t i = 0; i < count; ++i)
        rows[i] = source(i, unequal, mixed);
    auto const payload = rows.capacity() * sizeof(Particle);
#endif
    std::printf("particles %zu payload %zu heap_delta %lld\n", count, payload, used() - start);
    auto const &view = rows;
    for (std::size_t i = 0; i < count; ++i)
        emit(out, view[i], source(i, unequal, mixed));
}

void packet(bool wide, std::ofstream &out) {
    std::size_t const first = wide ? (std::size_t{1} << 53) - count : 0;
    auto const start = used();
    std::vector<double> data;
#ifdef OCTOII_PACKED_PARTICLE_PROBE
    using amr::distributed::ParticleIds;
    ParticleIds::Size size;
    for (std::size_t i = 0; i < count; ++i)
        size.add(first + i, 7);
    data.reserve(size.words);
    ParticleIds ids;
#else
    data.reserve(8 * count);
#endif
    for (std::size_t i = 0; i < count; ++i) {
        auto const [x, p, m] = source(i, true);
#ifdef OCTOII_PACKED_PARTICLE_PROBE
        ids.append(data, first + i);
#else
        data.push_back(double(first + i));
#endif
        data.insert(data.end(), {x[0], x[1], x[2], p[0], p[1], p[2], m});
    }
    std::printf("particles %zu packet_bytes %zu heap_delta %lld\n", count,
        data.size() * sizeof(double), used() - start);
    std::size_t i = 0;
    auto const visit = [&](std::uint64_t id, std::span<double const> v) {
        if (first + i != id) throw std::runtime_error("Particle ID changed");
        out.write(reinterpret_cast<char const *>(&id), sizeof(id));
        emit(out, {{v[0], v[1], v[2]}, {v[3], v[4], v[5]}, v[6]}, source(i++, true));
    };
    std::span<double const> in(data);
#ifdef OCTOII_PACKED_PARTICLE_PROBE
    ParticleIds::visit(in, 7, visit);
#else
    while (!in.empty()) {
        visit(std::uint64_t(in[0]), in.subspan(1, 7));
        in = in.subspan(8);
    }
#endif
    if (i != count) throw std::runtime_error("Incomplete particle packet");
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    std::string_view const mode = argv[1];
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(argv[2], std::ios::binary);
    if (mode == "equal" || mode == "unequal" || mode == "mixed")
        storage(mode == "unequal", out, mode == "mixed");
    else if (mode == "packet" || mode == "wide")
        packet(mode == "wide", out);
    else
        return 2;
    out.close();
}
