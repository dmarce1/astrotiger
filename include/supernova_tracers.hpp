// Passive tracers on accepted, synchronized hydro states. The on-disk row
// number is the permanent ID. There are no patch IDs or per-step allocations.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "nuclear.hpp"

namespace supernova {

using Vector = std::array<double, 3>;

struct Units {
    double density, velocity, seconds;
    double length() const { return velocity * seconds; }
};

struct Sample {
    Vector velocity;    // cm/s in the inertial frame
    double density, temperature, energy, potential;    // g/cm^3, K, erg/g, erg/g
};

class Tracers {
    using Word = std::uint64_t;
    using Row = std::array<double, 10>;
    using Header = std::array<Word, 6 + nuclear::count>;
    struct Particle {
        Vector x, v;
    };

    static_assert(std::endian::native == std::endian::little && sizeof(double) == 8 &&
        std::numeric_limits<double>::is_iec559);
    static constexpr Word version = std::bit_cast<Word>(std::array{'O','2','T','R','A','C','0','1'});

    Units units_;
    std::fstream io_;
    std::vector<Particle> particles_;
    std::optional<double> time_;
    bool failed_ = false;

    Header header(Word size) const {
        Header h{version, size, nuclear::count, std::bit_cast<Word>(units_.density),
            std::bit_cast<Word>(units_.velocity), std::bit_cast<Word>(units_.seconds)};
        std::size_t i = 6;
        for (auto const id : nuclear::isotopes())
            h[i++] = 1000 * id.Z + id.A;
        return h;
    }

    void write(auto const &value) {
        io_.write(reinterpret_cast<char const *>(&value), sizeof(value));
    }
    void read(auto &value) {
        io_.read(reinterpret_cast<char *>(&value), sizeof(value));
    }

    static void checkSeed(double mass, nuclear::Fractions const &x) {
        double sum = 0;
        for (double f : x) {
            if (!(f >= 0)) throw std::invalid_argument("Negative tracer abundance");
            sum += f;
        }
        if (!(std::abs(sum - 1) <= 1.e-12 && mass > 0 && std::isfinite(mass)))
            throw std::invalid_argument("Invalid tracer mass or composition");
    }

    void resume(double seconds) {
        Header h;
        read(h);
        Word const n = h[1];
        if (h != header(n) || !n)
            throw std::invalid_argument("Tracer network, version or units mismatch");
        io_.seekg(0, std::ios::end);
        auto const bytes = Word(io_.tellg()) - sizeof(h);
        constexpr Word seedBytes = sizeof(double) + sizeof(nuclear::Fractions);
        if (n > bytes / (seedBytes + sizeof(Row)))
            throw std::invalid_argument("Incomplete tracer file");
        auto const stride = sizeof(double) + n * sizeof(Row);
        auto const data = bytes - n * seedBytes;
        if (!data || data % stride != 0)
            throw std::invalid_argument("Partial tracer frame");
        io_.seekg(sizeof(h));
        for (Word i = 0; i < n; ++i) {
            double mass;
            nuclear::Fractions x;
            read(mass);
            read(x);
            checkSeed(mass, x);
        }
        double previous = 0.;
        for (Word frame = 0; frame < data / stride; ++frame) {
            double t;
            read(t);
            if (!std::isfinite(t) || (frame && !(t > previous)))
                throw std::invalid_argument("Bad tracer clock");
            previous = t;
            if (frame + 1 < data / stride)
                io_.seekg(std::streamoff(n * sizeof(Row)), std::ios::cur);
        }
        if (previous != seconds)
            throw std::invalid_argument("Tracer and hydro restart times disagree");
        particles_.reserve(n);
        for (Word i = 0; i < n; ++i) {
            Row r;
            read(r);
            if (!(r[6] > 0 && r[7] > 0 && r[8] >= 0 && r[9] <= 0) ||
                !std::ranges::all_of(r, [](double a) { return std::isfinite(a); }))
                throw std::invalid_argument("Invalid restart sample");
            particles_.push_back({{r[0], r[1], r[2]}, {r[3], r[4], r[5]}});
        }
        io_.seekp(0, std::ios::end);
        time_ = previous;
    }

public:
    // Supply the saved physical time only when reopening the corresponding
    // hydro checkpoint. Never truncate a previous run on fresh initialization.
    Tracers(std::filesystem::path const &path, Units units,
        std::optional<double> restartSeconds = {}) : units_(units) {
        if (!(units.density > 0 && units.velocity > 0 && units.seconds > 0 &&
                std::isfinite(units.density) && std::isnormal(units.length())))
            throw std::invalid_argument("Invalid tracer units");
        io_.exceptions(std::ios::failbit | std::ios::badbit);
        if (restartSeconds) {
            io_.open(path, std::ios::binary | std::ios::in | std::ios::out);
            resume(*restartSeconds);
        } else {
            io_.open(path, std::ios::binary | std::ios::out | std::ios::noreplace);
            write(header(0));
        }
    }

    Units units() const { return units_; }
    void reserve(std::size_t count) { particles_.reserve(count); }
    std::size_t size() const { return particles_.size(); }
    Vector const &position(std::size_t id) const { return particles_.at(id).x; }

    void seed(Vector position, double mass, nuclear::Fractions const &native) {
        if (time_ || failed_) throw std::logic_error("Cannot reseed a tracer history");
        checkSeed(mass, native);
        if (!std::ranges::all_of(position, [](double a) { return std::isfinite(a); }))
            throw std::invalid_argument("Invalid tracer position");
        particles_.push_back({position, {}});
        write(mass);
        write(native);
    }

    // Use the old velocity saved with each tracer and the new velocity at
    // the Euler predictor. Re-locate the corrected point on the new leaves.
    // On failure discard this writer and revert to a matching checkpoint.
    void capture(double seconds, auto const &velocity, auto const &sample) {
        if (failed_ || particles_.empty() || !std::isfinite(seconds) ||
            (time_ && !(seconds > *time_)))
            throw std::logic_error("Expected a nonempty, advancing tracer history");
        failed_ = true;
        if (!time_) {
            io_.seekp(0);
            write(header(size()));
            io_.seekp(0, std::ios::end);
        }
        double const dt = seconds - time_.value_or(seconds);
        write(seconds);
        for (auto &[x, v] : particles_) {
            if (dt) {
                Vector predictor;
                for (int d = 0; d < 3; ++d) predictor[d] = x[d] + dt * v[d];
                auto const next = velocity(predictor);
                for (int d = 0; d < 3; ++d) x[d] += 0.5 * dt * (v[d] + next[d]);
            }
            auto const s = sample(x);
            v = s.velocity;
            Row const r{x[0], x[1], x[2], v[0], v[1], v[2],
                s.density, s.temperature, s.energy, s.potential};
#ifndef NDEBUG
            if (!(s.density > 0 && s.temperature > 0 && s.energy >= 0 && s.potential <= 0) ||
                !std::ranges::all_of(r, [](double a) { return std::isfinite(a); }))
                throw std::domain_error("Invalid tracer sample");
#endif
            write(r);
        }
        io_.flush();
        time_ = seconds;
        failed_ = false;
    }
};

}    // namespace supernova
