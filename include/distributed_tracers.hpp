// One controller per HPX locality, entering the same operations in order.
// File row is permanent. Only position, last velocity and ID follow the flow.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_collectives.hpp"
#include "supernova_tracers.hpp"

namespace supernova {

struct TracerCheckpoint {
    std::uint64_t count, frames, bytes, checksum, configuration;
    double seconds;

    bool operator==(TracerCheckpoint const &) const = default;
    void serialize(auto &ar, unsigned) {
        ar & count & frames & bytes & checksum & configuration & seconds;
    }
};

struct TracerParticle {
    std::uint64_t id;
    Vector x, v;
};

struct TracerTraffic {
    std::uint64_t movers = 0, packets = 0, bytes = 0, exchanges = 0, votes = 0;
    std::uint64_t writes = 0, written = 0;
};

class DistributedTracers {
    using Word = std::uint64_t;
    using Seed = std::array<double, 1 + nuclear::count>;
    using Row = std::array<double, 10>;
    using Buffers = std::vector<std::vector<double>>;
    struct Vote {
        Word count, checksum, any;
    };

    std::size_t const me_ = amr::distributed::rank(), sites_ = amr::distributed::sites();
    Units original_;
    TracerCheckpoint state_{};
    TracerTraffic traffic_;
    std::vector<TracerParticle> particles_;
    int fd_ = -1;
    bool failed_ = false;

    Vote agree(std::exception_ptr error, Word tag, bool any = false);
    Vote checked(auto const &work, Word tag = 0) {
        std::exception_ptr error;
        try {
            work();
        } catch (...) {
            error = std::current_exception();
        }
        return agree(error, tag);
    }

    void restore(TracerCheckpoint const &saved, double seconds);
    void beginSeeds(Word count);
    void verifyIds();
    void write(Word offset, void const *data, std::size_t stride, std::size_t rows);
    Buffers exchange(Buffers &&out);
    void receive(Buffers &&out, bool carryVelocity);
    bool beginFrame(double seconds, bool accepted);

    // Bound temporary output independently of the number of tracers. Adjacent
    // permanent IDs coalesce even if their hydro patches are different.
    template <class Record>
    class Runs {
        DistributedTracers &writer_;
        Word base_, first_ = 0;
        std::vector<Record> rows_;

    public:
        Runs(DistributedTracers &writer, Word base) : writer_(writer), base_(base) {
            rows_.reserve(std::min<std::size_t>(writer.size(), 65536 / sizeof(Record)));
        }

        void flush() {
            if (rows_.empty()) return;
            writer_.write(base_ + first_ * sizeof(Record), rows_.data(), sizeof(Record), rows_.size());
            rows_.clear();
        }

        Record &next(Word id) {
            if (id != first_ + rows_.size() || rows_.size() == rows_.capacity()) flush();
            if (rows_.empty()) first_ = id;
            return rows_.emplace_back();
        }
    };

    // Compact retained particles in place. No exchange if all destinations
    // are local. The vote also propagates a single owner's lookup failure.
    void route(auto const &destination, bool carryVelocity) {
        Buffers out(sites_);
        std::size_t retained = 0;
        std::exception_ptr error;
        try {
            for (auto &p : particles_) {
                std::size_t const peer = destination(p);
                if (peer == me_) {
                    if (&particles_[retained] != &p) particles_[retained] = p;
                    ++retained;
                } else {
                    auto &packet = out.at(peer);
                    packet.push_back(std::bit_cast<double>(p.id));
                    packet.insert(packet.end(), p.x.begin(), p.x.end());
                    if (carryVelocity) packet.insert(packet.end(), p.v.begin(), p.v.end());
                }
            }
        } catch (...) {
            error = std::current_exception();
        }
        auto const vote = agree(error, carryVelocity, retained != particles_.size());
        if (vote.count != size()) throw std::runtime_error("Lost tracer before migration");
        if (!vote.any) return;
        traffic_.movers += particles_.size() - retained;
        particles_.resize(retained);
        receive(std::move(out), carryVelocity);
    }

public:
    // Persist the returned checkpoint alongside the hydro state. Supply its
    // independent physical time on restart and the same configuration ID.
    DistributedTracers(std::filesystem::path const &path, Units original, Word configuration,
        std::optional<TracerCheckpoint> restart = {}, std::optional<double> hydroSeconds = {});
    ~DistributedTracers();
    DistributedTracers(DistributedTracers const &) = delete;
    DistributedTracers &operator=(DistributedTracers const &) = delete;

    Units units() const { return original_; }
    Word size() const { return state_.count; }
    std::span<TracerParticle const> local() const { return particles_; }
    TracerTraffic const &traffic() const { return traffic_; }
    std::size_t residentBytes() const { return particles_.capacity() * sizeof(TracerParticle); }
    TracerCheckpoint checkpoint(double hydroSeconds);

    // generate(emit) emits strictly increasing local IDs in [0,count).
    // No second copy of the composition array is retained in memory.
    void seed(Word count, auto const &generate, std::size_t localCount = 0) {
        beginSeeds(count);
        auto const vote = checked([&] {
            particles_.reserve(localCount);
            Runs<Seed> seeds(*this, state_.bytes);
            generate([&](Word id, Vector const &x, double mass, nuclear::Fractions const &initial) {
                if (id >= count || (!particles_.empty() && id <= particles_.back().id) ||
                    !(mass > 0 && std::isfinite(mass)) ||
                    !std::ranges::all_of(x, [](double a) { return std::isfinite(a); }))
                    throw std::invalid_argument("Invalid tracer ID, position or mass");
                double sum = 0;
                for (double a : initial) {
                    if (!(a >= 0)) throw std::invalid_argument("Invalid tracer abundance");
                    sum += a;
                }
                if (!(std::abs(sum - 1) <= 1.e-12))
                    throw std::invalid_argument("Unnormalized tracer composition");
                particles_.push_back({id, x, {}});
                auto &s = seeds.next(id);
                s[0] = mass;
                std::ranges::copy(initial, s.begin() + 1);
            });
            seeds.flush();
        });
        if (vote.count != count) throw std::invalid_argument("Wrong global tracer count");
        verifyIds();
        state_.bytes += sizeof(Seed) * count;
        failed_ = false;
    }

    // Only ownership changes. Do not resample or advance the physical clock.
    void redistribute(auto const &owner) {
        if (failed_ || !size()) throw std::logic_error("Invalid tracer redistribution");
        failed_ = true;
        route([&](TracerParticle const &p) { return owner(p.x); }, true);
        failed_ = false;
    }

    // A veto on any owner discards the trial before touching particles or I/O.
    // An exception during an accepted frame poisons the writer. Recover from
    // the previous synchronized prefix instead of appending to a partial frame.
    bool capture(double seconds, auto const &owner, auto const &velocity,
        auto const &sample, bool accepted = true) {
        OCTOII_APEX_SCOPE(timer, "tracers.capture");
        if (!beginFrame(seconds, accepted)) return false;
        failed_ = true;
        if (state_.frames) {
            double const dt = seconds - state_.seconds;
            auto const predict = [dt](TracerParticle const &p) {
                Vector x;
                for (int d = 0; d < 3; ++d) x[d] = p.x[d] + dt * p.v[d];
                return x;
            };
            route([&](TracerParticle const &p) { return owner(predict(p)); }, true);
            route([&](TracerParticle &p) {
                auto const next = velocity(predict(p));
                for (int d = 0; d < 3; ++d) p.x[d] += .5 * dt * (p.v[d] + next[d]);
                return owner(p.x);
            }, false);
        } else {
            route([&](TracerParticle const &p) { return owner(p.x); }, false);
        }
        auto const done = checked([&] {
            OCTOII_APEX_SCOPE(output, "tracers.sample_and_write");
            Runs<Row> frame(*this, state_.bytes + sizeof(double));
            for (auto &[id, x, v] : particles_) {
                auto const s = sample(x);
                v = s.velocity;
                auto &r = frame.next(id);
                r = {x[0], x[1], x[2], v[0], v[1], v[2],
                    s.density, s.temperature, s.energy, s.potential};
#ifndef NDEBUG
                if (!(s.density > 0 && s.temperature > 0 && s.energy >= 0 && s.potential <= 0) ||
                    !std::ranges::all_of(r, [](double a) { return std::isfinite(a); }))
                    throw std::domain_error("Invalid distributed tracer sample");
#endif
            }
            frame.flush();
            if (!me_) write(state_.bytes, &seconds, sizeof(seconds), 1);
        });
        if (done.count != size()) throw std::runtime_error("Incomplete tracer frame");
        ++state_.frames;
        state_.seconds = seconds;
        state_.bytes += sizeof(double) + size() * sizeof(Row);
        failed_ = false;
        return true;
    }
};

}    // namespace supernova
