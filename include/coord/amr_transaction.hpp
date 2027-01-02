// Owner-local lifetime of a synchronized disk endpoint. The driver supplies
// validated route plans, matching collective decisions and a fresh run on load.
#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "coord/amr_checkpoint_disk.hpp"

namespace coord::adaptivity {

namespace detail {
    inline DiskEuler::Count nextDiskCounter(DiskEuler::Count n) {
        if (n == std::numeric_limits<DiskEuler::Count>::max())
            throw std::overflow_error("Disk transaction counter exhausted");
        return n + 1;
    }
}    // namespace detail

template <class Routes>
class DiskTransaction {
    static_assert(std::is_nothrow_swappable_v<Routes>);
    using Count = DiskEuler::Count;
    using Field = DiskEuler::Op::Field;
    using Ledger = DiskEuler::Ledger;

public:
    struct Layout {
        std::vector<Leaf<2>> leaves;
        std::vector<Index> owners;
        Routes routes;
    };

    struct Endpoint {
        Layout layout;
        Field field;    // Only this site's rows, ordered by global leaf index.
        Ledger ledger;
    };

    struct Ticket {
        Count run, generation, step, attempt;
        bool operator==(Ticket const &) const = default;
    };

    // Initial setup and v1 restore validate the physical endpoint before
    // construction. Each live transaction outlives individual advance calls.
    DiskTransaction(Count run, Index site, Index sites, DiskEuler::Parameters const &parameters,
        Endpoint initial)
      : run_(run)
      , site_(site)
      , sites_(sites)
      , parameters_(parameters)
      , live_(std::move(initial)) {
        if (!run || site >= sites) throw std::invalid_argument("Invalid disk participant");
        checkLayout(live_.layout, live_.field.size());
    }

    DiskTransaction(DiskTransaction const &) = delete;
    DiskTransaction &operator=(DiskTransaction const &) = delete;

    Endpoint const &accepted() const {
        if (phase_ == Phase::publishing) throw std::logic_error("Disk publication in progress");
        return live_;
    }

    Count generation() const {
        (void)accepted();
        return generation_;
    }
    bool poisoned() const { return phase_ == Phase::poisoned; }

    Ticket begin() {
        auto const &h = live_.ledger;
        if (phase_ != Phase::idle || h.event >= parameters_.events ||
            h.steps >= std::numeric_limits<std::uint32_t>::max())
            throw std::logic_error("Cannot start disk trial");
        retries_ = 0;
        cap_ = parameters_.eventTime(h.event + 1) - h.time;
        return issue();
    }

    double cap(Ticket id) const {
        check(id, Phase::active);
        return cap_;
    }

    // Only a drained, globally rejected RK stage can take this path.
    Ticket retry(Ticket id, double failedDt) {
        check(id, Phase::active);
        phase_ = Phase::idle;
        if (!(failedDt > 0 && failedDt <= cap_) || retries_ == 12 ||
            !(live_.ledger.time + 0.5 * failedDt > live_.ledger.time))
            throw std::domain_error("Disk retry exhausted or invalid");
        cap_ = 0.5 * failedDt;
        ++retries_;
        return issue();
    }

    // Pass a replacement only for an event that changes topology or placement.
    // Setup, assembly, validation and inspection all precede the ready vote.
    // On failure the driver contributes a negative vote and calls reject on
    // every participant, including ones that are already prepared.
    Count prepare(Ticket id, Ledger const &h, Field field,
        std::optional<Layout> replacement = {}) {
        check(id, Phase::active);
        auto const &old = live_.ledger;
        double const stop = parameters_.eventTime(old.event + 1);
        double const t = h.lastDt == stop - old.time ? stop : old.time + h.lastDt;
        bool const event = t == stop;
        if (!(h.lastDt > 0 && h.lastDt <= cap_ && t > old.time && t <= stop && h.time == t &&
                h.steps == old.steps + 1 && h.event == old.event + event &&
                h.retries == old.retries + retries_ && h.minTheta >= 0 && h.minTheta <= old.minTheta))
            throw std::invalid_argument("Invalid trial clock");

        Count splits = 0, merges = 0;
        Count next = generation_;
        if (replacement) {
            if (!event) throw std::invalid_argument("Unscheduled disk layout change");
            checkLayout(*replacement, field.size());
            forEachFamily<2>(live_.layout.leaves, replacement->leaves,
                [&](Index, Index take, Index, Index put) {
                    splits += put > 1;
                    merges += take > 1;
                });
            if (!splits && !merges && replacement->owners == live_.layout.owners)
                throw std::invalid_argument("Redundant disk layout change");
            next = detail::nextDiskCounter(generation_);
        } else if (field.size() != live_.field.size()) {
            throw std::invalid_argument("Missing local disk row");
        }
        if (h.splits != old.splits + splits || h.merges != old.merges + merges ||
            h.initial != old.initial || h.source != old.source || h.limited < old.limited ||
            h.limited - old.limited > 4 * splits + merges ||
            (!splits && !merges && (h.remap != old.remap || h.limiter != old.limiter)))
            throw std::invalid_argument("Invalid trial transfer ledger");

        if (replacement) pending_.emplace(std::move(*replacement));
        field_.swap(field);
        ledger_ = h;
        phase_ = Phase::ready;
        return next;
    }

    // Check ticket and prospective generation at the ready vote. After a yes
    // from all participants the local publication path cannot fail. Block
    // readers and new work until the driver confirms all swaps have completed.
    bool ready(Ticket id, Count next) const noexcept {
        return phase_ == Phase::ready && id == ticket_ && next == generation_ + pending_.has_value();
    }

    [[nodiscard]] bool publish(Ticket id, Count next) noexcept {
        if (!ready(id, next)) return false;
        using std::swap;
        static_assert(std::is_nothrow_swappable_v<Layout>);
        if (pending_) swap(live_.layout, *pending_);
        live_.field.swap(field_);
        live_.ledger = ledger_;
        generation_ = next;
        phase_ = Phase::publishing;
        return true;
    }

    void confirm(Ticket id) {
        check(id, Phase::publishing);
        clear(Phase::idle);
    }

    void reject(Ticket id, bool protocolFailure = false) {
        if ((phase_ != Phase::active && phase_ != Phase::ready) || id != ticket_)
            throw std::logic_error("Invalid disk rejection");
        clear(protocolFailure ? Phase::poisoned : Phase::idle);
    }

private:
    enum class Phase { idle, active, ready, publishing, poisoned };
    Count const run_;
    Index const site_, sites_;
    DiskEuler::Parameters const parameters_;
    Endpoint live_;
    Count generation_ = 0;
    Ticket ticket_{};
    Phase phase_ = Phase::idle;
    double cap_ = 0;
    Count retries_ = 0;
    std::optional<Layout> pending_;
    Field field_;
    Ledger ledger_{};

    void checkLayout(Layout const &layout, std::size_t rows) const {
        if (layout.leaves.size() != layout.owners.size())
            throw std::invalid_argument("Incomplete disk placement");
        std::size_t local = 0;
        for (auto owner : layout.owners) {
            if (owner >= sites_) throw std::invalid_argument("Invalid disk owner");
            local += owner == site_;
        }
        if (rows != local) throw std::invalid_argument("Missing local disk row");
        forest::plan(forest::coreWedges<2>(), layout.leaves, [](auto const &) {}, [](auto, auto) {});
    }

    Ticket issue() {
        auto const attempt = detail::nextDiskCounter(ticket_.attempt);
        ticket_ = {run_, generation_, live_.ledger.steps, attempt};
        phase_ = Phase::active;
        return ticket_;
    }

    void check(Ticket id, Phase required) const {
        if (phase_ != required || id != ticket_) throw std::logic_error("Inactive disk ticket");
    }

    void clear(Phase phase) noexcept {
        pending_.reset();
        Field{}.swap(field_);
        phase_ = phase;
    }
};

}    // namespace coord::adaptivity
