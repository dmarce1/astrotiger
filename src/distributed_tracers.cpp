#include <algorithm>
#include <array>
#include <bit>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <stdexcept>
#include <system_error>
#include <utility>
#include <vector>

#include <boost/crc.hpp>
#include <fcntl.h>
#include <hpx/serialization/array.hpp>
#include <sys/stat.h>
#include <unistd.h>

#include "amr_collective_sequence.hpp"
#include "distributed_tracers.hpp"

namespace supernova {
namespace {

namespace d = amr::distributed;
using Word = std::uint64_t;
using Header = std::array<Word, 6 + nuclear::count>;
using Ballot = std::array<Word, 5>;
constexpr Word limit = std::numeric_limits<off_t>::max();

struct Combine {
    static constexpr char const *name = "/octoII/tracers/status/";
    Ballot operator()(Ballot a, Ballot const &b) const {
        return {a[0] | b[0] | Word(a[1] != b[1]), std::min(a[1], b[1]),
            a[2] + b[2], a[3] ^ b[3], a[4] | b[4]};
    }
};

Header header(Units u, Word n) {
    Header h{std::bit_cast<Word>(std::array{'O','2','T','R','A','C','0','1'}),
        n, nuclear::count, std::bit_cast<Word>(u.density), std::bit_cast<Word>(u.velocity),
        std::bit_cast<Word>(u.seconds)};
    std::size_t i = 6;
    for (auto const id : nuclear::isotopes()) h[i++] = 1000 * id.Z + id.A;
    return h;
}

// SciDAC-style rotated per-record CRCs. The absolute word offset is stable
// across repartition, buffering and restart with a different number of sites.
Word digest(Word offset, void const *data, std::size_t stride, std::size_t rows) {
    Word result = 0;
    auto const *bytes = static_cast<char const *>(data);
    for (std::size_t i = 0; i < rows; ++i) {
        boost::crc_32_type crc;
        crc.process_bytes(bytes + i * stride, stride);
        auto const c = std::uint32_t(crc.checksum());
        Word const k = (offset + i * stride) / sizeof(Word);
        result ^= (Word(std::rotl(c, int(k % 29))) << 32) | std::rotl(c, int(k % 31));
    }
    return result;
}

[[noreturn]] void ioError(char const *what) {
    throw std::system_error(errno, std::generic_category(), what);
}

void transfer(Word offset, std::size_t length, auto const &call) {
    for (std::size_t done = 0; done < length;) {
        auto const n = call(done, length - done, off_t(offset + done));
        if (n == -1 && errno == EINTR) continue;
        if (n < 0) ioError("Tracer I/O");
        if (!n) throw std::runtime_error("Incomplete tracer record");
        done += std::size_t(n);
    }
}

Word fileSize(int fd) {
    struct stat s;
    if (::fstat(fd, &s)) ioError("Tracer status");
    return s.st_size;
}

}    // namespace

DistributedTracers::Vote DistributedTracers::agree(std::exception_ptr error, Word tag, bool any) {
    Ballot vote{Word(bool(error)), tag, particles_.size(), state_.checksum, Word(any)};
    if (sites_ > 1) {
        ++traffic_.votes;
        vote = d::reduceOwners<Combine>(std::move(vote));
    }
    if (error) std::rethrow_exception(error);
    if (vote[0]) throw std::runtime_error("Tracer owners disagree or a peer failed");
    return {vote[2], vote[3], vote[4]};
}

DistributedTracers::DistributedTracers(std::filesystem::path const &path, Units original,
    Word configuration, std::optional<TracerCheckpoint> restart, std::optional<double> hydroSeconds)
    : original_(original) {
    state_.configuration = configuration;
    std::filesystem::path absolute;
    try {
        checked([&] {
            absolute = std::filesystem::absolute(path);
            if (!(original.density > 0 && std::isfinite(original.density) &&
                  original.velocity > 0 && original.seconds > 0 && std::isnormal(original.length())) ||
                restart.has_value() != hydroSeconds.has_value())
                throw std::invalid_argument("Invalid tracer units or missing hydro clock");
        }, configuration);
        // Reject differing output names before a peer opens an unrelated file.
        auto const &name = absolute.native();
        agree({}, digest(0, name.data(), name.size(), 1));
        auto const expected = header(original, 0);
        agree({}, digest(0, &expected, sizeof(expected), 1), false);
        checked([&] {
            if (!me_) {
                fd_ = ::open(absolute.c_str(), O_RDWR | O_CLOEXEC | (restart ? 0 : O_CREAT | O_EXCL), 0666);
                if (fd_ < 0) ioError("Open tracer history");
            }
        }, Word(bool(restart)));
        checked([&] {
            if (me_) {
                fd_ = ::open(absolute.c_str(), O_RDWR | O_CLOEXEC);
                if (fd_ < 0) ioError("Open peer tracer history");
            }
        });
        if (restart) restore(*restart, *hydroSeconds);
    } catch (...) {
        if (fd_ >= 0) ::close(fd_);
        throw;
    }
}

DistributedTracers::~DistributedTracers() {
    if (fd_ >= 0) ::close(fd_);
}

void DistributedTracers::write(Word offset, void const *data, std::size_t stride, std::size_t rows) {
    auto const *bytes = static_cast<char const *>(data);
    transfer(offset, stride * rows, [&](auto done, auto n, auto at) {
        ++traffic_.writes;
        return ::pwrite(fd_, bytes + done, n, at);
    });
    traffic_.written += stride * rows;
    state_.checksum ^= digest(offset, data, stride, rows);
}

void DistributedTracers::beginSeeds(Word count) {
    checked([&] {
        if (failed_ || size() || !count || count > (limit - sizeof(Header) - 8) /
                (sizeof(Seed) + sizeof(Row)))
            throw std::invalid_argument("Invalid tracer seed count or reseed");
    }, count);
    failed_ = true;
    checked([&] {
        if (!me_) {
            auto const h = header(original_, count);
            write(0, &h, sizeof(h), 1);
        }
    });
    state_.count = count;
    state_.bytes = sizeof(Header);
}

bool DistributedTracers::beginFrame(double seconds, bool accepted) {
    if (agree({}, std::bit_cast<Word>(seconds), !accepted).any) return false;
    if (failed_ || !size() || !std::isfinite(seconds) ||
        (state_.frames && !(seconds > state_.seconds)) ||
        state_.bytes > limit - sizeof(double) - size() * sizeof(Row))
        throw std::logic_error("Invalid tracer frame or non-advancing clock");
    return true;
}

DistributedTracers::Buffers DistributedTracers::exchange(Buffers &&out) {
    for (std::size_t i = 0; i < sites_; ++i) {
        if (i == me_ || out[i].empty()) continue;
        ++traffic_.packets;
        traffic_.bytes += out[i].size() * sizeof(double);
    }
    ++traffic_.exchanges;
    return d::exchange(std::move(out));
}

void DistributedTracers::receive(Buffers &&out, bool carryVelocity) {
    OCTOII_APEX_SCOPE(timer, "tracers.migrate");
    auto const packets = exchange(std::move(out));
    auto const vote = checked([&] {
        std::size_t const stride = carryVelocity ? 7 : 4;
        std::size_t total = particles_.size();
        for (auto const &packet : packets) {
            if (packet.size() % stride) throw std::runtime_error("Short tracer packet");
            total += packet.size() / stride;
        }
        particles_.reserve(total);
        for (auto const &packet : packets) {
            if (packet.empty()) continue;
            auto const split = particles_.size();
            for (std::size_t i = 0; i < packet.size(); i += stride) {
                Word const id = std::bit_cast<Word>(packet[i]);
                if (id >= size()) throw std::runtime_error("Invalid incoming tracer ID");
                Vector v{};
                if (carryVelocity) std::copy_n(packet.data() + i + 4, 3, v.begin());
                particles_.push_back({id, {packet[i+1], packet[i+2], packet[i+3]}, v});
            }
            std::inplace_merge(particles_.begin(), particles_.begin() + split, particles_.end(),
                [](auto const &a, auto const &b) { return a.id < b.id; });
        }
    });
    if (vote.count != size()) throw std::runtime_error("Lost tracer in migration");
}

// Exact ID cover at creation and checkpoint. Validate contiguous runs, not
// just a sum or an XOR (a duplicate can replace a missing ID at fixed count).
void DistributedTracers::verifyIds() {
    if (sites_ == 1) return;    // sorted, in range, count already checked
    Word const width = (size() + sites_ - 1) / sites_;
    Buffers out(sites_);
    for (std::size_t i = 0; i < particles_.size();) {
        Word const lo = particles_[i++].id;
        auto const peer = lo / width;
        Word hi = lo + 1;
        while (i < particles_.size() && particles_[i].id == hi && hi < (peer + 1) * width) {
            ++i;
            ++hi;
        }
        out[peer].push_back(std::bit_cast<double>(lo));
        out[peer].push_back(std::bit_cast<double>(hi));
    }
    auto const incoming = exchange(std::move(out));
    checked([&] {
        Word const begin = std::min(size(), me_ * width);
        Word const end = std::min(size(), (me_ + 1) * width);
        std::vector<bool> seen(end - begin);
        Word count = 0;
        for (auto const &packet : incoming) {
            if (packet.size() % 2) throw std::runtime_error("Short tracer ID run");
            for (std::size_t i = 0; i < packet.size(); i += 2) {
                Word const lo = std::bit_cast<Word>(packet[i]);
                Word const hi = std::bit_cast<Word>(packet[i + 1]);
                if (lo < begin || hi > end || lo >= hi)
                    throw std::runtime_error("Invalid tracer ID run");
                for (Word id = lo; id < hi; ++id) {
                    if (seen[id - begin]) throw std::runtime_error("Duplicate tracer ID");
                    seen[id - begin] = true;
                }
                count += hi - lo;
            }
        }
        if (count != end - begin) throw std::runtime_error("Missing tracer ID");
    });
}

TracerCheckpoint DistributedTracers::checkpoint(double hydroSeconds) {
    OCTOII_APEX_SCOPE(timer, "tracers.checkpoint");
    auto const vote = checked([&] {
        if (failed_ || !state_.frames || hydroSeconds != state_.seconds ||
            fileSize(fd_) != state_.bytes)
            throw std::runtime_error("Unsynchronized tracer checkpoint");
        if (::fdatasync(fd_)) ioError("Flush tracer checkpoint");
    });
    if (vote.count != size()) throw std::runtime_error("Incomplete tracer checkpoint");
    verifyIds();
    auto saved = state_;
    saved.checksum = vote.checksum;
    return saved;
}

void DistributedTracers::restore(TracerCheckpoint const &saved, double seconds) {
    OCTOII_APEX_SCOPE(timer, "tracers.restart");
    Word const n = saved.count;
    checked([&] {
        if (!n || !saved.frames || saved.configuration != state_.configuration ||
            seconds != saved.seconds || !std::isfinite(seconds) || saved.bytes != fileSize(fd_) ||
            n > (limit - sizeof(Header) - 8) / (sizeof(Seed) + sizeof(Row)))
            throw std::invalid_argument("Invalid tracer checkpoint metadata");
        Word const start = sizeof(Header) + n * sizeof(Seed);
        Word const stride = sizeof(double) + n * sizeof(Row);
        if (saved.frames > (limit - start) / stride || start + stride * saved.frames != saved.bytes)
            throw std::invalid_argument("Wrong tracer prefix length");
    }, saved.checksum);
    agree({}, std::bit_cast<Word>(seconds));
    agree({}, saved.frames);
    state_ = saved;
    state_.checksum = 0;
    auto const vote = checked([&] {
        auto const read = [&](Word offset, void *data, std::size_t stride, std::size_t rows) {
            transfer(offset, stride * rows, [&](auto done, auto bytes, auto at) {
                return ::pread(fd_, static_cast<char *>(data) + done, bytes, at);
            });
            state_.checksum ^= digest(offset, data, stride, rows);
        };
        if (!me_) {
            Header h;
            read(0, &h, sizeof(h), 1);
            if (h != header(original_, n))
                throw std::invalid_argument("Wrong tracer units, network or version");
        }
        // Re-read disjoint ID intervals. No owner gathers any history.
        Word const width = (n + sites_ - 1) / sites_;
        Word const lo = std::min(n, me_ * width), hi = std::min(n, lo + width);
        particles_.reserve(hi - lo);
        auto const records = [&]<class T>(Word base, std::vector<T> &buffer, auto const &visit) {
            for (Word first = lo; first < hi; first += buffer.size()) {
                auto const count = std::min<Word>(hi - first, buffer.size());
                read(base + first * sizeof(T), buffer.data(), sizeof(T), count);
                for (Word j = 0; j < count; ++j) visit(first + j, buffer[j]);
            }
        };
        {
            std::vector<Seed> seeds(std::min<Word>(hi - lo, 65536 / sizeof(Seed)));
            records(sizeof(Header), seeds, [](Word, Seed const &s) {
                double sum = 0;
                for (std::size_t j = 1; j < s.size(); ++j) {
                    if (!(s[j] >= 0)) throw std::invalid_argument("Invalid stored abundance");
                    sum += s[j];
                }
                if (!(s[0] > 0 && std::isfinite(s[0]) && std::abs(sum - 1) <= 1.e-12))
                    throw std::invalid_argument("Invalid stored tracer seed");
            });
        }
        std::vector<Row> rows(std::min<Word>(hi - lo, 65536 / sizeof(Row)));
        Word offset = sizeof(Header) + n * sizeof(Seed);
        double previous = -std::numeric_limits<double>::infinity();
        for (Word frame = 0; frame < saved.frames; ++frame) {
            if (!me_) {
                double t;
                read(offset, &t, sizeof(t), 1);
                if (!(t > previous && std::isfinite(t)))
                    throw std::invalid_argument("Invalid stored tracer clock");
                previous = t;
            }
            records(offset + sizeof(double), rows, [&](Word id, Row const &r) {
                if (frame + 1 != saved.frames) return;
                if (!(r[6] > 0 && r[7] > 0 && r[8] >= 0 && r[9] <= 0) ||
                    !std::ranges::all_of(r, [](double a) { return std::isfinite(a); }))
                    throw std::invalid_argument("Invalid stored tracer endpoint");
                particles_.push_back({id, {r[0], r[1], r[2]}, {r[3], r[4], r[5]}});
            });
            offset += sizeof(double) + n * sizeof(Row);
        }
        if (!me_ && previous != seconds) throw std::invalid_argument("Wrong tracer restart clock");
    }, n);
    if (vote.count != n || vote.checksum != saved.checksum)
        throw std::runtime_error("Corrupt tracer prefix");
}

}    // namespace supernova
