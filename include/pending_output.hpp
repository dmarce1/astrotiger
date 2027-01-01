#pragma once

#include <cerrno>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <utility>

#include <fcntl.h>
#include <sys/file.h>
#include <sys/stat.h>
#include <unistd.h>

namespace output_detail {

// Silo and HDF5 transfer the requested number of cells through a raw pointer.
inline auto* modeData(auto& mode, std::size_t cells) {
    if (std::size(mode) != cells) {
        throw std::runtime_error("Field mode size does not match the grid");
    }
    return std::begin(mode);
}

// A separate lock spans creation through publication. HDF5 and Silo can
// lock the data inode themselves, and streams may never lock it. Only a
// matching OctoII record permits recovery after the owning process dies.
class PendingOutput {
    struct Descriptor {
        int fd = -1;
        ~Descriptor() {
            if (fd >= 0) ::close(fd);
        }
    };

    Descriptor lock_;
    std::string guard_, record_;
    bool active_ = false;

    [[noreturn]] void refuse() const {
        throw std::ios_base::failure("Cannot reserve temporary output " + path +
            ". Check the directory and wait for any active writer. If none is running, "
            "move the temporary file and its .lock file aside before retrying");
    }

    static bool regular(struct stat const &s) {
        return S_ISREG(s.st_mode) && s.st_uid == ::geteuid() && s.st_nlink == 1;
    }

    static bool matches(std::string const &name, int fd) {
        struct stat a, b;
        return !::fstat(fd, &a) && !::lstat(name.c_str(), &b) && regular(b) &&
            a.st_ino == b.st_ino && a.st_dev == b.st_dev;
    }

    // Include birth time where available to distinguish inode reuse.
    std::string identity(std::string const &name) const {
        struct stat s;
        if (::lstat(name.c_str(), &s) || !regular(s)) refuse();
        std::string result = std::to_string(s.st_dev) + " " + std::to_string(s.st_ino);
#if defined(__linux__) && defined(STATX_BTIME)
        struct statx details;
        if (!::statx(AT_FDCWD, name.c_str(), AT_SYMLINK_NOFOLLOW, STATX_BTIME, &details) &&
            (details.stx_mask & STATX_BTIME)) {
            result += " " + std::to_string(details.stx_btime.tv_sec) + " " +
                std::to_string(details.stx_btime.tv_nsec);
        }
#endif
        return result + "\n";
    }

    void stamp(std::string const &text) {
        if (::pwrite(lock_.fd, text.data(), text.size(), 0) != ssize_t(text.size()) ||
            ::ftruncate(lock_.fd, text.size())) refuse();
    }

public:
    std::string const path;

    explicit PendingOutput(std::string name) : path(std::move(name)) {}
    PendingOutput(PendingOutput const&) = delete;
    PendingOutput& operator=(PendingOutput const&) = delete;

    // Only the actual writing rank calls prepare and claim. Neither an idle
    // output nor a checkpoint read should create or probe a lock file.
    std::string const &prepare(bool writing = true) {
        if (!writing) return path;
        if (lock_.fd >= 0) refuse();
        guard_ = path + ".lock";
        int constexpr flags = O_RDWR | O_NONBLOCK | O_NOFOLLOW | O_CLOEXEC;
        lock_.fd = ::open(guard_.c_str(), flags | O_CREAT | O_EXCL, 0600);
        bool const fresh = lock_.fd >= 0;
        if (!fresh && errno == EEXIST) lock_.fd = ::open(guard_.c_str(), flags);
        if (lock_.fd < 0 || ::flock(lock_.fd, LOCK_EX | LOCK_NB) || !matches(guard_, lock_.fd)) refuse();
        std::string const header = "OctoII v1 " + identity(guard_);
        struct stat info;
        if (fresh) {
            active_ = true;
            if (!::lstat(path.c_str(), &info) || errno != ENOENT) refuse();
        } else {
            char bytes[192];
            auto const count = ::read(lock_.fd, bytes, sizeof bytes);
            if (count <= 0 || count == ssize_t(sizeof bytes)) refuse();
            std::string const previous(bytes, count);
            if (!previous.starts_with(header)) refuse();
            if (!::lstat(path.c_str(), &info)) {
                if (!regular(info) || previous != header + identity(path)) refuse();
                Descriptor data{::open(path.c_str(), flags)};
                if (data.fd < 0 || ::flock(data.fd, LOCK_EX | LOCK_NB) || !matches(path, data.fd) ||
                    !matches(guard_, lock_.fd) || previous != header + identity(path) ||
                    ::unlink(path.c_str())) refuse();
            } else if (errno != ENOENT) refuse();
            active_ = true;
        }
        // A nested checkpoint may take a long time before it creates this
        // output. A death here leaves a recognizable lock without a payload.
        stamp(header);
        return path;
    }

    void claim(bool writing = true) {
        if (!writing) return;
        if (!active_ || !matches(guard_, lock_.fd)) refuse();
        record_ = identity(path);
        stamp("OctoII v1 " + identity(guard_) + record_);
    }

    void open(std::ofstream &out, std::ios::openmode mode = std::ios::out) {
        prepare();
        try {
            out.open(path, mode | std::ios::noreplace);
        } catch (std::ios_base::failure const &) {
            refuse();
        }
        if (!out.is_open()) refuse();
        claim();
    }

    void reserve() {
        std::ofstream placeholder;
        open(placeholder);
    }

    ~PendingOutput() {
        if (!active_ || !matches(guard_, lock_.fd)) return;
        if (!record_.empty()) {
            try {
                if (identity(path) == record_) ::unlink(path.c_str());
            } catch (...) {
                // A missing or replaced file is no longer ours to clean up.
            }
        }
        ::unlink(guard_.c_str());
    }

    void publish(std::string const &filename) {
        if (record_.empty() || !matches(guard_, lock_.fd) || record_ != identity(path)) refuse();
        std::filesystem::rename(path, filename);
        record_.clear();
    }
};

}    // namespace output_detail
