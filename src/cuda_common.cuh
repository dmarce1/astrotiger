#pragma once

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include <cuda_runtime.h>

#include "cuda_backend.hpp"

namespace astro_cuda {

inline thread_local Transfers traffic;

inline void recordTransfer(cudaMemcpyKind kind, std::size_t bytes) noexcept {
    if (kind == cudaMemcpyHostToDevice) {
        ++traffic.uploads;
        traffic.bytesToDevice += bytes;
    } else if (kind == cudaMemcpyDeviceToHost) {
        ++traffic.downloads;
        traffic.bytesToHost += bytes;
    }
}

inline void check(cudaError_t status, char const *operation) {
    if (status != cudaSuccess)
        throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(status));
}

// Scratch storage. Growth discards the previous contents. Never double
// the high-water allocation just to retain obsolete stage data.
template <class T>
class Buffer {
    T *ptr_ = nullptr;
    std::size_t capacity_ = 0;

    void release() noexcept {
        if (ptr_)
            cudaFree(ptr_);
        ptr_ = nullptr;
        capacity_ = 0;
    }

public:
    Buffer() = default;
    explicit Buffer(std::size_t n) {
        reserve(n);
    }
    Buffer(Buffer const &) = delete;
    Buffer &operator=(Buffer const &) = delete;
    Buffer(Buffer &&other) noexcept {
        *this = std::move(other);
    }
    Buffer &operator=(Buffer &&other) noexcept {
        if (this != &other) {
            release();
            ptr_ = std::exchange(other.ptr_, nullptr);
            capacity_ = std::exchange(other.capacity_, 0);
        }
        return *this;
    }
    ~Buffer() {
        release();
    }
    T *data() {
        return ptr_;
    }
    T const *data() const {
        return ptr_;
    }
    void reserve(std::size_t n) {
        if (n <= capacity_)
            return;
        if (n > std::numeric_limits<std::size_t>::max() / sizeof(T))
            throw std::length_error("CUDA buffer size overflow");
        release();
        check(cudaMalloc(&ptr_, n * sizeof(T)), "cudaMalloc");
        capacity_ = n;
    }
    void upload(T const *src, std::size_t n) {
        reserve(n);
        if (n) {
            check(cudaMemcpy(ptr_, src, n * sizeof(T), cudaMemcpyHostToDevice), "CUDA upload");
            recordTransfer(cudaMemcpyHostToDevice, n * sizeof(T));
        }
    }
    void download(T *dst, std::size_t n) const {
        if (n > capacity_)
            throw std::length_error("CUDA download exceeds buffer");
        if (n) {
            check(cudaMemcpy(dst, ptr_, n * sizeof(T), cudaMemcpyDeviceToHost), "CUDA download");
            recordTransfer(cudaMemcpyDeviceToHost, n * sizeof(T));
        }
    }
};

}    // namespace astro_cuda
