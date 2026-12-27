#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>

#include <cuda_runtime.h>

namespace grrad::detail {

inline void checkCuda(cudaError_t status) {
    if (status != cudaSuccess) {
        throw std::runtime_error(std::string("GR radiation CUDA: ") + cudaGetErrorString(status));
    }
}

template <typename T>
class DeviceArray {
    T *data = nullptr;
    std::size_t size;
public:
    explicit DeviceArray(std::size_t count, T const *source = nullptr) : size(count) {
        if (size) {
            checkCuda(cudaMalloc(&data, size * sizeof(T)));
            if (source) {
                auto const err = cudaMemcpy(data, source, size * sizeof(T), cudaMemcpyHostToDevice);
                if (err != cudaSuccess) {
                    cudaFree(data);
                    checkCuda(err);
                }
            }
        }
    }
    DeviceArray(DeviceArray const &) = delete;
    DeviceArray &operator=(DeviceArray const &) = delete;
    ~DeviceArray() { if (data) cudaFree(data); }
    T *get() const { return data; }
    void read(T *dest) const {
        checkCuda(cudaMemcpy(dest, data, size * sizeof(T), cudaMemcpyDeviceToHost));
    }
};

} // namespace grrad::detail
