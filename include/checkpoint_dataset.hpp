// Shared validation for grid and particle checkpoint datasets.
#pragma once

#include <stdexcept>
#include <string>

#include <H5Cpp.h>

namespace checkpoint {

// Checkpoints written before the OctoII rename use the legacy attribute name.
// Only fall back when the current key is absent, never when its value is invalid.
template <bool writing>
char const *versionKey(H5::H5File const &file, char const *current, char const *legacy) {
    if constexpr (!writing) {
        if (!file.attrExists(current)) {
            if (file.attrExists(legacy)) {
                return legacy;
            }
            throw std::runtime_error("Missing " + std::string(current) + " in " + file.getFileName());
        }
    }
    return current;
}

// An unallocated chunk reads as fill values even when other chunks are
// present. Byte counts cannot tell us which chunks exist after compression.
inline bool fullyAllocated(H5::DataSet const& data, H5::DataSpace const& space) {
    auto const properties = data.getCreatePlist();
    if (properties.getLayout() != H5D_CHUNKED) {
        return data.getStorageSize() != 0;
    }
#if H5_VERSION_GE(1, 10, 5)
    hsize_t chunks = 0;
    if (H5Dget_num_chunks(data.getId(), space.getId(), &chunks) < 0 || !chunks) {
        return false;
    }
    hsize_t shape[H5S_MAX_RANK], tile[H5S_MAX_RANK];
    int const rank = space.getSimpleExtentDims(shape);
    if (properties.getChunk(rank, tile) != rank) {
        return false;
    }
    // Divide out one axis at a time so the expected product cannot overflow.
    for (int d = 0; d < rank; ++d) {
        hsize_t const count = 1 + (shape[d] - 1) / tile[d];
        if (chunks % count) {
            return false;
        }
        chunks /= count;
    }
    return chunks == 1;
#else
    H5D_space_status_t status;
    data.getSpaceStatus(status);
    return status == H5D_SPACE_STATUS_ALLOCATED;
#endif
}

inline void requireDataset(H5::DataSet const& data, H5::DataSpace const& space,
    H5::PredType const& type, std::string const& name, std::string const& path) {
    auto const actual = data.getSpace();
    if (H5Sextent_equal(actual.getId(), space.getId()) <= 0 ||
        data.getDataType() != type || !fullyAllocated(data, actual)) {
        throw std::runtime_error("Incompatible dataset " + name + " in " + path);
    }
}

}    // namespace checkpoint
