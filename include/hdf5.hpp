// Write modal cell data and mesh coordinates to HDF5 with XDMF metadata.
#ifndef WRITE_DG_HDF5_HPP
#define WRITE_DG_HDF5_HPP

#include <array>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <valarray>
#include <vector>

#include <H5Cpp.h>

#include "box.hpp"
#include "matrix.hpp"
#include "multi_index.hpp"
#include "tri_index.hpp"
#include "util.hpp"

template <typename T, int dimensions, int extent, int numModes, template <typename> typename S>
void writeHdf5(std::string filename, T const& h,
    S<std::array<std::valarray<T>, binco(dimensions + numModes - 1, dimensions)>> const& fieldData,
    std::vector<std::string> const& fieldNames) {
    constexpr LiteralBox<dimensions, int> kBox = Box<dimensions, int>(extent);
    using NodeIndex = MultiIndex<extent + 1, dimensions>;
    hid_t const file_id = H5Fcreate(filename.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    std::array<hsize_t, dimensions> dims;
    dims.fill(extent + 1);
    std::vector<T> buffer(NodeIndex::count());
    hid_t dataset_id, dataspace_id;
    auto const H5T_data_type = (sizeof(T) == sizeof(double)) ? H5T_NATIVE_DOUBLE : H5T_NATIVE_FLOAT;
    for (int d = 0; d < dimensions; ++d) {
        for (auto I = NodeIndex::begin(); I != NodeIndex::end(); ++I) {
            buffer[I] = I[dimensions - 1 - d] * h;
        }
        std::string const name(1, 'x' + d);
        dataspace_id = H5Screate_simple(dimensions, dims.data(), NULL);
        dataset_id = H5Dcreate(file_id, name.c_str(), H5T_data_type, dataspace_id, H5P_DEFAULT,
            H5P_DEFAULT, H5P_DEFAULT);
        H5Dwrite(dataset_id, H5T_data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer.data());
        H5Dclose(dataset_id);
        H5Sclose(dataspace_id);
    }
    dims.fill(extent);
    using IndexType = TriIndex<numModes, dimensions>;
    int const nf = fieldNames.size();
    for (int fi = 0; fi < nf; fi++) {
        for (IndexType Q = IndexType::begin(); Q != IndexType::end(); Q++) {
            std::string const name = fieldNames[fi] + "_" + std::to_string(Q);
            dataspace_id = H5Screate_simple(dimensions, dims.data(), NULL);
            dataset_id = H5Dcreate(file_id, name.c_str(), H5T_data_type, dataspace_id, H5P_DEFAULT,
                H5P_DEFAULT, H5P_DEFAULT);
            auto const& field = fieldData[fi][Q];
            reverseMultiIndexData<kBox>(std::begin(field), std::end(field), buffer.data());
            H5Dwrite(dataset_id, H5T_data_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buffer.data());
            H5Dclose(dataset_id);
            H5Sclose(dataspace_id);
        }
    }
    H5Fclose(file_id);
    std::string xFilename = filename + ".xmf";
    std::ofstream xmfFile{xFilename};
    if (!xmfFile) {
        throw std::runtime_error("Unable to open XDMF file \"" + xFilename + "\" for writing");
    }
    std::string const precision = (sizeof(T) == sizeof(double)) ? "8" : "4";
    std::string const dataType = (sizeof(T) == sizeof(double)) ? "double" : "float";
    std::string const topology = std::to_string(dimensions) + "DCoRectMesh";
    std::string cDimensions, nDimensions, geometry = "ORIGIN_";
    for (int d = 0; d < dimensions; d++) {
        cDimensions += std::to_string(extent);
        cDimensions += " ";
        nDimensions += std::to_string(extent + 1);
        nDimensions += " ";
        geometry += "D";
        geometry += std::string(1, 'X' + d);
    }
    cDimensions.pop_back();
    nDimensions.pop_back();
    xmfFile << "<?xml version=\"1.0\" ?>" << std::endl;
    xmfFile << "<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>" << std::endl;
    xmfFile << "<Xdmf Version=\"2.0\">" << std::endl;
    xmfFile << " <Domain>" << std::endl;
    xmfFile << "  <Grid Name=\"mesh\" GridType=\"Uniform\">" << std::endl;
    xmfFile << "   <Topology TopologyType=\"" << topology << "\" Dimensions=\"" << nDimensions
            << "\"/>" << std::endl;
    xmfFile << "    <Geometry GeometryType=\"" << geometry << "\">" << std::endl;
    std::string minStr;
    std::string maxStr;
    std::ostringstream spacing;
    spacing << std::setprecision(std::numeric_limits<T>::max_digits10) << h;
    for (int d = 0; d < dimensions; d++) {
        minStr += std::to_string(0) + " ";
        maxStr += spacing.str() + " ";
    }
    minStr.pop_back();
    maxStr.pop_back();
    xmfFile << "     <DataItem Dimensions=\"" + std::to_string(dimensions) + "\" Format=\"XML\">" +
            minStr + "</DataItem>"
            << std::endl;
    xmfFile << "     <DataItem Dimensions=\"" + std::to_string(dimensions) + "\" Format=\"XML\">" +
            maxStr + "</DataItem>"
            << std::endl;
    xmfFile << "    </Geometry>" << std::endl;
    for (int fi = 0; fi < nf; fi++) {
        for (IndexType Q = IndexType::begin(); Q != IndexType::end(); Q++) {
            std::string const name = fieldNames[fi] + "_" + std::to_string(Q);
            xmfFile << "   <Attribute Name=\"" << name
                    << "\" AttributeType=\"Scalar\" Center=\"Cell\">" << std::endl;
            xmfFile << "    <DataItem Dimensions=\"" << cDimensions << "\" NumberType=\""
                    << dataType << "\" Precision=\"" << precision << "\" Format=\"HDF\">"
                    << std::endl;
            xmfFile << "     " << filename << ":/" << name << std::endl;
            xmfFile << "    </DataItem>" << std::endl;
            xmfFile << "   </Attribute>" << std::endl;
        }
    }
    xmfFile << "  </Grid>" << std::endl;
    xmfFile << " </Domain>" << std::endl;
    xmfFile << "</Xdmf>" << std::endl;
}
//
#endif    // WRITE_DG_HDF5_HPP
