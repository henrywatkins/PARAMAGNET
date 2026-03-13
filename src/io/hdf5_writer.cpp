#include "io/hdf5_writer.h"

#include "core/variables.h"

#include <array>
#include <stdexcept>

namespace pmagnet::io {

namespace {

void ensure_groups(H5::H5File& file) {
    file.createGroup("/metadata");
    file.createGroup("/config");
    file.createGroup("/mesh");
    file.createGroup("/time");
    file.createGroup("/fields");
    file.createGroup("/derived");
    file.createGroup("/provenance");
}

H5::DataSet open_dataset(H5::H5File& file, const std::string& path) {
    return file.openDataSet(path);
}

}  // namespace

Hdf5RunWriter::Hdf5RunWriter(const std::filesystem::path& path,
                             const SimulationConfig& config,
                             const Grid& grid)
    : file_(path.string(), H5F_ACC_TRUNC), grid_(grid) {
    ensure_groups(file_);
    write_string_dataset("/config/input", serialize_config(config));
    write_string_dataset("/metadata/schema", default_schema_description());
    write_vector_dataset("/mesh/x", grid.x_coordinates());
    write_vector_dataset("/mesh/y", grid.y_coordinates());
    write_vector_dataset("/mesh/z", grid.z_coordinates());

    create_time_series_dataset("/time/steps");
    create_time_series_dataset("/time/values");
    create_time_series_dataset("/derived/nonlinear_iterations");
    create_time_series_dataset("/derived/residual_norm");

    create_scalar_dataset("/fields/density");
    create_scalar_dataset("/fields/temperature");
    create_vector_dataset("/fields/velocity");
    create_vector_dataset("/fields/electric_field");
    create_vector_dataset("/fields/magnetic_field");
    create_vector_dataset("/fields/current");
    create_vector_dataset("/fields/heat_flow");
    create_scalar_dataset("/fields/laser_intensity");
}

void Hdf5RunWriter::write_timestep(std::size_t step,
                                   double time_value,
                                   const State& state,
                                   const solver::SolveResult& result) {
    const std::size_t record = records_written_;

    append_scalar_time_dataset("/time/steps", record, static_cast<double>(step));
    append_scalar_time_dataset("/time/values", record, time_value);
    append_scalar_time_dataset("/derived/nonlinear_iterations",
                               record,
                               static_cast<double>(result.nonlinear_iterations));
    append_scalar_time_dataset("/derived/residual_norm", record, result.residual_norm);

    append_scalar_dataset("/fields/density", record, state.scalar_field(Variable::density));
    append_scalar_dataset("/fields/temperature", record, state.scalar_field(Variable::temperature));
    append_vector_dataset("/fields/velocity",
                          record,
                          state.vector_field(Variable::vx, Variable::vy, Variable::vz));
    append_vector_dataset("/fields/electric_field",
                          record,
                          state.vector_field(Variable::ex, Variable::ey, Variable::ez));
    append_vector_dataset("/fields/magnetic_field",
                          record,
                          state.vector_field(Variable::bx, Variable::by, Variable::bz));
    append_vector_dataset("/fields/current",
                          record,
                          state.vector_field(Variable::jx, Variable::jy, Variable::jz));
    append_vector_dataset("/fields/heat_flow",
                          record,
                          state.vector_field(Variable::qx, Variable::qy, Variable::qz));
    append_scalar_dataset("/fields/laser_intensity", record, state.laser_intensity());

    ++records_written_;
}

std::string Hdf5RunWriter::default_schema_description() {
    return "Scientific simulation output schema: /mesh, /time, /fields, /derived, /config, /metadata, /provenance";
}

void Hdf5RunWriter::write_string_dataset(const std::string& path, const std::string& value) {
    const H5::StrType string_type(H5::PredType::C_S1, value.size());
    const H5::DataSpace dataspace(H5S_SCALAR);
    H5::DataSet dataset = file_.createDataSet(path, string_type, dataspace);
    dataset.write(value.c_str(), string_type);
}

void Hdf5RunWriter::write_vector_dataset(const std::string& path, const std::vector<double>& values) {
    const hsize_t dims[1] = {values.size()};
    const H5::DataSpace dataspace(1, dims);
    H5::DataSet dataset = file_.createDataSet(path, H5::PredType::NATIVE_DOUBLE, dataspace);
    dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE);
}

void Hdf5RunWriter::create_scalar_dataset(const std::string& path) {
    const hsize_t dims[4] = {0, grid_.nz(), grid_.ny(), grid_.nx()};
    const hsize_t max_dims[4] = {H5S_UNLIMITED, grid_.nz(), grid_.ny(), grid_.nx()};
    const H5::DataSpace dataspace(4, dims, max_dims);
    H5::DSetCreatPropList properties;
    const hsize_t chunks[4] = {1, grid_.nz(), grid_.ny(), grid_.nx()};
    properties.setChunk(4, chunks);
    properties.setDeflate(4);
    file_.createDataSet(path, H5::PredType::NATIVE_DOUBLE, dataspace, properties);
}

void Hdf5RunWriter::create_vector_dataset(const std::string& path) {
    const hsize_t dims[5] = {0, grid_.nz(), grid_.ny(), grid_.nx(), 3};
    const hsize_t max_dims[5] = {H5S_UNLIMITED, grid_.nz(), grid_.ny(), grid_.nx(), 3};
    const H5::DataSpace dataspace(5, dims, max_dims);
    H5::DSetCreatPropList properties;
    const hsize_t chunks[5] = {1, grid_.nz(), grid_.ny(), grid_.nx(), 3};
    properties.setChunk(5, chunks);
    properties.setDeflate(4);
    file_.createDataSet(path, H5::PredType::NATIVE_DOUBLE, dataspace, properties);
}

void Hdf5RunWriter::create_time_series_dataset(const std::string& path) {
    const hsize_t dims[1] = {0};
    const hsize_t max_dims[1] = {H5S_UNLIMITED};
    const H5::DataSpace dataspace(1, dims, max_dims);
    H5::DSetCreatPropList properties;
    const hsize_t chunks[1] = {64};
    properties.setChunk(1, chunks);
    file_.createDataSet(path, H5::PredType::NATIVE_DOUBLE, dataspace, properties);
}

void Hdf5RunWriter::append_scalar_dataset(const std::string& path,
                                          std::size_t step,
                                          const std::vector<double>& values) {
    H5::DataSet dataset = open_dataset(file_, path);
    const hsize_t size[4] = {step + 1, grid_.nz(), grid_.ny(), grid_.nx()};
    dataset.extend(size);

    H5::DataSpace file_space = dataset.getSpace();
    const hsize_t offset[4] = {step, 0, 0, 0};
    const hsize_t count[4] = {1, grid_.nz(), grid_.ny(), grid_.nx()};
    file_space.selectHyperslab(H5S_SELECT_SET, count, offset);
    const H5::DataSpace memory_space(4, count);
    dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE, memory_space, file_space);
}

void Hdf5RunWriter::append_vector_dataset(const std::string& path,
                                          std::size_t step,
                                          const std::vector<double>& values) {
    H5::DataSet dataset = open_dataset(file_, path);
    const hsize_t size[5] = {step + 1, grid_.nz(), grid_.ny(), grid_.nx(), 3};
    dataset.extend(size);

    H5::DataSpace file_space = dataset.getSpace();
    const hsize_t offset[5] = {step, 0, 0, 0, 0};
    const hsize_t count[5] = {1, grid_.nz(), grid_.ny(), grid_.nx(), 3};
    file_space.selectHyperslab(H5S_SELECT_SET, count, offset);
    const H5::DataSpace memory_space(5, count);
    dataset.write(values.data(), H5::PredType::NATIVE_DOUBLE, memory_space, file_space);
}

void Hdf5RunWriter::append_scalar_time_dataset(const std::string& path, std::size_t step, double value) {
    H5::DataSet dataset = open_dataset(file_, path);
    const hsize_t size[1] = {step + 1};
    dataset.extend(size);
    H5::DataSpace file_space = dataset.getSpace();
    const hsize_t offset[1] = {step};
    const hsize_t count[1] = {1};
    file_space.selectHyperslab(H5S_SELECT_SET, count, offset);
    const H5::DataSpace memory_space(1, count);
    dataset.write(&value, H5::PredType::NATIVE_DOUBLE, memory_space, file_space);
}

}  // namespace pmagnet::io
