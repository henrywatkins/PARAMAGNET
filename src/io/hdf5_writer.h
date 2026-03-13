#pragma once

#include "core/config.h"
#include "core/grid.h"
#include "core/state.h"
#include "solver/newton_solver.h"

#include <H5Cpp.h>

#include <filesystem>
#include <memory>
#include <string>

namespace pmagnet::io {

class Hdf5RunWriter {
  public:
    Hdf5RunWriter(const std::filesystem::path& path, const SimulationConfig& config, const Grid& grid);

    void write_timestep(std::size_t step, double time_value, const State& state, const solver::SolveResult& result);

    [[nodiscard]] static std::string default_schema_description();

  private:
    void write_string_dataset(const std::string& path, const std::string& value);
    void write_vector_dataset(const std::string& path, const std::vector<double>& values);
    void create_scalar_dataset(const std::string& path);
    void create_vector_dataset(const std::string& path);
    void create_time_series_dataset(const std::string& path);
    void append_scalar_dataset(const std::string& path, std::size_t step, const std::vector<double>& values);
    void append_vector_dataset(const std::string& path, std::size_t step, const std::vector<double>& values);
    void append_scalar_time_dataset(const std::string& path, std::size_t step, double value);

    H5::H5File file_;
    Grid grid_;
    std::size_t records_written_ = 0;
};

}  // namespace pmagnet::io
