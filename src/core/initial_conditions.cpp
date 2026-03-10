#include "core/initial_conditions.h"

#include "core/variables.h"

#include <cmath>

namespace pmagnet {

void apply_initial_conditions(const SimulationConfig& config, const Grid& grid, State& state) {
    for (std::size_t k = 0; k < grid.nz(); ++k) {
        for (std::size_t j = 0; j < grid.ny(); ++j) {
            for (std::size_t i = 0; i < grid.nx(); ++i) {
                state.at(Variable::density, i, j, k) = config.initial.density;
                state.at(Variable::temperature, i, j, k) = config.initial.temperature;
                state.at(Variable::vx, i, j, k) = config.initial.vx;
                state.at(Variable::vy, i, j, k) = config.initial.vy;
                state.at(Variable::vz, i, j, k) = config.initial.vz;
                state.at(Variable::bx, i, j, k) = config.initial.bx;
                state.at(Variable::by, i, j, k) = config.initial.by;
                state.at(Variable::bz, i, j, k) = config.initial.bz;
            }
        }
    }

    const double center = 0.5 * grid.x_coordinates().back();
    const double waist = config.laser.waist;

    for (std::size_t j = 1; j + 1 < grid.ny(); ++j) {
        for (std::size_t i = 1; i + 1 < grid.nx(); ++i) {
            const double offset = grid.x_coordinates()[i] - center;
            const double amplitude = std::exp(-0.5 * (offset * offset) / (waist * waist));
            state.laser(i, j, 1) = {amplitude, 0.0};
        }
    }
}

}  // namespace pmagnet
