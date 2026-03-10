#pragma once

#include "core/config.h"
#include "core/grid.h"
#include "core/state.h"

namespace pmagnet {

void apply_initial_conditions(const SimulationConfig& config, const Grid& grid, State& state);

}  // namespace pmagnet
