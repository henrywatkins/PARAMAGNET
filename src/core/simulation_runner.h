#pragma once

#include "core/config.h"

namespace pmagnet {

class SimulationRunner {
  public:
    explicit SimulationRunner(SimulationConfig config);

    int run() const;

  private:
    SimulationConfig config_;
};

}  // namespace pmagnet
