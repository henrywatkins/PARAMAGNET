#pragma once

#include <array>
#include <stdexcept>
#include <string_view>

namespace pmagnet {

enum class Variable : int {
    density = 0,
    vx,
    vy,
    vz,
    temperature,
    ex,
    ey,
    ez,
    bx,
    by,
    bz,
    jx,
    jy,
    jz,
    qx,
    qy,
    qz
};

inline constexpr int kVariableCount = 17;

inline constexpr std::array<Variable, kVariableCount> kVariables = {
    Variable::density, Variable::vx, Variable::vy, Variable::vz, Variable::temperature, Variable::ex,
    Variable::ey,      Variable::ez, Variable::bx, Variable::by, Variable::bz,          Variable::jx,
    Variable::jy,      Variable::jz, Variable::qx, Variable::qy, Variable::qz};

inline constexpr std::array<std::string_view, kVariableCount> kVariableNames = {
    "density", "vx", "vy", "vz", "temperature", "ex", "ey", "ez", "bx",
    "by",      "bz", "jx", "jy", "jz", "qx", "qy", "qz"};

inline constexpr int variable_index(Variable variable) {
    return static_cast<int>(variable);
}

inline constexpr std::string_view variable_name(Variable variable) {
    return kVariableNames[static_cast<std::size_t>(variable)];
}

inline constexpr bool is_vector_component(Variable variable) {
    return variable == Variable::vx || variable == Variable::vy || variable == Variable::vz ||
           variable == Variable::ex || variable == Variable::ey || variable == Variable::ez ||
           variable == Variable::bx || variable == Variable::by || variable == Variable::bz ||
           variable == Variable::jx || variable == Variable::jy || variable == Variable::jz ||
           variable == Variable::qx || variable == Variable::qy || variable == Variable::qz;
}

inline Variable variable_from_name(std::string_view name) {
    for (std::size_t i = 0; i < kVariableNames.size(); ++i) {
        if (kVariableNames[i] == name) {
            return kVariables[i];
        }
    }
    throw std::invalid_argument("Unknown variable name");
}

}  // namespace pmagnet
