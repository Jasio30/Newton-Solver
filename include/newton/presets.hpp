#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace newton {

struct EquationPreset {
    std::string id;
    std::string display_name;
    std::string expression;
    std::string default_x0;
    std::string default_a;
    std::string default_b;
    std::string description;
};

/// Returns all built-in benchmark equations.
const std::vector<EquationPreset>& builtin_presets();

/// Looks up a preset by its string id or 0-based index string (e.g. "0" or "sqrt2").
std::optional<EquationPreset> find_preset(std::string_view key);

}  // namespace newton
