#include "newton/presets.hpp"

#include <cctype>

namespace newton {

const std::vector<EquationPreset>& builtin_presets() {
    static const std::vector<EquationPreset> kPresets = {
        {
            "sqrt2",
            "x^2 - 2 = 0",
            "x^2 - 2",
            "1.0",
            "1.0",
            "2.0",
            "Square root of 2"
        },
        {
            "trig_quad",
            "sin(x)^2 + 0.5*sin(x) - 0.5 = 0",
            "sin(x)^2 + 0.5*sin(x) - 0.5",
            "0.5",
            "0.0",
            "1.0",
            "Trigonometric quadratic in sin(x) with root pi/6"
        },
        {
            "cubic",
            "x^3 - 2*x - 5 = 0",
            "x^3 - 2*x - 5",
            "2.0",
            "2.0",
            "3.0",
            "Wallis classic cubic equation"
        },
        {
            "exp_linear",
            "exp(x) - 3*x = 0",
            "exp(x) - 3*x",
            "0.5",
            "0.0",
            "1.0",
            "Exponential-linear intersection"
        },
        {
            "quintic",
            "x^5 - x - 1 = 0",
            "x^5 - x - 1",
            "1.0",
            "1.0",
            "2.0",
            "Bring radical quintic unsolvable by elementary radicals"
        },
        {
            "dottie",
            "cos(x) - x = 0",
            "cos(x) - x",
            "0.7",
            "0.0",
            "1.0",
            "Dottie number fixed point of cos(x)"
        },
        {
            "log_linear",
            "ln(x) + x - 2 = 0",
            "ln(x) + x - 2",
            "1.5",
            "1.0",
            "2.0",
            "Logarithmic-linear equation on positive domain"
        }
    };
    return kPresets;
}

std::optional<EquationPreset> find_preset(std::string_view key) {
    const auto& presets = builtin_presets();
    if (key.empty()) {
        return std::nullopt;
    }

    bool all_digits = true;
    for (unsigned char ch : key) {
        if (!std::isdigit(ch)) {
            all_digits = false;
            break;
        }
    }
    if (all_digits) {
        std::size_t idx = 0;
        for (unsigned char ch : key) {
            idx = idx * 10 + static_cast<std::size_t>(ch - '0');
            if (idx >= presets.size()) {
                return std::nullopt;
            }
        }
        return presets[idx];
    }

    for (const auto& preset : presets) {
        if (preset.id == key) {
            return preset;
        }
    }
    return std::nullopt;
}

}  // namespace newton
