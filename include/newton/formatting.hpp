#pragma once

#include "newton/solver.hpp"

#include <string>
#include <string_view>

namespace newton {

/// Strictly parses an integer in C locale, throwing ParseError on invalid/trailing input.
int parse_strict_int(std::string_view text);

/// Strictly parses a finite decimal floating-point number in C locale, throwing ParseError/OverflowError.
long double parse_strict_long_double(std::string_view text);

/// Formats a `long double` cleanly in scientific notation using the classic C locale.
std::string format_real(long double value, int precision = 18);

std::string_view mode_to_string(SolverMode mode) noexcept;
std::string_view status_to_string(SolverStatus status) noexcept;

std::string format_result_text(
    const SolverResult& result,
    std::string_view expr_str,
    std::string_view deriv_str,
    bool include_history = false);

std::string format_result_csv(const SolverResult& result);

std::string format_result_json(
    const SolverResult& result,
    std::string_view expr_str,
    std::string_view deriv_str);

}  // namespace newton
