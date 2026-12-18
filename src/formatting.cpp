#include "newton/formatting.hpp"

#include <mpfr.h>

#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <locale>
#include <sstream>
#include <string>

namespace newton {

namespace {

std::string_view trim_ascii(std::string_view sv) noexcept {
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
        sv.remove_suffix(1);
    }
    return sv;
}

bool is_valid_decimal_literal(std::string_view s) noexcept {
    if (s.empty()) {
        return false;
    }
    std::size_t i = 0;
    if (s[i] == '+' || s[i] == '-') {
        ++i;
    }
    if (i >= s.size()) {
        return false;
    }
    std::size_t int_digits = 0;
    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
        ++int_digits;
        ++i;
    }
    std::size_t frac_digits = 0;
    if (i < s.size() && s[i] == '.') {
        ++i;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
            ++frac_digits;
            ++i;
        }
    }
    if (int_digits == 0 && frac_digits == 0) {
        return false;
    }
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
        ++i;
        if (i < s.size() && (s[i] == '+' || s[i] == '-')) {
            ++i;
        }
        std::size_t exp_digits = 0;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
            ++exp_digits;
            ++i;
        }
        if (exp_digits == 0) {
            return false;
        }
    }
    return i == s.size();
}

std::string json_escape(std::string_view s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char ch : s) {
        switch (ch) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (ch < 0x20) {
                    char buf[7];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", ch);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(ch));
                }
                break;
        }
    }
    return out;
}

}  // namespace

int parse_strict_int(std::string_view text) {
    std::string_view trimmed = trim_ascii(text);
    if (trimmed.empty()) {
        throw ParseError("Expected integer value, got empty string");
    }
    if (trimmed.front() == '+') {
        trimmed.remove_prefix(1);
        if (trimmed.empty() || trimmed.front() == '-') {
            throw ParseError("Invalid integer: '" + std::string(text) + "'");
        }
    }
    int value = 0;
    const char* begin = trimmed.data();
    const char* end = begin + trimmed.size();
    auto [ptr, ec] = std::from_chars(begin, end, value);
    if (ec == std::errc::result_out_of_range) {
        throw OverflowError("Integer out of range: '" + std::string(text) + "'");
    }
    if (ec != std::errc() || ptr != end) {
        throw ParseError("Invalid integer: '" + std::string(text) + "'");
    }
    return value;
}

long double parse_strict_long_double(std::string_view text) {
    std::string_view trimmed = trim_ascii(text);
    if (!is_valid_decimal_literal(trimmed)) {
        throw ParseError("Invalid decimal floating-point number: '" + std::string(text) + "'");
    }
    std::string owned(trimmed);
    mpfr_t val;
    mpfr_init2(val, 256);
    char* endptr = nullptr;
    mpfr_strtofr(val, owned.c_str(), &endptr, 10, MPFR_RNDN);
    long double res = mpfr_get_ld(val, MPFR_RNDN);
    mpfr_clear(val);
    if (endptr != owned.c_str() + owned.size()) {
        throw ParseError("Trailing characters in numeric value: '" + std::string(text) + "'");
    }
    if (!std::isfinite(res)) {
        throw OverflowError("Floating-point value overflows long double: '" + std::string(text) + "'");
    }
    return (res == 0.0L) ? 0.0L : res;
}

std::string format_real(long double value, int precision) {
    if (!std::isfinite(value)) {
        return std::isnan(value) ? "NaN" : (value < 0 ? "-Inf" : "Inf");
    }
    long double normalized = (value == 0.0L) ? 0.0L : value;
    std::ostringstream oss;
    oss.imbue(std::locale::classic());
    oss << std::scientific << std::uppercase << std::setprecision(precision) << normalized;
    return oss.str();
}

std::string_view mode_to_string(SolverMode mode) noexcept {
    switch (mode) {
        case SolverMode::FloatingPoint: return "Floating-Point";
        case SolverMode::IntervalPoint: return "Interval Arithmetic (Point)";
        case SolverMode::IntervalNewton: return "Interval Newton (Interval)";
    }
    return "Unknown";
}

std::string_view status_to_string(SolverStatus status) noexcept {
    switch (status) {
        case SolverStatus::Success: return "Success";
        case SolverStatus::InvalidParameters: return "InvalidParameters";
        case SolverStatus::ZeroDerivative: return "ZeroDerivative";
        case SolverStatus::MaxIterationsReached: return "MaxIterationsReached";
        case SolverStatus::NoRootInInterval: return "NoRootInInterval";
        case SolverStatus::DomainError: return "DomainError";
    }
    return "Unknown";
}

std::string format_result_text(
    const SolverResult& result,
    std::string_view expr_str,
    std::string_view deriv_str,
    bool include_history) {
    std::ostringstream oss;
    oss.imbue(std::locale::classic());

    oss << "Equation f(x):   " << expr_str << "\n";
    oss << "Derivative f'(x): " << deriv_str << "\n";
    oss << "Mode:            " << mode_to_string(result.mode) << "\n";
    oss << "Status:          " << status_to_string(result.status)
        << " (" << static_cast<int>(result.status) << ") - " << result.status_message << "\n";
    oss << "Iterations:      " << result.iterations << "\n";

    if (result.mode == SolverMode::FloatingPoint) {
        if (result.status != SolverStatus::InvalidParameters) {
            oss << "x:               " << format_real(result.root_real, 18) << "\n";
            oss << "f(x):            " << format_real(result.f_real, 18) << "\n";
        }
    } else {
        auto [rx_lo, rx_hi] = result.root_interval.to_strings(18);
        auto [rf_lo, rf_hi] = result.f_interval.to_strings(18);
        oss << "X:               [" << rx_lo << ", " << rx_hi << "]\n";
        oss << "Width(X):        " << format_real(result.root_interval.width(), 12) << "\n";
        oss << "Midpoint(X):     " << format_real(result.root_interval.midpoint(), 18) << "\n";
        oss << "f(X):            [" << rf_lo << ", " << rf_hi << "]\n";
        oss << "Width(f(X)):     " << format_real(result.f_interval.width(), 12) << "\n";
        if (result.mode == SolverMode::IntervalNewton) {
            oss << "Root Proven:     " << (result.root_existence_proven ? "Yes (unique in interval)" : "No") << "\n";
            oss << "Precision Limit: " << (result.precision_limit_reached ? "Yes" : "No") << "\n";
        }
    }

    if (include_history && !result.history.empty()) {
        oss << "\nIteration History:\n";
        if (result.mode == SolverMode::FloatingPoint) {
            oss << std::left << std::setw(6) << "Step"
                << std::setw(28) << "x"
                << std::setw(28) << "f(x)"
                << std::setw(28) << "f'(x)"
                << "Step Size\n";
            for (const auto& r : result.history) {
                oss << std::left << std::setw(6) << r.step
                    << std::setw(28) << format_real(r.x, 16)
                    << std::setw(28) << format_real(r.fx, 16)
                    << std::setw(28) << format_real(r.dfx, 16)
                    << format_real(r.step_size, 10) << "\n";
            }
        } else {
            oss << std::left << std::setw(6) << "Step"
                << std::setw(28) << "X.lo"
                << std::setw(28) << "X.hi"
                << std::setw(18) << "Width"
                << std::setw(18) << "|dMid|"
                << "N(X) <= X\n";
            for (const auto& r : result.history) {
                auto [lo_s, hi_s] = r.x_iv.to_strings(16);
                oss << std::left << std::setw(6) << r.step
                    << std::setw(28) << lo_s
                    << std::setw(28) << hi_s
                    << std::setw(18) << format_real(r.width, 8)
                    << std::setw(18) << format_real(r.midpoint_step, 8)
                    << (r.subset_proven ? "yes" : "no") << "\n";
            }
        }
    }

    return oss.str();
}

std::string format_result_csv(const SolverResult& result) {
    std::ostringstream oss;
    oss.imbue(std::locale::classic());

    if (result.mode == SolverMode::FloatingPoint) {
        oss << "step,x,fx,dfx,step_size\n";
        for (const auto& r : result.history) {
            oss << r.step << ","
                << format_real(r.x, 18) << ","
                << format_real(r.fx, 18) << ","
                << format_real(r.dfx, 18) << ","
                << format_real(r.step_size, 12) << "\n";
        }
    } else {
        oss << "step,x_lo,x_hi,fx_lo,fx_hi,dfx_lo,dfx_hi,width,midpoint_step,subset_proven\n";
        for (const auto& r : result.history) {
            auto [xlo, xhi] = r.x_iv.to_strings(18);
            auto [flo, fhi] = r.fx_iv.to_strings(18);
            auto [dlo, dhi] = r.dfx_iv.to_strings(18);
            oss << r.step << ","
                << xlo << "," << xhi << ","
                << flo << "," << fhi << ","
                << dlo << "," << dhi << ","
                << format_real(r.width, 12) << ","
                << format_real(r.midpoint_step, 12) << ","
                << (r.subset_proven ? "true" : "false") << "\n";
        }
    }

    return oss.str();
}

std::string format_result_json(
    const SolverResult& result,
    std::string_view expr_str,
    std::string_view deriv_str) {
    std::ostringstream oss;
    oss.imbue(std::locale::classic());

    oss << "{\n";
    oss << "  \"expression\": \"" << json_escape(expr_str) << "\",\n";
    oss << "  \"derivative\": \"" << json_escape(deriv_str) << "\",\n";
    oss << "  \"mode\": \"" << json_escape(mode_to_string(result.mode)) << "\",\n";
    oss << "  \"status\": \"" << json_escape(status_to_string(result.status)) << "\",\n";
    oss << "  \"status_code\": " << static_cast<int>(result.status) << ",\n";
    oss << "  \"status_message\": \"" << json_escape(result.status_message) << "\",\n";
    oss << "  \"iterations\": " << result.iterations << ",\n";
    oss << "  \"root_existence_proven\": " << (result.root_existence_proven ? "true" : "false") << ",\n";
    oss << "  \"precision_limit_reached\": " << (result.precision_limit_reached ? "true" : "false") << ",\n";

    if (result.mode == SolverMode::FloatingPoint) {
        oss << "  \"root_real\": \"" << format_real(result.root_real, 18) << "\",\n";
        oss << "  \"f_real\": \"" << format_real(result.f_real, 18) << "\",\n";
    } else {
        auto [rx_lo, rx_hi] = result.root_interval.to_strings(18);
        auto [rf_lo, rf_hi] = result.f_interval.to_strings(18);
        oss << "  \"root_interval\": [\"" << rx_lo << "\", \"" << rx_hi << "\"],\n";
        oss << "  \"root_width\": \"" << format_real(result.root_interval.width(), 12) << "\",\n";
        oss << "  \"root_midpoint\": \"" << format_real(result.root_interval.midpoint(), 18) << "\",\n";
        oss << "  \"f_interval\": [\"" << rf_lo << "\", \"" << rf_hi << "\"],\n";
    }

    oss << "  \"history\": [\n";
    for (std::size_t i = 0; i < result.history.size(); ++i) {
        const auto& r = result.history[i];
        oss << "    {";
        if (result.mode == SolverMode::FloatingPoint) {
            oss << "\"step\": " << r.step
                << ", \"x\": \"" << format_real(r.x, 18) << "\""
                << ", \"fx\": \"" << format_real(r.fx, 18) << "\""
                << ", \"dfx\": \"" << format_real(r.dfx, 18) << "\""
                << ", \"step_size\": \"" << format_real(r.step_size, 12) << "\"";
        } else {
            auto [xlo, xhi] = r.x_iv.to_strings(18);
            auto [flo, fhi] = r.fx_iv.to_strings(18);
            oss << "\"step\": " << r.step
                << ", \"x_lo\": \"" << xlo << "\""
                << ", \"x_hi\": \"" << xhi << "\""
                << ", \"fx_lo\": \"" << flo << "\""
                << ", \"fx_hi\": \"" << fhi << "\""
                << ", \"width\": \"" << format_real(r.width, 12) << "\""
                << ", \"midpoint_step\": \"" << format_real(r.midpoint_step, 12) << "\""
                << ", \"subset_proven\": " << (r.subset_proven ? "true" : "false");
        }
        oss << "}";
        if (i + 1 < result.history.size()) {
            oss << ",";
        }
        oss << "\n";
    }
    oss << "  ]\n";
    oss << "}\n";

    return oss.str();
}

}  // namespace newton
