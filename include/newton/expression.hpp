#pragma once

#include "newton/interval.hpp"

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>

namespace newton {

/// Thrown when an expression cannot be lexed or parsed, with 0-based byte offset.
struct SyntaxError : public std::runtime_error {
    std::size_t position;

    SyntaxError(const std::string& message, std::size_t pos)
        : std::runtime_error(message), position(pos) {}
};

/**
 * Immutable symbolic mathematical expression over a single variable `x`.
 * Supports parsing, pretty-printing, symbolic differentiation with algebraic
 * simplification, real floating-point evaluation, and outward-rounded interval evaluation.
 */
class Expression {
public:
    struct Node;

    Expression() = default;

    /// Parses an expression or equation (`lhs = rhs`, rewritten as `lhs - rhs`).
    static Expression parse(std::string_view input);

    [[nodiscard]] bool is_valid() const noexcept { return static_cast<bool>(root_); }
    [[nodiscard]] explicit operator bool() const noexcept { return is_valid(); }

    /// Computes the simplified symbolic derivative d/dx of this expression.
    [[nodiscard]] Expression derivative() const;

    /// Formats the expression with minimal unambiguous parentheses.
    [[nodiscard]] std::string to_string() const;

    /// Evaluates the expression in `long double` precision at `x`.
    [[nodiscard]] long double eval_real(long double x) const;

    /// Evaluates an outward-rounded interval enclosure of this expression over `x`.
    [[nodiscard]] Interval eval_interval(const Interval& x) const;

    [[nodiscard]] bool is_constant() const noexcept;
    [[nodiscard]] bool depends_on_x() const noexcept;

private:
    explicit Expression(std::shared_ptr<const Node> root) noexcept
        : root_(std::move(root)) {}

    std::shared_ptr<const Node> root_;
};

}  // namespace newton
