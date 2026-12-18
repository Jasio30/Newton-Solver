#pragma once

#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace newton {

/// Base exception class for interval arithmetic errors.
class IntervalError : public std::runtime_error {
public:
    explicit IntervalError(const std::string& message)
        : std::runtime_error(message) {}
};

/// Thrown when dividing by an interval containing zero or raising it to a negative power.
class DivisionByZeroError : public IntervalError {
public:
    explicit DivisionByZeroError(const std::string& message)
        : IntervalError(message) {}
};

/// Thrown when an operation is evaluated outside its mathematical domain.
class DomainError : public IntervalError {
public:
    explicit DomainError(const std::string& message)
        : IntervalError(message) {}
};

/// Thrown when an arithmetic operation overflows representable finite bounds.
class OverflowError : public IntervalError {
public:
    explicit OverflowError(const std::string& message)
        : IntervalError(message) {}
};

/// Thrown when a numeric string cannot be parsed cleanly.
class ParseError : public IntervalError {
public:
    explicit ParseError(const std::string& message)
        : IntervalError(message) {}
};

/**
 * Closed real interval [lo, hi] backed by outward-rounded MPFR computations
 * converted to extended-precision `long double` bounds.
 *
 * Invariant: `lo_`, `hi_` are finite, normalized (+0.0 instead of -0.0), and `lo_ <= hi_`.
 */
class Interval {
public:
    explicit Interval(long double point = 0.0L);
    Interval(long double lo, long double hi);

    /// Parses a decimal number into the tightest enclosing interval [lo, hi].
    static Interval from_string(std::string_view text);

    /// Parses separate lower and upper decimal strings and outward-rounds both endpoints.
    static Interval from_endpoint_strings(std::string_view lo_text, std::string_view hi_text);

    /// Returns a tight interval enclosure of pi.
    static Interval pi();

    /// Returns a tight interval enclosure of Euler's number e.
    static Interval e();

    /// Returns the intersection of two intervals, or std::nullopt if disjoint.
    static std::optional<Interval> intersect(const Interval& a, const Interval& b);

    /// Returns the convex hull [min(a.lo, b.lo), max(a.hi, b.hi)].
    static Interval hull(const Interval& a, const Interval& b);

    [[nodiscard]] long double lo() const noexcept { return lo_; }
    [[nodiscard]] long double hi() const noexcept { return hi_; }

    [[nodiscard]] bool contains(long double value) const noexcept;
    [[nodiscard]] bool contains_zero() const noexcept;
    [[nodiscard]] bool is_subset_of(const Interval& other) const noexcept;
    [[nodiscard]] bool is_strict_subset_of(const Interval& other) const noexcept;

    [[nodiscard]] long double midpoint() const noexcept;
    [[nodiscard]] long double width() const;
    [[nodiscard]] long double radius() const;
    [[nodiscard]] long double mig() const noexcept;
    [[nodiscard]] long double mag() const noexcept;

    /// Formats endpoints with outward rounding (lo rounded down, hi rounded up).
    [[nodiscard]] std::pair<std::string, std::string> to_strings(int sig_digits = 18) const;

    [[nodiscard]] Interval operator+() const noexcept;
    [[nodiscard]] Interval operator-() const noexcept;

    [[nodiscard]] Interval operator+(const Interval& rhs) const;
    [[nodiscard]] Interval operator-(const Interval& rhs) const;
    [[nodiscard]] Interval operator*(const Interval& rhs) const;
    [[nodiscard]] Interval operator/(const Interval& rhs) const;

    [[nodiscard]] bool operator==(const Interval& rhs) const noexcept;
    [[nodiscard]] bool operator!=(const Interval& rhs) const noexcept;

private:
    long double lo_;
    long double hi_;
};

[[nodiscard]] Interval abs(const Interval& x);
[[nodiscard]] Interval sqr(const Interval& x);
[[nodiscard]] Interval ipow(const Interval& x, int exponent);
[[nodiscard]] Interval pow(const Interval& base, const Interval& exponent);
[[nodiscard]] Interval sqrt(const Interval& x);
[[nodiscard]] Interval cbrt(const Interval& x);
[[nodiscard]] Interval exp(const Interval& x);
[[nodiscard]] Interval ln(const Interval& x);
[[nodiscard]] Interval log10(const Interval& x);
[[nodiscard]] Interval sinh(const Interval& x);
[[nodiscard]] Interval cosh(const Interval& x);
[[nodiscard]] Interval tanh(const Interval& x);
[[nodiscard]] Interval asin(const Interval& x);
[[nodiscard]] Interval acos(const Interval& x);
[[nodiscard]] Interval atan(const Interval& x);
[[nodiscard]] Interval sin(const Interval& x);
[[nodiscard]] Interval cos(const Interval& x);
[[nodiscard]] Interval tan(const Interval& x);
[[nodiscard]] Interval sgn(const Interval& x);

}  // namespace newton
