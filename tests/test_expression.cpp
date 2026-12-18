#include "test_framework.hpp"

#include "newton/expression.hpp"

#include <cmath>
#include <numbers>
#include <string>

using newton::Expression;
using newton::Interval;

TEST(parsing_precedence_and_shorthands) {
    EXPECT_NEAR(Expression::parse("-x^2").eval_real(3.0L), -9.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("(-x)^2").eval_real(3.0L), 9.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("2^3^2").eval_real(0.0L), 512.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("x^-2").eval_real(2.0L), 0.25L, 1e-15L);

    // Implicit multiplication
    EXPECT_NEAR(Expression::parse("2x + 3(x - 1)").eval_real(4.0L), 17.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("(x - 1)(x + 1)").eval_real(3.0L), 8.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("2sin(x)").eval_real(std::numbers::pi_v<long double> / 6.0L), 1.0L, 1e-15L);

    // Function power shorthand
    EXPECT_NEAR(Expression::parse("sin^2(x) + cos^2(x)").eval_real(0.75L), 1.0L, 1e-15L);

    // Equations lhs = rhs
    EXPECT_NEAR(Expression::parse("x^2 = 2").eval_real(3.0L), 7.0L, 1e-15L);
    EXPECT_NEAR(Expression::parse("cos(x) = x").eval_real(0.0L), 1.0L, 1e-15L);

    // 2e vs 2e-5 scientific notation disambiguation
    EXPECT_NEAR(Expression::parse("2e").eval_real(0.0L), 2.0L * std::numbers::e_v<long double>, 1e-15L);
    EXPECT_NEAR(Expression::parse("2e-5").eval_real(0.0L), 2e-5L, 1e-20L);
    EXPECT_NEAR(Expression::parse("pi").eval_real(0.0L), std::numbers::pi_v<long double>, 1e-15L);
}

TEST(syntax_error_reporting) {
    EXPECT_THROWS(Expression::parse(""), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("   "), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("2 + * 3"), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("sin()"), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("unknown(x)"), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("(x + 1"), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("x = 1 = 2"), newton::SyntaxError);
    EXPECT_THROWS(Expression::parse("2..3"), newton::SyntaxError);

    try {
        (void)Expression::parse("x + @");
        EXPECT_TRUE(false);
    } catch (const newton::SyntaxError& err) {
        EXPECT_EQ(err.position, static_cast<std::size_t>(4));
    }
}

TEST(symbolic_differentiation_and_finite_differences) {
    struct Case {
        const char* expr;
        long double x;
    };

    const Case cases[] = {
        {"x^3 - 2*x - 5", 1.7L},
        {"sin^2(x) + 0.5*sin(x) - 0.5", 0.4L},
        {"cos(x) - x", 0.8L},
        {"tan(x) + atan(x)", 0.3L},
        {"asin(x) - acos(x)", 0.25L},
        {"sinh(x) + cosh(x) + tanh(x)", 0.6L},
        {"exp(x^2) / (x + 2)", 0.5L},
        {"ln(x) + log10(x)", 2.5L},
        {"sqrt(x^2 + 1) + cbrt(x - 3)", 1.5L},
        {"2^x + x^x", 1.8L}
    };

    const long double h = 1e-6L;
    for (const auto& c : cases) {
        Expression f = Expression::parse(c.expr);
        Expression df = f.derivative();
        long double analytic = df.eval_real(c.x);
        long double fd = (f.eval_real(c.x + h) - f.eval_real(c.x - h)) / (2.0L * h);
        EXPECT_NEAR(analytic, fd, 1e-7L);
    }

    // Verify clean algebraic simplification
    EXPECT_EQ(Expression::parse("x^2 - 2").derivative().to_string(), std::string("2 * x"));
    EXPECT_EQ(Expression::parse("cos(x) - x").derivative().to_string(), std::string("-sin(x) - 1"));
}

TEST(interval_enclosure_soundness) {
    struct BoxCase {
        const char* expr;
        long double a;
        long double b;
    };

    const BoxCase cases[] = {
        {"(x^3 - 2*x - 5) / (cos(x) + 2)", -1.5L, 2.5L},
        {"exp(sin(x)) * sqrt(x + 3) - ln(x + 2)", -0.5L, 1.5L},
        {"sin^2(x) + 0.5*sin(x) - 0.5", -0.5L, 1.2L},
        {"cbrt(x) + tanh(x) - atan(x)", -2.0L, 2.0L}
    };

    for (const auto& c : cases) {
        Expression f = Expression::parse(c.expr);
        Interval box(c.a, c.b);
        Interval iv_val = f.eval_interval(box);

        constexpr int kSamples = 50;
        for (int i = 0; i <= kSamples; ++i) {
            long double pt = c.a + (c.b - c.a) * (static_cast<long double>(i) / kSamples);
            long double real_val = f.eval_real(pt);
            EXPECT_TRUE(iv_val.contains(real_val));
        }
    }
}
