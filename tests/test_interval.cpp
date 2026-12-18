#include "test_framework.hpp"

#include "newton/interval.hpp"

#include <cmath>
#include <numbers>

using newton::Interval;

TEST(from_string_outward_rounding) {
    Interval tenth = Interval::from_string("0.1");
    EXPECT_TRUE(tenth.lo() < tenth.hi());
    EXPECT_TRUE((tenth * Interval(10.0L)).contains(1.0L));

    Interval neg_tenth = Interval::from_string("-0.1");
    EXPECT_TRUE(neg_tenth.lo() < neg_tenth.hi());
    EXPECT_TRUE((neg_tenth + tenth).contains_zero());

    Interval exact_int = Interval::from_string("  -42  ");
    EXPECT_EQ(exact_int.lo(), -42.0L);
    EXPECT_EQ(exact_int.hi(), -42.0L);

    EXPECT_THROWS(Interval::from_string(""), newton::ParseError);
    EXPECT_THROWS(Interval::from_string("abc"), newton::ParseError);
    EXPECT_THROWS(Interval::from_string("1.5xyz"), newton::ParseError);
    EXPECT_THROWS(Interval::from_string("nan"), newton::ParseError);
    EXPECT_THROWS(Interval::from_string("inf"), newton::ParseError);
    EXPECT_THROWS(Interval::from_endpoint_strings("2.0", "1.0"), newton::IntervalError);
}

TEST(constants_pi_and_e) {
    Interval pi = Interval::pi();
    EXPECT_TRUE(pi.lo() < pi.hi());
    EXPECT_TRUE(pi.contains(std::numbers::pi_v<long double>));
    EXPECT_TRUE(cos(pi).contains(-1.0L));
    EXPECT_TRUE(sin(pi).contains_zero());

    Interval e = Interval::e();
    EXPECT_TRUE(e.lo() < e.hi());
    EXPECT_TRUE(e.contains(std::numbers::e_v<long double>));
    EXPECT_TRUE(ln(e).contains(1.0L));
}

TEST(basic_arithmetic_and_div_regression) {
    Interval a(1.0L, 3.0L);
    Interval b(-2.0L, 4.0L);

    Interval sum = a + b;
    EXPECT_EQ(sum.lo(), -1.0L);
    EXPECT_EQ(sum.hi(), 7.0L);

    Interval diff = a - b;
    EXPECT_EQ(diff.lo(), -3.0L);
    EXPECT_EQ(diff.hi(), 5.0L);

    Interval prod = a * b;
    EXPECT_EQ(prod.lo(), -6.0L);
    EXPECT_EQ(prod.hi(), 12.0L);

    // Regression against legacy IDiv comparison bug with mixed-sign numerators
    Interval q1 = Interval(-4.0L, 6.0L) / Interval(2.0L, 3.0L);
    EXPECT_EQ(q1.lo(), -2.0L);
    EXPECT_EQ(q1.hi(), 3.0L);

    Interval q2 = Interval(-4.0L, 6.0L) / Interval(-3.0L, -2.0L);
    EXPECT_EQ(q2.lo(), -3.0L);
    EXPECT_EQ(q2.hi(), 2.0L);

    EXPECT_THROWS(a / Interval(-1.0L, 1.0L), newton::DivisionByZeroError);
    EXPECT_THROWS(a / Interval(0.0L, 2.0L), newton::DivisionByZeroError);
}

TEST(exp_and_abs_regressions) {
    // Legacy Interval.h returned {1, 1} whenever a < 0 < b!
    Interval ex = newton::exp(Interval(-1.0L, 1.0L));
    EXPECT_TRUE(ex.lo() <= std::exp(-1.0L));
    EXPECT_TRUE(ex.hi() >= std::exp(1.0L));
    EXPECT_TRUE(ex.lo() < 0.4L);
    EXPECT_TRUE(ex.hi() > 2.7L);

    // Legacy Interval.h returned [2, 3] for IAbs([-2, 3]) instead of [0, 3]!
    Interval ab = newton::abs(Interval(-2.0L, 3.0L));
    EXPECT_EQ(ab.lo(), 0.0L);
    EXPECT_EQ(ab.hi(), 3.0L);

    Interval ab_neg = newton::abs(Interval(-5.0L, -2.0L));
    EXPECT_EQ(ab_neg.lo(), 2.0L);
    EXPECT_EQ(ab_neg.hi(), 5.0L);
}

TEST(to_strings_sign_zero_and_roundtrip) {
    // Legacy IEndsToStrings reused left endpoint sign on right endpoint!
    Interval straddle(-1e-17L, 1e-17L);
    auto [ls, rs] = straddle.to_strings(18);
    EXPECT_TRUE(!ls.empty() && ls.front() == '-');
    EXPECT_TRUE(!rs.empty() && rs.front() != '-');
    EXPECT_TRUE(Interval::from_string(ls).lo() <= straddle.lo());
    EXPECT_TRUE(Interval::from_string(rs).hi() >= straddle.hi());

    // Legacy IEndsToStrings formatted 0 as garbage with E-1!
    Interval zero(0.0L);
    auto [zl, zr] = zero.to_strings(18);
    EXPECT_EQ(zl.substr(0, 4), std::string("0.00"));
    EXPECT_TRUE(zl.find("E+00") != std::string::npos);
    EXPECT_EQ(zl, zr);
    EXPECT_TRUE(Interval::from_string(zl).contains(0.0L));

    // Round-trip containment for varied intervals
    const Interval samples[] = {
        Interval::pi(),
        Interval::from_string("0.1"),
        Interval(-123.456L, 789.012L),
        Interval(1e25L, 1.000001e25L),
        Interval(-1e-12L, 0.0L)
    };
    for (const auto& iv : samples) {
        auto [a, b] = iv.to_strings(18);
        EXPECT_TRUE(Interval::from_string(a).lo() <= iv.lo());
        EXPECT_TRUE(Interval::from_string(b).hi() >= iv.hi());
    }
}

TEST(trigonometric_and_extrema) {
    // sin over [1, 2] hits pi/2 -> max = 1
    Interval s1 = newton::sin(Interval(1.0L, 2.0L));
    EXPECT_EQ(s1.hi(), 1.0L);
    EXPECT_TRUE(s1.contains(std::sin(1.0L)));
    EXPECT_TRUE(s1.contains(std::sin(2.0L)));

    // sin over [-2, -1] hits -pi/2 -> min = -1
    Interval s2 = newton::sin(Interval(-2.0L, -1.0L));
    EXPECT_EQ(s2.lo(), -1.0L);
    EXPECT_TRUE(s2.contains(std::sin(-1.0L)));

    // cos over [-0.5, 0.5] hits 0 -> max = 1
    Interval c1 = newton::cos(Interval(-0.5L, 0.5L));
    EXPECT_EQ(c1.hi(), 1.0L);
    EXPECT_TRUE(c1.contains(std::cos(0.5L)));

    // cos over [3.0, 3.5] hits pi -> min = -1
    Interval c2 = newton::cos(Interval(3.0L, 3.5L));
    EXPECT_EQ(c2.lo(), -1.0L);
    EXPECT_TRUE(c2.contains(std::cos(3.0L)));
    EXPECT_TRUE(c2.contains(std::cos(3.5L)));

    // Full period covers [-1, 1]
    Interval s_full = newton::sin(Interval(0.0L, 7.0L));
    EXPECT_EQ(s_full.lo(), -1.0L);
    EXPECT_EQ(s_full.hi(), 1.0L);

    Interval c_full = newton::cos(Interval(-4.0L, 4.0L));
    EXPECT_EQ(c_full.lo(), -1.0L);
    EXPECT_EQ(c_full.hi(), 1.0L);

    // Large argument trig reduction
    Interval s_large = newton::sin(Interval(1000.0L));
    EXPECT_TRUE(s_large.contains(std::sin(1000.0L)));
    Interval c_large = newton::cos(Interval(1000.0L));
    EXPECT_TRUE(c_large.contains(std::cos(1000.0L)));

    // tan domain checks
    EXPECT_THROWS(newton::tan(Interval(1.0L, 2.0L)), newton::DomainError);
    Interval t1 = newton::tan(Interval(0.0L, 0.5L));
    EXPECT_TRUE(t1.contains(0.0L));
    EXPECT_TRUE(t1.contains(std::tan(0.5L)));
}

TEST(powers_roots_logs_hyperbolic_and_sets) {
    Interval sq = newton::sqr(Interval(-2.0L, 1.0L));
    EXPECT_EQ(sq.lo(), 0.0L);
    EXPECT_EQ(sq.hi(), 4.0L);

    Interval cube = newton::ipow(Interval(-2.0L, 1.0L), 3);
    EXPECT_EQ(cube.lo(), -8.0L);
    EXPECT_EQ(cube.hi(), 1.0L);

    Interval neg_even = newton::ipow(Interval(-2.0L, -1.0L), -2);
    EXPECT_EQ(neg_even.lo(), 0.25L);
    EXPECT_EQ(neg_even.hi(), 1.0L);

    EXPECT_THROWS(newton::ipow(Interval(0.0L, 1.0L), -1), newton::DivisionByZeroError);

    Interval p_half = newton::pow(Interval(4.0L, 9.0L), Interval(0.5L));
    EXPECT_TRUE(p_half.contains(2.0L));
    EXPECT_TRUE(p_half.contains(3.0L));
    EXPECT_THROWS(newton::pow(Interval(-1.0L, 2.0L), Interval(0.5L)), newton::DomainError);

    Interval sr = newton::sqrt(Interval(4.0L, 9.0L));
    EXPECT_EQ(sr.lo(), 2.0L);
    EXPECT_EQ(sr.hi(), 3.0L);
    EXPECT_THROWS(newton::sqrt(Interval(-0.1L, 1.0L)), newton::DomainError);

    Interval cb = newton::cbrt(Interval(-8.0L, 27.0L));
    EXPECT_EQ(cb.lo(), -2.0L);
    EXPECT_EQ(cb.hi(), 3.0L);

    EXPECT_THROWS(newton::ln(Interval(0.0L, 1.0L)), newton::DomainError);
    EXPECT_THROWS(newton::log10(Interval(-1.0L, 1.0L)), newton::DomainError);
    EXPECT_TRUE(newton::log10(Interval(10.0L, 100.0L)).contains(1.0L));
    EXPECT_TRUE(newton::log10(Interval(10.0L, 100.0L)).contains(2.0L));

    Interval ch = newton::cosh(Interval(-1.0L, 2.0L));
    EXPECT_EQ(ch.lo(), 1.0L);
    EXPECT_TRUE(ch.hi() >= std::cosh(2.0L));

    Interval sh = newton::sinh(Interval(-1.0L, 1.0L));
    EXPECT_TRUE(sh.contains(0.0L));
    EXPECT_TRUE(sh.lo() <= std::sinh(-1.0L));
    EXPECT_TRUE(sh.hi() >= std::sinh(1.0L));

    Interval th = newton::tanh(Interval(-1.0L, 1.0L));
    EXPECT_TRUE(th.contains(0.0L));

    EXPECT_THROWS(newton::asin(Interval(-1.1L, 0.5L)), newton::DomainError);
    EXPECT_THROWS(newton::acos(Interval(0.0L, 1.1L)), newton::DomainError);
    EXPECT_TRUE(newton::atan(Interval(0.0L, 1.0L)).contains(std::atan(0.5L)));

    EXPECT_THROWS(newton::sgn(Interval(-0.5L, 0.5L)), newton::DomainError);
    EXPECT_EQ(newton::sgn(Interval(0.1L, 1.0L)).lo(), 1.0L);
    EXPECT_EQ(newton::sgn(Interval(-2.0L, -0.5L)).hi(), -1.0L);

    auto inter = Interval::intersect(Interval(1.0L, 3.0L), Interval(2.0L, 4.0L));
    EXPECT_TRUE(inter.has_value());
    EXPECT_EQ(inter->lo(), 2.0L);
    EXPECT_EQ(inter->hi(), 3.0L);
    EXPECT_FALSE(Interval::intersect(Interval(1.0L, 2.0L), Interval(2.5L, 4.0L)).has_value());

    Interval h = Interval::hull(Interval(1.0L, 2.0L), Interval(4.0L, 5.0L));
    EXPECT_EQ(h.lo(), 1.0L);
    EXPECT_EQ(h.hi(), 5.0L);

    EXPECT_TRUE(Interval(1.5L, 2.5L).is_subset_of(Interval(1.0L, 3.0L)));
    EXPECT_TRUE(Interval(1.5L, 2.5L).is_strict_subset_of(Interval(1.0L, 3.0L)));
    EXPECT_FALSE(Interval(1.0L, 2.5L).is_strict_subset_of(Interval(1.0L, 3.0L)));
}
