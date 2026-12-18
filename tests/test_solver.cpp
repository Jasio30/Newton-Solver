#include "test_framework.hpp"

#include "newton/expression.hpp"
#include "newton/formatting.hpp"
#include "newton/presets.hpp"
#include "newton/solver.hpp"

#include <cmath>
#include <limits>
#include <string>

using newton::Expression;
using newton::Interval;
using newton::NewtonSolver;
using newton::SolverConfig;
using newton::SolverMode;
using newton::SolverResult;
using newton::SolverStatus;

TEST(all_presets_all_modes_accuracy) {
    struct Ref {
        const char* id;
        const char* exact_str;
        long double approx_ld;
    };

    const Ref refs[] = {
        {"sqrt2",      "1.4142135623730950488016887", 1.4142135623730950488L},
        {"trig_quad",  "0.5235987755982988730771072", 0.52359877559829887308L},
        {"cubic",      "2.0945514815423265914823865", 2.09455148154232659148L},
        {"exp_linear", "0.6190612867359451121523270", 0.61906128673594511215L},
        {"quintic",    "1.1673039782614186842560459", 1.16730397826141868426L},
        {"dottie",     "0.7390851332151606416553121", 0.73908513321516064166L},
        {"log_linear", "1.5571455989976114168586720", 1.55714559899761141686L}
    };

    const auto& presets = newton::builtin_presets();
    EXPECT_EQ(presets.size(), static_cast<std::size_t>(7));

    for (std::size_t i = 0; i < presets.size(); ++i) {
        const auto& preset = presets[i];
        EXPECT_EQ(preset.id, std::string(refs[i].id));

        Expression f = Expression::parse(preset.expression);
        Expression df = f.derivative();
        Interval ref_iv = Interval::from_string(refs[i].exact_str);

        // Mode 1: FloatingPoint
        SolverConfig cfg_fp{SolverMode::FloatingPoint, 100, 1e-16L, true};
        long double x0 = newton::parse_strict_long_double(preset.default_x0);
        SolverResult res_fp = NewtonSolver::solve_float(f, df, x0, cfg_fp);
        EXPECT_EQ(res_fp.status, SolverStatus::Success);
        EXPECT_NEAR(res_fp.root_real, refs[i].approx_ld, 1e-16L);

        // Mode 2: IntervalPoint
        SolverConfig cfg_ip{SolverMode::IntervalPoint, 100, 1e-16L, true};
        Interval x0_ip = Interval::from_string(preset.default_x0);
        SolverResult res_ip = NewtonSolver::solve_interval_point(f, df, x0_ip, cfg_ip);
        EXPECT_EQ(res_ip.status, SolverStatus::Success);
        EXPECT_TRUE(Interval::intersect(res_ip.root_interval, ref_iv).has_value());
        EXPECT_NEAR(res_ip.root_interval.midpoint(), refs[i].approx_ld, 1e-16L);
        EXPECT_TRUE(res_ip.f_interval.contains_zero());

        // Mode 3: IntervalNewton
        SolverConfig cfg_iv{SolverMode::IntervalNewton, 100, 1e-16L, true};
        Interval x0_iv = Interval::from_endpoint_strings(preset.default_a, preset.default_b);
        SolverResult res_iv = NewtonSolver::solve_interval_newton(f, df, x0_iv, cfg_iv);
        EXPECT_EQ(res_iv.status, SolverStatus::Success);
        EXPECT_TRUE(res_iv.root_existence_proven);
        EXPECT_TRUE(Interval::intersect(res_iv.root_interval, ref_iv).has_value());
        EXPECT_NEAR(res_iv.root_interval.midpoint(), refs[i].approx_ld, 1e-16L);
        EXPECT_TRUE(res_iv.f_interval.contains_zero());
    }
}

TEST(no_root_in_interval_proven) {
    Expression f1 = Expression::parse("x^2 - 2");
    Expression df1 = f1.derivative();
    SolverConfig cfg{SolverMode::IntervalNewton, 100, 1e-16L, true};

    SolverResult r1 = NewtonSolver::solve_interval_newton(f1, df1, Interval(2.0L, 3.0L), cfg);
    EXPECT_EQ(r1.status, SolverStatus::NoRootInInterval);
    EXPECT_FALSE(r1.root_existence_proven);

    Expression f2 = Expression::parse("x^2 + 1");
    Expression df2 = f2.derivative();
    SolverResult r2 = NewtonSolver::solve_interval_newton(f2, df2, Interval(0.5L, 2.0L), cfg);
    EXPECT_EQ(r2.status, SolverStatus::NoRootInInterval);
}

TEST(zero_derivative_and_invalid_params) {
    Expression f = Expression::parse("x^2 - 2");
    Expression df = f.derivative();

    SolverConfig cfg_fp{SolverMode::FloatingPoint, 100, 1e-16L, true};
    EXPECT_EQ(NewtonSolver::solve_float(f, df, 0.0L, cfg_fp).status, SolverStatus::ZeroDerivative);

    SolverConfig cfg_ip{SolverMode::IntervalPoint, 100, 1e-16L, true};
    EXPECT_EQ(NewtonSolver::solve_interval_point(f, df, Interval(0.0L), cfg_ip).status, SolverStatus::ZeroDerivative);

    SolverConfig cfg_iv{SolverMode::IntervalNewton, 100, 1e-16L, true};
    EXPECT_EQ(NewtonSolver::solve_interval_newton(f, df, Interval(-1.0L, 1.0L), cfg_iv).status, SolverStatus::ZeroDerivative);

    // Invalid parameters
    EXPECT_EQ(NewtonSolver::solve_float(f, df, 1.0L, {SolverMode::FloatingPoint, 0, 1e-16L, true}).status,
              SolverStatus::InvalidParameters);
    EXPECT_EQ(NewtonSolver::solve_float(f, df, 1.0L, {SolverMode::FloatingPoint, 10, 0.0L, true}).status,
              SolverStatus::InvalidParameters);
    EXPECT_EQ(NewtonSolver::solve_float(f, df, 1.0L, {SolverMode::FloatingPoint, 10, -1e-5L, true}).status,
              SolverStatus::InvalidParameters);
    EXPECT_EQ(NewtonSolver::solve_float(f, df, std::numeric_limits<long double>::quiet_NaN(), cfg_fp).status,
              SolverStatus::InvalidParameters);
}

TEST(max_iterations_and_stagnation) {
    Expression f = Expression::parse("x^2 - 2");
    Expression df = f.derivative();

    SolverResult r_mit1 = NewtonSolver::solve_float(f, df, 1.0L, {SolverMode::FloatingPoint, 1, 1e-16L, true});
    EXPECT_EQ(r_mit1.status, SolverStatus::MaxIterationsReached);
    EXPECT_EQ(r_mit1.iterations, 1);

    // Finite precision stagnation when eps = 1e-25 < long double ULP
    SolverResult r_stag = NewtonSolver::solve_interval_newton(
        f, df, Interval(1.0L, 2.0L), {SolverMode::IntervalNewton, 100, 1e-25L, true});
    EXPECT_EQ(r_stag.status, SolverStatus::MaxIterationsReached);
    EXPECT_TRUE(r_stag.precision_limit_reached);
    EXPECT_TRUE(r_stag.root_existence_proven);
}

TEST(domain_error_and_near_zero_root) {
    Expression f_ln = Expression::parse("ln(x)");
    SolverResult r_ln = NewtonSolver::solve_interval_newton(
        f_ln, f_ln.derivative(), Interval(-1.0L, 1.0L), {SolverMode::IntervalNewton, 50, 1e-16L, true});
    EXPECT_EQ(r_ln.status, SolverStatus::DomainError);

    Expression f_inv = Expression::parse("1 / x");
    SolverResult r_inv = NewtonSolver::solve_interval_newton(
        f_inv, f_inv.derivative(), Interval(-1.0L, 1.0L), {SolverMode::IntervalNewton, 50, 1e-16L, true});
    EXPECT_EQ(r_inv.status, SolverStatus::DomainError);

    // Near-zero root convergence
    Expression f_sin = Expression::parse("sin(x)");
    SolverResult r_sin = NewtonSolver::solve_float(
        f_sin, f_sin.derivative(), 0.5L, {SolverMode::FloatingPoint, 100, 1e-16L, true});
    EXPECT_EQ(r_sin.status, SolverStatus::Success);
    EXPECT_NEAR(r_sin.root_real, 0.0L, 1e-16L);

    Expression f_cubic0 = Expression::parse("x^3 + x");
    SolverResult r_c0 = NewtonSolver::solve_float(
        f_cubic0, f_cubic0.derivative(), 0.5L, {SolverMode::FloatingPoint, 100, 1e-16L, true});
    EXPECT_EQ(r_c0.status, SolverStatus::Success);
    EXPECT_NEAR(r_c0.root_real, 0.0L, 1e-16L);
}

TEST(formatters_csv_and_json) {
    Expression f = Expression::parse("x^2 - 2");
    Expression df = f.derivative();
    SolverResult res = NewtonSolver::solve_interval_newton(
        f, df, Interval(1.0L, 2.0L), {SolverMode::IntervalNewton, 50, 1e-16L, true});

    std::string csv = newton::format_result_csv(res);
    EXPECT_TRUE(csv.find("step,x_lo,x_hi,fx_lo,fx_hi") == 0);
    EXPECT_TRUE(csv.find("true") != std::string::npos);

    std::string json = newton::format_result_json(res, f.to_string(), df.to_string());
    EXPECT_TRUE(json.front() == '{');
    EXPECT_TRUE(json.find("\"status\": \"Success\"") != std::string::npos);
    EXPECT_TRUE(json.find("\"root_existence_proven\": true") != std::string::npos);
    EXPECT_TRUE(json.find("\"history\": [") != std::string::npos);
}
