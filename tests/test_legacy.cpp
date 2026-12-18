#include "Equations.h"
#include "Interval.h"
#include "JitCompiler.h"
#include "NewtonSolver.h"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

int g_failures = 0;

void fail(const char* file, int line, const std::string& msg) {
    ++g_failures;
    std::cerr << "  FAIL [" << file << ":" << line << "] " << msg << "\n";
}

#define EXPECT_TRUE(cond)                                                 \
    do {                                                                  \
        if (!(cond)) {                                                    \
            fail(__FILE__, __LINE__, "Expected true: " #cond);            \
        }                                                                 \
    } while (false)

#define EXPECT_FALSE(cond) EXPECT_TRUE(!(cond))

#define EXPECT_EQ(a, b)                                                   \
    do {                                                                  \
        const auto& va_ = (a);                                            \
        const auto& vb_ = (b);                                            \
        if (!(va_ == vb_)) {                                              \
            std::ostringstream oss_;                                      \
            oss_ << "Expected " #a " == " #b;                             \
            fail(__FILE__, __LINE__, oss_.str());                         \
        }                                                                 \
    } while (false)

#define EXPECT_NEAR(a, b, tol)                                            \
    do {                                                                  \
        long double va_ = static_cast<long double>(a);                    \
        long double vb_ = static_cast<long double>(b);                    \
        long double tol_ = static_cast<long double>(tol);                 \
        if (!std::isfinite(va_) || !std::isfinite(vb_) ||                 \
            std::abs(va_ - vb_) > tol_) {                                 \
            std::ostringstream oss_;                                      \
            oss_ << "Expected |" #a " - " #b "| <= " << tol_              \
                 << ", got " << std::abs(va_ - vb_);                      \
            fail(__FILE__, __LINE__, oss_.str());                         \
        }                                                                 \
    } while (false)

#define EXPECT_THROWS(expr)                                               \
    do {                                                                  \
        bool caught_ = false;                                             \
        try {                                                             \
            (void)(expr);                                                 \
        } catch (const std::exception&) {                                 \
            caught_ = true;                                               \
        }                                                                 \
        if (!caught_) {                                                   \
            fail(__FILE__, __LINE__, "Expected exception for: " #expr);   \
        }                                                                 \
    } while (false)

using interval_arithmetic::Interval;
using interval_arithmetic::IntRead;
using interval_arithmetic::LeftRead;
using interval_arithmetic::RightRead;

void test_pdf_section10_examples() {
    std::cout << "[TEST] pdf_section10_examples\n";
    auto eqs = getEquations();

    // 10a) x^2 - 2 = 0, x0 = 1.0, mit = 100, eps = 1e-16 -> it = 6, st = 0
    {
        long double x_out = 0.0L, fatx = 0.0L;
        int it = 0, st = -1;
        NewtonSolver::Newton_Float(eqs[0].f_r, eqs[0].df_r, 1.0L, 100, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 0);
        EXPECT_EQ(it, 6);
        EXPECT_NEAR(x_out, 1.4142135623730950488L, 1e-16L);
        EXPECT_NEAR(fatx, 0.0L, 1e-18L);
    }

    // 10b) x^2 - 2 = 0, x0 = 0.0 -> st = 2
    {
        long double x_out = 0.0L, fatx = 0.0L;
        int it = 0, st = -1;
        NewtonSolver::Newton_Float(eqs[0].f_r, eqs[0].df_r, 0.0L, 10, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 2);
    }

    // 10c) x^2 - 2 = 0, x0 = 4.5, mit = 5 -> it = 5, st = 3
    {
        long double x_out = 0.0L, fatx = 0.0L;
        int it = 0, st = -1;
        NewtonSolver::Newton_Float(eqs[0].f_r, eqs[0].df_r, 4.5L, 5, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 3);
        EXPECT_EQ(it, 5);
        EXPECT_NEAR(x_out, 1.4142135649467399L, 1e-12L);
    }

    // 10d) sin^2(x) + 0.5*sin(x) - 0.5 = 0, x0 = 0.6, mit = 20 -> it = 5, st = 0
    {
        long double x_out = 0.0L, fatx = 0.0L;
        int it = 0, st = -1;
        NewtonSolver::Newton_Float(eqs[1].f_r, eqs[1].df_r, 0.6L, 20, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 0);
        EXPECT_EQ(it, 5);
        EXPECT_NEAR(x_out, 0.52359877559829887308L, 1e-16L);
    }

    // 10e) exp(x) - 3x = 0, x0 = [0.61, 0.62], mit = 100, eps = 1e-16 -> st = 0, fixed f(x) signs!
    {
        Interval<long double> x0_int(LeftRead<long double>("0.61"), RightRead<long double>("0.62"));
        Interval<long double> x_out, fatx;
        int it = 0, st = -1;
        NewtonSolver::Newton_Interval_Interval(
            eqs[3].f_i, eqs[3].df_i, x0_int, 100, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 0);
        EXPECT_NEAR(x_out.Mid(), 0.61906128673594511215L, 1e-16L);
        EXPECT_TRUE(fatx.a <= 0.0L && fatx.b >= 0.0L);

        std::string lf, rf;
        fatx.IEndsToStrings(lf, rf);
        EXPECT_TRUE(!lf.empty() && lf.front() == '-');
        EXPECT_TRUE(!rf.empty() && rf.front() != '-');
    }
}

void test_all_builtin_equations_all_modes() {
    std::cout << "[TEST] all_builtin_equations_all_modes\n";
    auto eqs = getEquations();
    EXPECT_EQ(eqs.size(), static_cast<std::size_t>(5));

    struct RefCase {
        const char* x0;
        const char* a;
        const char* b;
        long double root;
    };
    const RefCase refs[5] = {
        {"1.0", "1.0", "2.0", 1.4142135623730950488L},
        {"0.5", "0.0", "1.0", 0.52359877559829887308L},
        {"2.0", "2.0", "3.0", 2.09455148154232659148L},
        {"0.5", "0.0", "1.0", 0.61906128673594511215L},
        {"1.0", "1.0", "2.0", 1.16730397826141868426L}
    };

    for (std::size_t i = 0; i < eqs.size(); ++i) {
        // Mode 0: Newton_Float
        {
            long double x_out = 0.0L, fatx = 0.0L;
            int it = 0, st = -1;
            long double x0 = std::stold(refs[i].x0);
            NewtonSolver::Newton_Float(eqs[i].f_r, eqs[i].df_r, x0, 100, 1e-16L, x_out, fatx, it, st);
            EXPECT_EQ(st, 0);
            EXPECT_NEAR(x_out, refs[i].root, 1e-16L);
        }

        // Mode 1: Newton_Interval_Real
        {
            Interval<long double> x_out, fatx;
            int it = 0, st = -1;
            Interval<long double> x0_iv = IntRead<long double>(refs[i].x0);
            NewtonSolver::Newton_Interval_Real(eqs[i].f_i, eqs[i].df_i, x0_iv, 100, 1e-16L, x_out, fatx, it, st);
            EXPECT_EQ(st, 0);
            EXPECT_NEAR(x_out.Mid(), refs[i].root, 1e-16L);
            EXPECT_TRUE(fatx.a <= 0.0L && fatx.b >= 0.0L);
        }

        // Mode 2: Newton_Interval_Interval
        {
            Interval<long double> x_out, fatx;
            int it = 0, st = -1;
            bool empty_int = false;
            Interval<long double> x0_iv(LeftRead<long double>(refs[i].a), RightRead<long double>(refs[i].b));
            NewtonSolver::Newton_Interval_Interval(
                eqs[i].f_i, eqs[i].df_i, x0_iv, 100, 1e-16L, x_out, fatx, it, st, &empty_int);
            EXPECT_EQ(st, 0);
            EXPECT_FALSE(empty_int);
            EXPECT_NEAR(x_out.Mid(), refs[i].root, 1e-16L);
            EXPECT_TRUE(fatx.a <= 0.0L && fatx.b >= 0.0L);
        }
    }

    // Empty intersection test (no root in [2.0, 3.0] for x^2 - 2)
    {
        Interval<long double> x_out, fatx;
        int it = 0, st = -1;
        bool empty_int = false;
        NewtonSolver::Newton_Interval_Interval(
            eqs[0].f_i, eqs[0].df_i, Interval<long double>(2.0L, 3.0L),
            100, 1e-16L, x_out, fatx, it, st, &empty_int);
        EXPECT_EQ(st, 3);
        EXPECT_TRUE(empty_int);
    }

    // Invalid mit < 1
    {
        long double x_out = 0.0L, fatx = 0.0L;
        int it = 0, st = -1;
        NewtonSolver::Newton_Float(eqs[0].f_r, eqs[0].df_r, 1.0L, 0, 1e-16L, x_out, fatx, it, st);
        EXPECT_EQ(st, 1);
    }
}

void test_interval_regressions_and_mpreal() {
    std::cout << "[TEST] interval_regressions_and_mpreal\n";
    using namespace interval_arithmetic;

    Interval<long double>::Initialize();

    // IntRead("0.1")
    Interval<long double> tenth = IntRead<long double>("0.1");
    EXPECT_TRUE(tenth.a < tenth.b);
    Interval<long double> ten(10.0L, 10.0L);
    Interval<long double> one = tenth * ten;
    EXPECT_TRUE(one.a <= 1.0L && one.b >= 1.0L);
    EXPECT_THROWS(IntRead<long double>("abc"));
    EXPECT_THROWS(IntRead<long double>("nan"));
    EXPECT_THROWS(IntRead<long double>("1.2xyz"));

    // IEndsToStrings regression: straddle 0 & zero formatting & round-trip
    Interval<long double> straddle(-1e-17L, 1e-17L);
    std::string ls, rs;
    straddle.IEndsToStrings(ls, rs);
    EXPECT_TRUE(!ls.empty() && ls.front() == '-');
    EXPECT_TRUE(!rs.empty() && rs.front() != '-');
    EXPECT_TRUE(IntRead<long double>(ls).a <= straddle.a);
    EXPECT_TRUE(IntRead<long double>(rs).b >= straddle.b);

    Interval<long double> zero(0.0L, 0.0L);
    zero.IEndsToStrings(ls, rs);
    EXPECT_EQ(ls, rs);
    EXPECT_TRUE(ls.find("E+00") != std::string::npos);

    // IExp([-1, 1]) regression (was {1, 1} in legacy!)
    Interval<long double> ex = IExp(Interval<long double>(-1.0L, 1.0L));
    EXPECT_TRUE(ex.a <= std::exp(-1.0L));
    EXPECT_TRUE(ex.b >= std::exp(1.0L));

    // IDiv regression
    Interval<long double> q1 = IDiv(Interval<long double>(-4.0L, 6.0L), Interval<long double>(2.0L, 3.0L));
    EXPECT_EQ(q1.a, -2.0L);
    EXPECT_EQ(q1.b, 3.0L);
    Interval<long double> q2 = IDiv(Interval<long double>(-4.0L, 6.0L), Interval<long double>(-3.0L, -2.0L));
    EXPECT_EQ(q2.a, -3.0L);
    EXPECT_EQ(q2.b, 2.0L);
    EXPECT_THROWS(IDiv(Interval<long double>(1.0L, 2.0L), Interval<long double>(-1.0L, 1.0L)));

    // IAbs regression (was [2, 3] in legacy!)
    Interval<long double> ab = IAbs(Interval<long double>(-2.0L, 3.0L));
    EXPECT_EQ(ab.a, 0.0L);
    EXPECT_EQ(ab.b, 3.0L);

    // ISin & ICos extrema + unary minus
    Interval<long double> s1 = ISin(Interval<long double>(1.0L, 2.0L));
    EXPECT_EQ(s1.b, 1.0L);
    Interval<long double> s2 = ISin(Interval<long double>(-2.0L, -1.0L));
    EXPECT_EQ(s2.a, -1.0L);
    Interval<long double> c1 = ICos(Interval<long double>(-0.5L, 0.5L));
    EXPECT_EQ(c1.b, 1.0L);
    Interval<long double> c2 = ICos(Interval<long double>(3.0L, 3.5L));
    EXPECT_EQ(c2.a, -1.0L);
    Interval<long double> s_big = ISin(Interval<long double>(1000.0L, 1000.0L));
    EXPECT_TRUE(s_big.a <= std::sin(1000.0L) && s_big.b >= std::sin(1000.0L));

    Interval<long double> neg_s = -s1;
    Interval<long double> diff_s = Interval<long double>(0.0L, 0.0L) - s1;
    EXPECT_EQ(neg_s.a, diff_s.a);
    EXPECT_EQ(neg_s.b, diff_s.b);

    // Interval<mpfr::mpreal> full support check
    Interval<mpfr::mpreal>::Initialize();
    Interval<mpfr::mpreal>::SetPrecision(LONGDOUBLE_PREC);
    Interval<mpfr::mpreal> mp_tenth = IntRead<mpfr::mpreal>("0.1");
    Interval<mpfr::mpreal> mp_prod = mp_tenth * Interval<mpfr::mpreal>(mpfr::mpreal(10), mpfr::mpreal(10));
    EXPECT_TRUE(mp_prod.a <= mpfr::mpreal(1) && mp_prod.b >= mpfr::mpreal(1));

    Interval<mpfr::mpreal> mp_exp = IExp(Interval<mpfr::mpreal>(mpfr::mpreal(-1), mpfr::mpreal(1)));
    EXPECT_TRUE(mp_exp.a < mpfr::mpreal("0.37") && mp_exp.b > mpfr::mpreal("2.71"));

    Interval<mpfr::mpreal> mp_straddle(mpfr::mpreal("-1e-17"), mpfr::mpreal("1e-17"));
    std::string mpl, mpr;
    mp_straddle.IEndsToStrings(mpl, mpr);
    EXPECT_TRUE(!mpl.empty() && mpl.front() == '-');
    EXPECT_TRUE(!mpr.empty() && mpr.front() != '-');
}

void test_jit_compiler_sequential_and_cleanup() {
    std::cout << "[TEST] jit_compiler_sequential_and_cleanup\n";
    std::filesystem::path tracked_temp_dir;

    {
        JitCompiler jit(".");
        tracked_temp_dir = jit.temp_dir();
        EXPECT_TRUE(std::filesystem::exists(tracked_temp_dir));

        // 1st custom equation: cos(x) - x = 0 using unary minus!
        auto r1 = jit.compile_and_load(
            "cos(x) - x = 0",
            "cos(x) - x",
            "-sin(x) - 1.0L",
            "ICos(x) - x",
            "-ISin(x) - I(1.0L, 1.0L)");
        EXPECT_TRUE(r1.ok);

        // 2nd distinct custom equation: x^2 - 9 = 0 (proves no dlopen caching collision!)
        auto r2 = jit.compile_and_load(
            "x^2 - 9 = 0",
            "x * x - 9.0L",
            "2.0L * x",
            "ISqr(x) - I(9.0L, 9.0L)",
            "I(2.0L, 2.0L) * x");
        EXPECT_TRUE(r2.ok);

        // Evaluate 1st JIT equation via Interval Newton
        Interval<long double> x_out1, fatx1;
        int it1 = 0, st1 = -1;
        NewtonSolver::Newton_Interval_Interval(
            r1.equation.f_i, r1.equation.df_i,
            Interval<long double>(0.0L, 1.0L), 100, 1e-16L, x_out1, fatx1, it1, st1);
        EXPECT_EQ(st1, 0);
        EXPECT_NEAR(x_out1.Mid(), 0.73908513321516064166L, 1e-16L);

        // Evaluate 2nd JIT equation via Float & Interval Newton (must NOT evaluate cos(x)-x!)
        long double x_out2 = 0.0L, fatx2 = 0.0L;
        int it2 = 0, st2 = -1;
        NewtonSolver::Newton_Float(
            r2.equation.f_r, r2.equation.df_r, 2.0L, 100, 1e-16L, x_out2, fatx2, it2, st2);
        EXPECT_EQ(st2, 0);
        EXPECT_NEAR(x_out2, 3.0L, 1e-16L);

        // Reject shell/preprocessor injection and syntax errors cleanly
        auto bad1 = jit.compile_and_load("bad", "x; system(\"id\")", "1.0", "x", "I(1.0)");
        EXPECT_FALSE(bad1.ok);
        auto bad2 = jit.compile_and_load("bad2", "cos((x)", "1.0", "ICos(x)", "I(1.0)");
        EXPECT_FALSE(bad2.ok);
        EXPECT_FALSE(bad2.error_message.empty());
    }

    // Temp directory must be removed after JitCompiler destructor runs
    EXPECT_FALSE(std::filesystem::exists(tracked_temp_dir));
}

}  // namespace

int main() {
    test_pdf_section10_examples();
    test_all_builtin_equations_all_modes();
    test_interval_regressions_and_mpreal();
    test_jit_compiler_sequential_and_cleanup();

    if (g_failures == 0) {
        std::cout << "\nALL LEGACY TESTS PASSED\n";
        return 0;
    }
    std::cerr << "\nFAILED with " << g_failures << " assertion errors\n";
    return 1;
}
