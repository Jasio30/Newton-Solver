#ifndef EQUATIONS_H
#define EQUATIONS_H

#include "NewtonSolver.h"

#include <cmath>
#include <string>
#include <vector>

// --- STRUKTURA ROWNANIA ---
struct EquationDef {
    std::string name;
    NewtonSolver::FuncReal f_r;
    NewtonSolver::FuncReal df_r;
    NewtonSolver::FuncInt f_i;
    NewtonSolver::FuncInt df_i;
};

// 1. x^2 - 2
inline long double f1_r(long double x) { return x * x - 2.0L; }
inline long double df1_r(long double x) { return 2.0L * x; }
inline interval_arithmetic::Interval<long double> f1_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return ISqr(x) - Interval<long double>(2.0L, 2.0L);
}
inline interval_arithmetic::Interval<long double> df1_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return Interval<long double>(2.0L, 2.0L) * x;
}

// 2. sin^2(x) + 0.5*sin(x) - 0.5
inline long double f2_r(long double x) {
    long double s = std::sin(x);
    return s * (s + 0.5L) - 0.5L;
}
inline long double df2_r(long double x) {
    return std::sin(2.0L * x) + 0.5L * std::cos(x);
}
inline interval_arithmetic::Interval<long double> f2_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    Interval<long double> s = ISin(x);
    Interval<long double> half(0.5L, 0.5L);
    return ISqr(s) + (half * s) - half;
}
inline interval_arithmetic::Interval<long double> df2_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    Interval<long double> two(2.0L, 2.0L);
    Interval<long double> half(0.5L, 0.5L);
    return ISin(two * x) + (half * ICos(x));
}

// 3. x^3 - 2x - 5
inline long double f3_r(long double x) {
    return (x * x * x) - (2.0L * x) - 5.0L;
}
inline long double df3_r(long double x) {
    return (3.0L * x * x) - 2.0L;
}
inline interval_arithmetic::Interval<long double> f3_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return IPow(x, 3) - (Interval<long double>(2.0L, 2.0L) * x) - Interval<long double>(5.0L, 5.0L);
}
inline interval_arithmetic::Interval<long double> df3_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return (Interval<long double>(3.0L, 3.0L) * ISqr(x)) - Interval<long double>(2.0L, 2.0L);
}

// 4. exp(x) - 3x
inline long double f4_r(long double x) {
    return std::exp(x) - 3.0L * x;
}
inline long double df4_r(long double x) {
    return std::exp(x) - 3.0L;
}
inline interval_arithmetic::Interval<long double> f4_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return IExp(x) - (Interval<long double>(3.0L, 3.0L) * x);
}
inline interval_arithmetic::Interval<long double> df4_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    return IExp(x) - Interval<long double>(3.0L, 3.0L);
}

// 5. x^5 - x - 1
inline long double f5_r(long double x) {
    long double x2 = x * x;
    return (x2 * x2 * x) - x - 1.0L;
}
inline long double df5_r(long double x) {
    long double x2 = x * x;
    return (5.0L * x2 * x2) - 1.0L;
}
inline interval_arithmetic::Interval<long double> f5_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    Interval<long double> c1(1.0L, 1.0L);
    return IPow(x, 5) - x - c1;
}
inline interval_arithmetic::Interval<long double> df5_i(const interval_arithmetic::Interval<long double>& x) {
    using namespace interval_arithmetic;
    Interval<long double> c1(1.0L, 1.0L);
    Interval<long double> c5(5.0L, 5.0L);
    return (c5 * IPow(x, 4)) - c1;
}

// --- TABELA REJESTROWA ROWNAN ---
inline std::vector<EquationDef> getEquations() {
    return {
        {"x^2 - 2 = 0",                         f1_r, df1_r, f1_i, df1_i},
        {"sin^2(x) + 0.5*sin(x) - 0.5 = 0",     f2_r, df2_r, f2_i, df2_i},
        {"x^3 - 2x - 5 = 0",                    f3_r, df3_r, f3_i, df3_i},
        {"exp(x) - 3x = 0",                     f4_r, df4_r, f4_i, df4_i},
        {"x^5 - x - 1 = 0",                     f5_r, df5_r, f5_i, df5_i}
    };
}

#endif // EQUATIONS_H
