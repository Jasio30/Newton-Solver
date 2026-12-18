#ifndef NEWTON_SOLVER_H
#define NEWTON_SOLVER_H

#include "Interval.h"

#include <algorithm>
#include <cmath>
#include <exception>

namespace ia = interval_arithmetic;

// --- Algorytmy Metody Newtona ---

class NewtonSolver {
public:
    typedef long double (*FuncReal)(long double);
    typedef ia::Interval<long double> (*FuncInt)(const ia::Interval<long double>&);

    // Warunek stopu: |x_{i+1} - x_i| / max(|x_{i+1}|, |x_i|) < eps (z zabezpieczeniem przy zerze)
    static bool check_stop(long double x, long double x_next, long double eps) {
        if (x == x_next) {
            return true;
        }
        const long double diff = std::abs(x_next - x);
        const long double max_val = std::max(std::abs(x_next), std::abs(x));
        if (max_val == 0.0L) {
            return true;
        }
        if ((diff / max_val) < eps) {
            return true;
        }
        if (std::abs(x_next) < eps && diff < eps) {
            return true;
        }
        return false;
    }

    // 1. Zwykla arytmetyka zmiennopozycyjna
    static void Newton_Float(
        FuncReal f,
        FuncReal df,
        long double x0,
        int mit,
        long double eps,
        long double& x_out,
        long double& fatx,
        int& it,
        int& st) {
        it = 0;
        x_out = x0;
        fatx = 0.0L;

        if (f == nullptr || df == nullptr || mit < 1 || !std::isfinite(eps) || eps <= 0.0L || !std::isfinite(x0)) {
            st = 1;
            return;
        }

        long double x = (x0 == 0.0L) ? 0.0L : x0;
        st = 3;

        for (it = 1; it <= mit; ++it) {
            long double fx = f(x);
            long double deriv = df(x);
            if (!std::isfinite(fx) || !std::isfinite(deriv)) {
                st = 3;
                break;
            }
            if (deriv == 0.0L) {
                st = 2;
                break;
            }

            long double delta = fx / deriv;
            long double x_next = x - delta;
            if (!std::isfinite(delta) || !std::isfinite(x_next)) {
                st = 3;
                break;
            }
            if (x_next == 0.0L) {
                x_next = 0.0L;
            }

            if (check_stop(x, x_next, eps)) {
                x = x_next;
                st = 0;
                break;
            }
            x = x_next;
        }

        if (it > mit) {
            it = mit;
        }

        x_out = x;
        if (st == 0 || st == 3) {
            long double fv = f(x);
            fatx = std::isfinite(fv) ? fv : 0.0L;
        }
    }

    // 2a. Arytmetyka przedzialowa o danych rzeczywistych (przeciazenie dla bezposredniego przedzialu z IntRead)
    static void Newton_Interval_Real(
        FuncInt f,
        FuncInt df,
        const ia::Interval<long double>& x0_int,
        int mit,
        long double eps,
        ia::Interval<long double>& x_out,
        ia::Interval<long double>& fatx,
        int& it,
        int& st) {
        it = 0;
        x_out = x0_int;
        fatx = ia::Interval<long double>(0.0L, 0.0L);

        if (f == nullptr || df == nullptr || mit < 1 || !std::isfinite(eps) || eps <= 0.0L ||
            !std::isfinite(x0_int.a) || !std::isfinite(x0_int.b) || x0_int.a > x0_int.b) {
            st = 1;
            return;
        }

        ia::Interval<long double> x = x0_int;
        st = 3;

        try {
            for (it = 1; it <= mit; ++it) {
                ia::Interval<long double> deriv = df(x);
                if (deriv.a <= 0.0L && deriv.b >= 0.0L) {
                    st = 2;
                    break;
                }

                long double m = x.Mid();
                ia::Interval<long double> mid_int(m, m);
                ia::Interval<long double> x_next = mid_int - (f(mid_int) / deriv);

                long double w = x_next.GetWidth();
                long double mag = std::max(std::abs(x_next.a), std::abs(x_next.b));
                bool width_ok = (mag > eps) ? (w <= eps * mag) : (w <= eps);

                if (check_stop(m, x_next.Mid(), eps) && width_ok) {
                    x = x_next;
                    st = 0;
                    break;
                }

                if (x_next == x) {
                    x = x_next;
                    st = width_ok ? 0 : 3;
                    break;
                }

                x = x_next;
            }
        } catch (const std::exception&) {
            st = 3;
        }

        if (it > mit) {
            it = mit;
        }

        x_out = x;
        if (st == 0 || st == 3) {
            try {
                fatx = f(x);
            } catch (const std::exception&) {
                fatx = ia::Interval<long double>(0.0L, 0.0L);
            }
        }
    }

    // 2b. Arytmetyka przedzialowa o danych rzeczywistych (sygnatura z dokumentacji)
    static void Newton_Interval_Real(
        FuncInt f,
        FuncInt df,
        long double x0,
        int mit,
        long double eps,
        ia::Interval<long double>& x_out,
        ia::Interval<long double>& fatx,
        int& it,
        int& st) {
        if (!std::isfinite(x0)) {
            it = 0;
            st = 1;
            x_out = ia::Interval<long double>(0.0L, 0.0L);
            fatx = ia::Interval<long double>(0.0L, 0.0L);
            return;
        }
        ia::Interval<long double> x0_int(x0, x0);
        Newton_Interval_Real(f, df, x0_int, mit, eps, x_out, fatx, it, st);
    }

    // 3. Arytmetyka przedzialowa o danych przedzialowych (Wlasciwy operator Newtona-Moore'a)
    static void Newton_Interval_Interval(
        FuncInt f,
        FuncInt df,
        ia::Interval<long double> x0,
        int mit,
        long double eps,
        ia::Interval<long double>& x_out,
        ia::Interval<long double>& fatx,
        int& it,
        int& st,
        bool* empty_intersection = nullptr) {
        if (empty_intersection != nullptr) {
            *empty_intersection = false;
        }
        it = 0;
        x_out = x0;
        fatx = ia::Interval<long double>(0.0L, 0.0L);

        if (f == nullptr || df == nullptr || mit < 1 || !std::isfinite(eps) || eps <= 0.0L ||
            !std::isfinite(x0.a) || !std::isfinite(x0.b) || x0.a > x0.b) {
            st = 1;
            return;
        }

        ia::Interval<long double> x = x0;
        st = 3;

        try {
            for (it = 1; it <= mit; ++it) {
                ia::Interval<long double> deriv = df(x);
                if (deriv.a <= 0.0L && deriv.b >= 0.0L) {
                    st = 2;
                    break;
                }

                long double m = x.Mid();
                ia::Interval<long double> mid_int(m, m);
                ia::Interval<long double> n_x = mid_int - (f(mid_int) / deriv);

                long double new_a = std::max(x.a, n_x.a);
                long double new_b = std::min(x.b, n_x.b);

                if (new_a > new_b) {
                    if (empty_intersection != nullptr) {
                        *empty_intersection = true;
                    }
                    st = 3;
                    break;
                }

                ia::Interval<long double> x_next(new_a, new_b);
                long double w = x_next.GetWidth();
                long double mag = std::max(std::abs(x_next.a), std::abs(x_next.b));
                bool width_ok = (mag > eps) ? (w <= eps * mag) : (w <= eps);

                if (check_stop(m, x_next.Mid(), eps) && width_ok) {
                    x = x_next;
                    st = 0;
                    break;
                }

                if (x_next == x) {
                    x = x_next;
                    st = width_ok ? 0 : 3;
                    break;
                }

                x = x_next;
            }
        } catch (const std::exception&) {
            st = 3;
        }

        if (it > mit) {
            it = mit;
        }

        x_out = x;
        if (st == 0 || st == 3) {
            try {
                fatx = f(x);
            } catch (const std::exception&) {
                fatx = ia::Interval<long double>(0.0L, 0.0L);
            }
        }
    }
};

#endif // NEWTON_SOLVER_H
