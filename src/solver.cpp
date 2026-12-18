#include "newton/solver.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <string>

namespace newton {

namespace {

long double normalize_zero(long double v) noexcept {
    return (v == 0.0L) ? 0.0L : v;
}

bool has_converged(long double prev, long double next, long double eps) noexcept {
    if (prev == next) {
        return true;
    }
    const long double diff = std::abs(next - prev);
    const long double scale = std::max(std::abs(prev), std::abs(next));
    if (scale == 0.0L) {
        return true;
    }
    if (diff <= eps * scale) {
        return true;
    }
    // Near-zero root safeguard so convergence near 0 does not stall on relative step ratio.
    if (std::abs(next) < eps && diff < eps) {
        return true;
    }
    return false;
}

bool validate_common(
    const Expression& f,
    const Expression& df,
    const SolverConfig& cfg,
    SolverResult& result) {
    if (!f.is_valid() || !df.is_valid()) {
        result.status = SolverStatus::InvalidParameters;
        result.status_message = "Function and derivative expressions must be valid.";
        return false;
    }
    if (cfg.max_iterations < 1) {
        result.status = SolverStatus::InvalidParameters;
        result.status_message = "Maximum iterations (mit) must be at least 1.";
        return false;
    }
    if (!std::isfinite(cfg.tolerance) || cfg.tolerance <= 0.0L) {
        result.status = SolverStatus::InvalidParameters;
        result.status_message = "Tolerance (eps) must be finite and strictly positive.";
        return false;
    }
    return true;
}

}  // namespace

SolverResult NewtonSolver::solve_float(
    const Expression& f,
    const Expression& df,
    long double x0,
    const SolverConfig& cfg) {
    SolverResult result;
    result.mode = SolverMode::FloatingPoint;

    if (!validate_common(f, df, cfg, result)) {
        return result;
    }
    if (!std::isfinite(x0)) {
        result.status = SolverStatus::InvalidParameters;
        result.status_message = "Initial point x0 must be finite.";
        return result;
    }

    long double x = normalize_zero(x0);

    try {
        long double fx = f.eval_real(x);
        long double dfx = df.eval_real(x);

        if (cfg.record_history) {
            IterationRecord rec;
            rec.step = 0;
            rec.x = x;
            rec.fx = fx;
            rec.dfx = dfx;
            rec.step_size = 0.0L;
            result.history.push_back(rec);
        }

        if (fx == 0.0L) {
            result.status = SolverStatus::Success;
            result.status_message = "Converged: initial point is an exact root.";
            result.iterations = 0;
            result.root_real = x;
            result.f_real = 0.0L;
            return result;
        }

        for (int k = 1; k <= cfg.max_iterations; ++k) {
            if (dfx == 0.0L) {
                result.status = SolverStatus::ZeroDerivative;
                result.status_message = "Derivative f'(x) evaluated to zero during iteration.";
                result.iterations = k;
                result.root_real = x;
                result.f_real = fx;
                return result;
            }

            long double delta = fx / dfx;
            if (!std::isfinite(delta)) {
                throw OverflowError("Newton step overflowed long double");
            }
            long double x_next = normalize_zero(x - delta);
            if (!std::isfinite(x_next)) {
                throw OverflowError("Iterate overflowed long double");
            }

            long double fx_next = f.eval_real(x_next);
            long double dfx_next = 0.0L;
            try {
                dfx_next = df.eval_real(x_next);
            } catch (const IntervalError&) {
                dfx_next = 0.0L;
            }

            const long double step_size = std::abs(x_next - x);

            if (cfg.record_history) {
                IterationRecord rec;
                rec.step = k;
                rec.x = x_next;
                rec.fx = fx_next;
                rec.dfx = dfx_next;
                rec.step_size = step_size;
                result.history.push_back(rec);
            }

            if (fx_next == 0.0L || has_converged(x, x_next, cfg.tolerance)) {
                result.status = SolverStatus::Success;
                result.status_message = "Converged within tolerance.";
                result.iterations = k;
                result.root_real = x_next;
                result.f_real = fx_next;
                return result;
            }

            x = x_next;
            fx = fx_next;
            dfx = df.eval_real(x);
        }

        result.status = SolverStatus::MaxIterationsReached;
        result.status_message = "Maximum iterations reached without achieving target tolerance.";
        result.iterations = cfg.max_iterations;
        result.root_real = x;
        result.f_real = fx;
        return result;
    } catch (const IntervalError& err) {
        result.status = SolverStatus::DomainError;
        result.status_message = std::string("Evaluation error: ") + err.what();
        result.root_real = x;
        return result;
    }
}

SolverResult NewtonSolver::solve_interval_point(
    const Expression& f,
    const Expression& df,
    const Interval& x0,
    const SolverConfig& cfg) {
    SolverResult result;
    result.mode = SolverMode::IntervalPoint;

    if (!validate_common(f, df, cfg, result)) {
        return result;
    }

    Interval x = x0;
    result.root_interval = x;

    try {
        Interval fx = f.eval_interval(x);
        Interval dfx = df.eval_interval(x);

        if (cfg.record_history) {
            IterationRecord rec;
            rec.step = 0;
            rec.x_iv = x;
            rec.fx_iv = fx;
            rec.dfx_iv = dfx;
            rec.width = x.width();
            rec.midpoint_step = 0.0L;
            result.history.push_back(rec);
        }

        for (int k = 1; k <= cfg.max_iterations; ++k) {
            if (dfx.contains_zero()) {
                result.status = SolverStatus::ZeroDerivative;
                result.status_message = "Derivative interval f'(X) contains zero.";
                result.iterations = k;
                result.root_interval = x;
                result.f_interval = fx;
                result.root_real = x.midpoint();
                result.f_real = fx.midpoint();
                return result;
            }

            const long double m = x.midpoint();
            const Interval mid_iv(m);
            const Interval f_mid = f.eval_interval(mid_iv);
            const Interval x_next = mid_iv - (f_mid / dfx);

            Interval fx_next = f.eval_interval(x_next);
            Interval dfx_next(0.0L);
            try {
                dfx_next = df.eval_interval(x_next);
            } catch (const IntervalError&) {
                dfx_next = Interval(0.0L);
            }

            const long double mid_step = std::abs(x_next.midpoint() - m);
            const long double w = x_next.width();
            const long double mag = x_next.mag();

            if (cfg.record_history) {
                IterationRecord rec;
                rec.step = k;
                rec.x_iv = x_next;
                rec.fx_iv = fx_next;
                rec.dfx_iv = dfx_next;
                rec.width = w;
                rec.midpoint_step = mid_step;
                result.history.push_back(rec);
            }

            const bool width_ok = (mag > cfg.tolerance)
                ? (w <= cfg.tolerance * mag)
                : (w <= cfg.tolerance);
            const bool mid_ok = has_converged(m, x_next.midpoint(), cfg.tolerance);

            if (width_ok && mid_ok) {
                result.status = SolverStatus::Success;
                result.status_message = "Converged within tolerance in interval point arithmetic.";
                result.iterations = k;
                result.root_interval = x_next;
                result.f_interval = fx_next;
                result.root_real = x_next.midpoint();
                result.f_real = fx_next.midpoint();
                return result;
            }

            if (x_next == x) {
                result.precision_limit_reached = true;
                result.iterations = k;
                result.root_interval = x_next;
                result.f_interval = fx_next;
                result.root_real = x_next.midpoint();
                result.f_real = fx_next.midpoint();
                if (width_ok) {
                    result.status = SolverStatus::Success;
                    result.status_message =
                        "Converged to finite long double precision limit.";
                } else {
                    result.status = SolverStatus::MaxIterationsReached;
                    result.status_message =
                        "Interval stagnation: finite long double precision limit reached before target eps.";
                }
                return result;
            }

            x = x_next;
            fx = fx_next;
            dfx = df.eval_interval(x);
        }

        result.status = SolverStatus::MaxIterationsReached;
        result.status_message = "Maximum iterations reached without achieving target tolerance.";
        result.iterations = cfg.max_iterations;
        result.root_interval = x;
        result.f_interval = fx;
        result.root_real = x.midpoint();
        result.f_real = fx.midpoint();
        return result;
    } catch (const IntervalError& err) {
        result.status = SolverStatus::DomainError;
        result.status_message = std::string("Interval evaluation error: ") + err.what();
        result.root_interval = x;
        return result;
    }
}

SolverResult NewtonSolver::solve_interval_newton(
    const Expression& f,
    const Expression& df,
    const Interval& x0,
    const SolverConfig& cfg) {
    SolverResult result;
    result.mode = SolverMode::IntervalNewton;

    if (!validate_common(f, df, cfg, result)) {
        return result;
    }

    Interval x = x0;
    result.root_interval = x;

    try {
        Interval fx = f.eval_interval(x);
        Interval dfx = df.eval_interval(x);

        if (cfg.record_history) {
            IterationRecord rec;
            rec.step = 0;
            rec.x_iv = x;
            rec.fx_iv = fx;
            rec.dfx_iv = dfx;
            rec.width = x.width();
            rec.midpoint_step = 0.0L;
            rec.subset_proven = false;
            result.history.push_back(rec);
        }

        for (int k = 1; k <= cfg.max_iterations; ++k) {
            if (dfx.contains_zero()) {
                result.status = SolverStatus::ZeroDerivative;
                result.status_message =
                    "Derivative interval f'(X) contains zero; cannot apply standard Interval Newton step.";
                result.iterations = k;
                result.root_interval = x;
                result.f_interval = fx;
                result.root_real = x.midpoint();
                result.f_real = fx.midpoint();
                return result;
            }

            const long double m = x.midpoint();
            const Interval mid_iv(m);
            const Interval f_mid = f.eval_interval(mid_iv);
            const Interval n_x = mid_iv - (f_mid / dfx);

            const bool subset_proven = n_x.is_subset_of(x);
            if (subset_proven) {
                result.root_existence_proven = true;
            }

            const std::optional<Interval> intersected = Interval::intersect(x, n_x);
            if (!intersected.has_value()) {
                result.status = SolverStatus::NoRootInInterval;
                result.status_message =
                    "Proven no root in starting interval: N(X) and X are disjoint.";
                result.iterations = k;
                result.root_interval = x;
                result.f_interval = fx;
                result.root_real = x.midpoint();
                result.f_real = fx.midpoint();
                return result;
            }

            const Interval x_next = *intersected;
            const Interval fx_next = f.eval_interval(x_next);
            const Interval dfx_next = df.eval_interval(x_next);
            const long double w = x_next.width();
            const long double mag = x_next.mag();
            const long double mid_step = std::abs(x_next.midpoint() - m);

            if (cfg.record_history) {
                IterationRecord rec;
                rec.step = k;
                rec.x_iv = x_next;
                rec.fx_iv = fx_next;
                rec.dfx_iv = dfx_next;
                rec.width = w;
                rec.midpoint_step = mid_step;
                rec.subset_proven = subset_proven;
                result.history.push_back(rec);
            }

            const bool width_ok = (mag > cfg.tolerance)
                ? (w <= cfg.tolerance * mag)
                : (w <= cfg.tolerance);
            const bool mid_ok = has_converged(m, x_next.midpoint(), cfg.tolerance);

            if (width_ok && mid_ok) {
                result.status = SolverStatus::Success;
                result.status_message = result.root_existence_proven
                    ? "Converged; unique root existence proven inside enclosing interval."
                    : "Converged within tolerance.";
                result.iterations = k;
                result.root_interval = x_next;
                result.f_interval = fx_next;
                result.root_real = x_next.midpoint();
                result.f_real = fx_next.midpoint();
                return result;
            }

            if (x_next == x) {
                result.precision_limit_reached = true;
                result.iterations = k;
                result.root_interval = x_next;
                result.f_interval = fx_next;
                result.root_real = x_next.midpoint();
                result.f_real = fx_next.midpoint();
                if (width_ok) {
                    result.status = SolverStatus::Success;
                    result.status_message =
                        "Converged to finite long double precision limit.";
                } else {
                    result.status = SolverStatus::MaxIterationsReached;
                    result.status_message =
                        "Interval stagnation: finite long double precision limit reached before target eps.";
                }
                return result;
            }

            x = x_next;
            fx = fx_next;
            dfx = dfx_next;
        }

        result.status = SolverStatus::MaxIterationsReached;
        result.status_message = "Maximum iterations reached without achieving target tolerance.";
        result.iterations = cfg.max_iterations;
        result.root_interval = x;
        result.f_interval = fx;
        result.root_real = x.midpoint();
        result.f_real = fx.midpoint();
        return result;
    } catch (const IntervalError& err) {
        result.status = SolverStatus::DomainError;
        result.status_message = std::string("Interval evaluation error: ") + err.what();
        result.root_interval = x;
        return result;
    }
}

}  // namespace newton
