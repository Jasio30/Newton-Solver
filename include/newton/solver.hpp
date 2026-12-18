#pragma once

#include "newton/expression.hpp"
#include "newton/interval.hpp"

#include <string>
#include <vector>

namespace newton {

enum class SolverMode {
    FloatingPoint,
    IntervalPoint,
    IntervalNewton
};

enum class SolverStatus {
    Success = 0,
    InvalidParameters = 1,
    ZeroDerivative = 2,
    MaxIterationsReached = 3,
    NoRootInInterval = 4,
    DomainError = 5
};

struct SolverConfig {
    SolverMode mode{SolverMode::FloatingPoint};
    int max_iterations{100};
    long double tolerance{1e-16L};
    bool record_history{true};
};

struct IterationRecord {
    int step{0};

    // Floating-point mode fields
    long double x{0.0L};
    long double fx{0.0L};
    long double dfx{0.0L};
    long double step_size{0.0L};

    // Interval mode fields
    Interval x_iv{0.0L};
    Interval fx_iv{0.0L};
    Interval dfx_iv{0.0L};
    long double width{0.0L};
    long double midpoint_step{0.0L};
    bool subset_proven{false};
};

struct SolverResult {
    SolverMode mode{SolverMode::FloatingPoint};
    SolverStatus status{SolverStatus::InvalidParameters};
    std::string status_message;
    int iterations{0};
    bool root_existence_proven{false};
    bool precision_limit_reached{false};

    long double root_real{0.0L};
    long double f_real{0.0L};

    Interval root_interval{0.0L};
    Interval f_interval{0.0L};

    std::vector<IterationRecord> history;
};

class NewtonSolver {
public:
    static SolverResult solve_float(
        const Expression& f,
        const Expression& df,
        long double x0,
        const SolverConfig& cfg);

    static SolverResult solve_interval_point(
        const Expression& f,
        const Expression& df,
        const Interval& x0,
        const SolverConfig& cfg);

    static SolverResult solve_interval_newton(
        const Expression& f,
        const Expression& df,
        const Interval& x0,
        const SolverConfig& cfg);
};

}  // namespace newton
