#include "newton/expression.hpp"
#include "newton/formatting.hpp"
#include "newton/interval.hpp"
#include "newton/presets.hpp"
#include "newton/solver.hpp"

#include <iostream>
#include <optional>
#include <string>
#include <string_view>

namespace {

enum class OutputFormat {
    Text,
    Csv,
    Json
};

void print_help(std::ostream& os) {
    os << "ProjectEAN - Newton's Method Solver (v1.0.0)\n\n"
       << "Usage:\n"
       << "  newton_cli (--expr <expr> | --preset <id|index>) [options]\n"
       << "  newton_cli --list-presets\n\n"
       << "Options:\n"
       << "  -e, --expr <expression>    Equation f(x) or lhs = rhs\n"
       << "  -d, --deriv <expression>   Custom derivative f'(x) (default: symbolic d/dx)\n"
       << "  -p, --preset <id|index>    Use a built-in preset by id or 0-based index\n"
       << "      --list-presets         List available built-in equation presets\n"
       << "  -m, --mode <mode>          Solver mode: float, interval-point, interval\n"
       << "                             (default: interval if --a/--b given, else float)\n"
       << "      --x0 <value>           Starting point for float or interval-point mode\n"
       << "      --a <left>             Left endpoint for interval mode\n"
       << "      --b <right>            Right endpoint for interval mode\n"
       << "      --eps <value>          Convergence tolerance (default: 1e-16)\n"
       << "      --mit <int>            Maximum iterations (default: 100)\n"
       << "      --history              Include per-iteration table in text output\n"
       << "      --format <fmt>         Output format: text, csv, json (default: text)\n"
       << "  -h, --help                 Show this help message\n"
       << "  -v, --version              Show version information\n\n"
       << "Exit codes:\n"
       << "  0  Solver converged (Success)\n"
       << "  1  CLI, syntax, or input parsing error\n"
       << "  2  Solver did not converge or encountered non-existence/domain condition\n";
}

void print_presets(std::ostream& os) {
    const auto& presets = newton::builtin_presets();
    os << "Built-in presets:\n";
    for (std::size_t i = 0; i < presets.size(); ++i) {
        const auto& p = presets[i];
        os << "  [" << i << "] " << p.id << " : " << p.display_name
           << "  (x0=" << p.default_x0
           << ", interval=[" << p.default_a << ", " << p.default_b << "])\n"
           << "      " << p.description << "\n";
    }
}

std::optional<newton::SolverMode> parse_mode(std::string_view s) {
    if (s == "float" || s == "fp") {
        return newton::SolverMode::FloatingPoint;
    }
    if (s == "interval-point" || s == "point-interval" || s == "ip") {
        return newton::SolverMode::IntervalPoint;
    }
    if (s == "interval" || s == "moore" || s == "iv") {
        return newton::SolverMode::IntervalNewton;
    }
    return std::nullopt;
}

std::optional<OutputFormat> parse_format(std::string_view s) {
    if (s == "text") {
        return OutputFormat::Text;
    }
    if (s == "csv") {
        return OutputFormat::Csv;
    }
    if (s == "json") {
        return OutputFormat::Json;
    }
    return std::nullopt;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        std::optional<std::string> expr_arg;
        std::optional<std::string> deriv_arg;
        std::optional<std::string> preset_arg;
        std::optional<std::string> mode_arg;
        std::optional<std::string> x0_arg;
        std::optional<std::string> a_arg;
        std::optional<std::string> b_arg;
        std::string eps_arg = "1e-16";
        std::string mit_arg = "100";
        bool show_history = false;
        OutputFormat format = OutputFormat::Text;

        auto require_value = [&](int& i, std::string_view flag) -> std::string {
            if (i + 1 >= argc) {
                throw std::runtime_error(std::string("Missing value after flag ") + std::string(flag));
            }
            return std::string(argv[++i]);
        };

        for (int i = 1; i < argc; ++i) {
            std::string_view arg(argv[i]);
            if (arg == "-h" || arg == "--help") {
                print_help(std::cout);
                return 0;
            }
            if (arg == "-v" || arg == "--version") {
                std::cout << "newton_cli 1.0.0\n";
                return 0;
            }
            if (arg == "--list-presets") {
                print_presets(std::cout);
                return 0;
            }
            if (arg == "-e" || arg == "--expr") {
                expr_arg = require_value(i, arg);
            } else if (arg == "-d" || arg == "--deriv") {
                deriv_arg = require_value(i, arg);
            } else if (arg == "-p" || arg == "--preset") {
                preset_arg = require_value(i, arg);
            } else if (arg == "-m" || arg == "--mode") {
                mode_arg = require_value(i, arg);
            } else if (arg == "--x0") {
                x0_arg = require_value(i, arg);
            } else if (arg == "--a") {
                a_arg = require_value(i, arg);
            } else if (arg == "--b") {
                b_arg = require_value(i, arg);
            } else if (arg == "--eps") {
                eps_arg = require_value(i, arg);
            } else if (arg == "--mit") {
                mit_arg = require_value(i, arg);
            } else if (arg == "--history") {
                show_history = true;
            } else if (arg == "--format") {
                auto fmt = parse_format(require_value(i, arg));
                if (!fmt) {
                    std::cerr << "Error: invalid --format (expected text, csv, or json)\n";
                    return 1;
                }
                format = *fmt;
            } else {
                std::cerr << "Error: unknown argument '" << arg << "'\n";
                return 1;
            }
        }

        if (expr_arg && preset_arg) {
            std::cerr << "Error: --expr and --preset cannot be used together\n";
            return 1;
        }
        if (!expr_arg && !preset_arg) {
            std::cerr << "Error: specify either --expr or --preset (run --help for usage)\n";
            return 1;
        }

        std::optional<newton::EquationPreset> preset;
        std::string expr_text;
        if (preset_arg) {
            preset = newton::find_preset(*preset_arg);
            if (!preset) {
                std::cerr << "Error: unknown preset '" << *preset_arg
                          << "' (use --list-presets to inspect available presets)\n";
                return 1;
            }
            expr_text = preset->expression;
        } else {
            expr_text = *expr_arg;
        }

        if (x0_arg && (a_arg || b_arg)) {
            std::cerr << "Error: --x0 cannot be combined with --a / --b\n";
            return 1;
        }

        newton::SolverMode mode = newton::SolverMode::FloatingPoint;
        if (mode_arg) {
            auto parsed_mode = parse_mode(*mode_arg);
            if (!parsed_mode) {
                std::cerr << "Error: invalid --mode '" << *mode_arg
                          << "' (expected float, interval-point, or interval)\n";
                return 1;
            }
            mode = *parsed_mode;
        } else if (a_arg || b_arg) {
            mode = newton::SolverMode::IntervalNewton;
        }

        if (mode == newton::SolverMode::IntervalNewton) {
            if (x0_arg) {
                std::cerr << "Error: --x0 cannot be used with interval mode; specify --a and --b\n";
                return 1;
            }
            if (!a_arg && preset) {
                a_arg = preset->default_a;
            }
            if (!b_arg && preset) {
                b_arg = preset->default_b;
            }
            if (!a_arg || !b_arg) {
                std::cerr << "Error: interval mode requires both --a and --b\n";
                return 1;
            }
        } else {
            if (a_arg || b_arg) {
                std::cerr << "Error: --a and --b apply only to interval mode; use --x0\n";
                return 1;
            }
            if (!x0_arg && preset) {
                x0_arg = preset->default_x0;
            }
            if (!x0_arg) {
                std::cerr << "Error: starting point --x0 is required\n";
                return 1;
            }
        }

        newton::Expression f = newton::Expression::parse(expr_text);
        newton::Expression df = deriv_arg
            ? newton::Expression::parse(*deriv_arg)
            : f.derivative();

        newton::SolverConfig cfg;
        cfg.mode = mode;
        cfg.max_iterations = newton::parse_strict_int(mit_arg);
        cfg.tolerance = newton::parse_strict_long_double(eps_arg);
        cfg.record_history = show_history || (format != OutputFormat::Text);

        newton::SolverResult result;
        if (mode == newton::SolverMode::FloatingPoint) {
            long double x0 = newton::parse_strict_long_double(*x0_arg);
            result = newton::NewtonSolver::solve_float(f, df, x0, cfg);
        } else if (mode == newton::SolverMode::IntervalPoint) {
            newton::Interval x0 = newton::Interval::from_string(*x0_arg);
            result = newton::NewtonSolver::solve_interval_point(f, df, x0, cfg);
        } else {
            newton::Interval x0 = newton::Interval::from_endpoint_strings(*a_arg, *b_arg);
            result = newton::NewtonSolver::solve_interval_newton(f, df, x0, cfg);
        }

        const std::string f_str = f.to_string();
        const std::string df_str = df.to_string();

        switch (format) {
            case OutputFormat::Text:
                std::cout << newton::format_result_text(result, f_str, df_str, show_history);
                break;
            case OutputFormat::Csv:
                std::cout << newton::format_result_csv(result);
                break;
            case OutputFormat::Json:
                std::cout << newton::format_result_json(result, f_str, df_str);
                break;
        }

        return (result.status == newton::SolverStatus::Success) ? 0 : 2;
    } catch (const newton::SyntaxError& err) {
        std::cerr << "Syntax error at position " << err.position << ": " << err.what() << "\n";
        return 1;
    } catch (const newton::IntervalError& err) {
        std::cerr << "Input error: " << err.what() << "\n";
        return 1;
    } catch (const std::exception& err) {
        std::cerr << "Error: " << err.what() << "\n";
        return 1;
    }
}
