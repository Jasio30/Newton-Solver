# ProjectEAN — Newton's Method & Interval Arithmetic Solver

ProjectEAN is a modern C++20 root-finding toolkit implementing classical floating-point Newton iteration alongside mathematically rigorous, outward-rounded **MPFR-backed interval arithmetic** and **Moore's Interval Newton method**. It ships with a core static library (`newton_core`), a scriptable CLI (`newton_cli`), a Qt6 desktop GUI (`newton_gui`), and an automated CTest verification suite.

## Mathematical Methods

1. **Floating-Point Newton (`FloatingPoint`)**
   Standard extended-precision (`long double`) Newton-Raphson iteration:
   $$x_{k+1} = x_k - \frac{f(x_k)}{f'(x_k)}$$
   Converges quadratically when initialized near a simple root where $f'(x) \neq 0$, using a relative-step stopping criterion with a near-zero root safeguard.

2. **Interval Arithmetic with Point Input (`IntervalPoint`)**
   Parses a decimal starting point $x_0$ directly into the tightest outward-rounded interval $X_0 = [\underline{x}_0, \overline{x}_0]$ via MPFR and iterates with the centered interval Newton step (without interval intersection):
   $$m_k = \operatorname{mid}(X_k), \qquad X_{k+1} = m_k - \frac{f([m_k, m_k])}{f'(X_k)}$$
   This eliminates interval dependency blow-up while starting from an outward-rounded point input $X_0$; all arithmetic, transcendental evaluations, and formatting round strictly outward (`MPFR_RNDD` for lower bounds, `MPFR_RNDU` for upper bounds).

3. **Moore's Interval Newton Method (`IntervalNewton`)**
   Given a starting interval $X_0 = [a, b]$ over which $0 \notin f'(X_k)$, applies the centered interval Newton operator and intersection:
   $$N(X_k) = m(X_k) - \frac{f(m(X_k))}{f'(X_k)}, \qquad X_{k+1} = X_k \cap N(X_k)$$
   Provides rigorous computer-assisted proofs:
   - **Existence & Uniqueness:** If $N(X_k) \subseteq X_k$, there is a guaranteed unique root inside $X_k$.
   - **Non-Existence:** If $X_k \cap N(X_k) = \emptyset$, there is provably no root anywhere in $X_0$.

## Expression Syntax & Built-in Functions

Expressions are safely parsed into an AST and symbolically differentiated (no external compiler invocations).

- **Variable:** `x` (case-insensitive)
- **Constants:** `pi`, `e`
- **Operators:** `+`, `-`, `*`, `/`, `^` (right-associative; `-x^2` means `-(x^2)`), `=` (`lhs = rhs` solves `lhs - rhs = 0`)
- **Implicit Multiplication:** `2x`, `3(x+1)`, `(x-1)(x+1)`, `2sin(x)`
- **Function Power Shorthand:** `sin^2(x)`, `cos^-1(x)`
- **Functions:** `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `sinh`, `cosh`, `tanh`, `exp`, `ln`, `log` (alias for `ln`), `log10`, `sqrt`, `cbrt`, `abs`, `sgn`

## Dependencies

- C++20 compiler (`g++` >= 11 or `clang++` >= 14)
- CMake >= 3.20
- GNU MPFR (`libmpfr-dev`) and GMP (`libgmp-dev`)
- Qt6 Widgets & Qt6 Test (`qt6-base-dev`, optional — required for `newton_gui` and `test_gui`)

## Building & Testing

Run the build and test script:

```bash
./build.sh
```

Or invoke CMake directly:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

To build without the Qt6 GUI:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_GUI=OFF
cmake --build build -j
```

## CLI Usage (`newton_cli`)

List built-in presets:

```bash
./build/newton_cli --list-presets
```

Solve a preset in Interval Newton mode with full iteration history:

```bash
./build/newton_cli --preset 0 --mode interval --history
```

Solve a custom equation and output JSON:

```bash
./build/newton_cli -e "cos(x) = x" --a 0 --b 1 --format json
```

Export iteration history as CSV:

```bash
./build/newton_cli -e "x^3 - 2*x - 5" --mode float --x0 2.0 --format csv
```

### CLI Options

- `-e, --expr <expression>` — Equation `f(x)` or `lhs = rhs`
- `-d, --deriv <expression>` — Override automatic symbolic derivative `f'(x)`
- `-p, --preset <id|index>` — Built-in equation preset by id (`sqrt2`, `dottie`, etc.) or 0-based index
- `--list-presets` — Print built-in presets
- `-m, --mode <mode>` — `float`, `interval-point`, or `interval` (defaults to `interval` if `--a`/`--b` are given, else `float`)
- `--x0 <value>` — Starting point (`float` / `interval-point`)
- `--a <left>`, `--b <right>` — Starting interval endpoints (`interval`)
- `--eps <value>` — Convergence tolerance (default `1e-16`)
- `--mit <int>` — Maximum iterations (default `100`)
- `--history` — Include iteration table in text output
- `--format <text|csv|json>` — Output format (default `text`)

### Exit Codes

- `0`: Solver converged (`Success`)
- `1`: CLI, syntax, or input parsing error
- `2`: Solver did not converge or encountered `NoRootInInterval`, `ZeroDerivative`, `MaxIterationsReached`, `DomainError`, or `InvalidParameters`

## Desktop GUI (`newton_gui`)

Launch the desktop application:

```bash
./build/newton_gui
```

Features include built-in presets, live syntax validation, automatic symbolic derivative preview with optional manual override, all three solver modes, interactive `QPainter` curve and iteration visualization (tangent projections in floating-point mode, nested enclosures in interval modes, wheel zoom, drag pan, double-click reset), full iteration history table, and CSV/JSON export.
