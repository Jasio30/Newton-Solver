# ProjectEAN — Branch `Legacy` (FLTK + `Interval.h` + `mpreal.h` + JIT)

This branch preserves the original architecture, API signatures, Polish FLTK interface, and `dlfcn.h` JIT compilation model documented in `EAN (1).pdf` — using `Interval.h`, `mpreal.h`, `NewtonSolver.h`, and `Equations.h` — while fixing all mathematical, memory-safety, rounding, and UI bugs from the original prototype.

## Files

- [Interval.h](Interval.h) — Course `interval_arithmetic::Interval<T>` template (`long double`, `double`, `float`, `mpfr::mpreal`) with MPFR-backed outward rounding, fixed `IEndsToStrings`, `IntRead`, `IDiv`, `IExp`, `ISin`, `ICos`, `IAbs`, `ISqr`, `ISqrt`, unary `-`, and ODR-safe `inline static` members.
- [mpreal.h](mpreal.h) — Original MPFR C++ multi-precision header.
- [NewtonSolver.h](NewtonSolver.h) — `NewtonSolver::Newton_Float`, `Newton_Interval_Real`, and `Newton_Interval_Interval` (Moore's interval Newton operator) preserving the documented `st` codes (`0..3`).
- [Equations.h](Equations.h) — Built-in equations (`x^2 - 2`, `sin^2(x) + 0.5*sin(x) - 0.5`, `x^3 - 2x - 5`, `exp(x) - 3x`, `x^5 - x - 1`).
- [JitCompiler.h](JitCompiler.h) — Safe `fork`/`execvp("g++", ...)` JIT loader compiling unique `.so` modules per equation in `/tmp/newton_ean_jit_<pid>/` (fixing `dlopen` caching and shell-injection risks) with full RAII cleanup.
- [main.cpp](main.cpp) — FLTK desktop GUI (`Metoda Newtona` and JIT equation dialog) with strict `C`-locale parsing, `IntRead`/`LeftRead`/`RightRead` outward-rounded endpoint input, dynamic `b` visibility, and FLTK menu label escaping.
- [tests/test_legacy.cpp](tests/test_legacy.cpp) — Automated test suite covering all 5 examples from `EAN (1).pdf` Section 10, all equations across all 3 modes, `Interval.h` bug-fix regressions (including `Interval<mpfr::mpreal>`), and sequential `JitCompiler` tests.

## Building & Testing

Dependencies: `g++`, `libfltk1.3-dev`, `libmpfr-dev`, `libgmp-dev`.

```bash
./build.sh           # Compiles ./newton_ean
./build.sh --test    # Compiles ./newton_ean and runs ./test_legacy
./build.sh --run     # Compiles and launches the FLTK GUI
```
