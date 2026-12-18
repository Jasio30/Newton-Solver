#pragma once

#include <cmath>
#include <exception>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace newton::test {

struct TestCase {
    std::string name;
    void (*fn)();
};

inline std::vector<TestCase>& registry() {
    static std::vector<TestCase> tests;
    return tests;
}

inline int& current_failures() {
    static int failures = 0;
    return failures;
}

struct Registrar {
    Registrar(const char* name, void (*fn)()) {
        registry().push_back({name, fn});
    }
};

inline void fail(const char* file, int line, const std::string& msg) {
    ++current_failures();
    std::cerr << "  FAIL [" << file << ":" << line << "] " << msg << "\n";
}

inline int run_all() {
    int passed = 0;
    int total = static_cast<int>(registry().size());

    for (const auto& tc : registry()) {
        int before = current_failures();
        try {
            tc.fn();
        } catch (const std::exception& ex) {
            fail(__FILE__, __LINE__, std::string("Uncaught exception in ") + tc.name + ": " + ex.what());
        } catch (...) {
            fail(__FILE__, __LINE__, std::string("Uncaught unknown exception in ") + tc.name);
        }

        if (current_failures() == before) {
            ++passed;
            std::cout << "[PASS] " << tc.name << "\n";
        } else {
            std::cout << "[FAIL] " << tc.name << "\n";
        }
    }

    std::cout << "\nSummary: " << passed << "/" << total << " tests passed";
    if (current_failures() > 0) {
        std::cout << " (" << current_failures() << " assertion failures)";
    }
    std::cout << "\n";
    return (passed == total && current_failures() == 0) ? 0 : 1;
}

}  // namespace newton::test

#define TEST(name)                                                           \
    static void test_##name();                                               \
    static ::newton::test::Registrar registrar_##name(#name, &test_##name);  \
    static void test_##name()

#define EXPECT_TRUE(cond)                                                    \
    do {                                                                     \
        if (!(cond)) {                                                       \
            ::newton::test::fail(__FILE__, __LINE__, "Expected true: " #cond); \
        }                                                                    \
    } while (false)

#define EXPECT_FALSE(cond) EXPECT_TRUE(!(cond))

#define EXPECT_EQ(a, b)                                                      \
    do {                                                                     \
        const auto& val_a = (a);                                             \
        const auto& val_b = (b);                                             \
        if (!(val_a == val_b)) {                                             \
            std::ostringstream oss_;                                         \
            oss_ << "Expected equality: " #a " == " #b;                      \
            ::newton::test::fail(__FILE__, __LINE__, oss_.str());            \
        }                                                                    \
    } while (false)

#define EXPECT_NEAR(a, b, tol)                                               \
    do {                                                                     \
        long double va_ = static_cast<long double>(a);                       \
        long double vb_ = static_cast<long double>(b);                       \
        long double tol_ = static_cast<long double>(tol);                    \
        if (!std::isfinite(va_) || !std::isfinite(vb_) ||                    \
            std::abs(va_ - vb_) > tol_) {                                    \
            std::ostringstream oss_;                                         \
            oss_ << "Expected |" #a " - " #b "| <= " << tol_                 \
                 << ", got |" << va_ << " - " << vb_ << "| = "               \
                 << std::abs(va_ - vb_);                                     \
            ::newton::test::fail(__FILE__, __LINE__, oss_.str());            \
        }                                                                    \
    } while (false)

#define EXPECT_THROWS(expr, ExcType)                                         \
    do {                                                                     \
        bool caught_ = false;                                                \
        try {                                                                \
            (void)(expr);                                                    \
        } catch (const ExcType&) {                                           \
            caught_ = true;                                                  \
        } catch (const std::exception& ex_) {                                \
            std::ostringstream oss_;                                         \
            oss_ << "Expected " #ExcType " for " #expr ", caught: "          \
                 << ex_.what();                                              \
            ::newton::test::fail(__FILE__, __LINE__, oss_.str());            \
            caught_ = true;                                                  \
        }                                                                    \
        if (!caught_) {                                                      \
            ::newton::test::fail(__FILE__, __LINE__,                         \
                "Expected exception " #ExcType " for: " #expr);              \
        }                                                                    \
    } while (false)

int main() {
    return ::newton::test::run_all();
}
