/*
 * Interval.h
 *
 *  Created on: 27 lut 2021
 *      Author: tomhof
 *  Modernized & bug-fixed for Legacy branch (ProjectEAN)
 */

#ifndef INTERVAL_H_
#define INTERVAL_H_

#include "mpreal.h"

#include <mpfr.h>

#include <algorithm>
#include <cctype>
#include <cfenv>
#include <cfloat>
#include <climits>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace interval_arithmetic {

enum IAPrecision {
    LONGDOUBLE_PREC = 64,
    DOUBLE_PREC = 53,
    FLOAT_PREC = 32,
    MPREAL_PREC = 40
};

enum IAOutDigits {
    LONGDOUBLE_DIGITS = 17,
    DOUBLE_DIGITS = 16,
    FLOAT_DIGITS = 7
};

enum IAMode {
    DINT_MODE,
    PINT_MODE
};

template<typename T> class Interval;

template<typename T> int SetRounding(int rounding);
template<typename T> Interval<T> IntRead(const std::string& sa);
template<typename T> T LeftRead(const std::string& sa);
template<typename T> T RightRead(const std::string& sa);
template<typename T> T IntWidth(const Interval<T>& x);
template<typename T> T DIntWidth(const Interval<T>& x);
template<typename T> Interval<T> IAdd(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> ISub(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> IMul(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> IDiv(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> ISin(const Interval<T>& x);
template<typename T> Interval<T> ICos(const Interval<T>& x);
template<typename T> Interval<T> IExp(const Interval<T>& x);
template<typename T> Interval<T> ITan(const Interval<T>& x);
template<typename T> Interval<T> ILog(const Interval<T>& x);
template<typename T> Interval<T> ILn(const Interval<T>& x);
template<typename T> Interval<T> ISqr(const Interval<T>& x, int& st);
template<typename T> Interval<T> ISqr(const Interval<T>& x);
template<typename T> Interval<T> ISqrt(const Interval<T>& x, int& st);
template<typename T> Interval<T> ISqrt(const Interval<T>& x);
template<typename T> Interval<T> IPow(const Interval<T>& x, int exponent);

template<typename T> Interval<T> DIAdd(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> DISub(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> DIMul(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> DIDiv(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> DISin(const Interval<T>& x);
template<typename T> Interval<T> DICos(const Interval<T>& x);
template<typename T> Interval<T> DIExp(const Interval<T>& x);
template<typename T> Interval<T> DISqr(const Interval<T>& x);

template<typename T> Interval<T> Hull(const Interval<T>& x, const Interval<T>& y);
template<typename T> Interval<T> IAbs(const Interval<T>& x);

namespace detail {

struct MpfrVar {
    mpfr_t v;
    explicit MpfrVar(mpfr_prec_t prec = 256) { mpfr_init2(v, prec); }
    ~MpfrVar() { mpfr_clear(v); }
    MpfrVar(const MpfrVar&) = delete;
    MpfrVar& operator=(const MpfrVar&) = delete;
};

struct MpfrStrGuard {
    char* str;
    explicit MpfrStrGuard(char* s) noexcept : str(s) {}
    ~MpfrStrGuard() {
        if (str != nullptr) {
            mpfr_free_str(str);
        }
    }
    MpfrStrGuard(const MpfrStrGuard&) = delete;
    MpfrStrGuard& operator=(const MpfrStrGuard&) = delete;
};

inline constexpr mpfr_prec_t kWorkPrec = 256;

template<typename T>
inline T normalize_zero(T v) {
    if constexpr (std::is_floating_point_v<T>) {
        return (v == static_cast<T>(0)) ? static_cast<T>(0) : v;
    } else {
        return v;
    }
}

template<typename T>
inline bool is_finite_val(const T& v) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        return mpfr_number_p(v.mpfr_srcptr()) != 0;
    } else {
        return std::isfinite(v);
    }
}

template<typename T>
inline T abs_val(const T& v) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        return mpfr::abs(v);
    } else {
        return std::abs(v);
    }
}

template<typename T>
inline mpfr_prec_t load_prec_for(const T& x) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        return std::max<mpfr_prec_t>(mpfr_get_prec(x.mpfr_srcptr()), 128);
    } else {
        (void)x;
        return std::max<mpfr_prec_t>(LDBL_MANT_DIG, 128);
    }
}

template<typename T>
inline void to_mpfr(mpfr_ptr dst, const T& x) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        mpfr_set(dst, x.mpfr_srcptr(), MPFR_RNDN);
    } else if constexpr (std::is_same_v<T, long double>) {
        mpfr_set_ld(dst, x, MPFR_RNDN);
    } else if constexpr (std::is_same_v<T, double>) {
        mpfr_set_d(dst, x, MPFR_RNDN);
    } else {
        mpfr_set_flt(dst, static_cast<float>(x), MPFR_RNDN);
    }
}

template<typename T>
inline T from_mpfr(mpfr_srcptr src, mpfr_rnd_t rnd, const char* context) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        mpfr_prec_t prec = std::max<mpfr_prec_t>(
            mpfr::mpreal::get_default_prec(),
            static_cast<mpfr_prec_t>(Interval<T>::GetPrecision()));
        mpfr::mpreal out(0.0, prec, rnd);
        mpfr_set(out.mpfr_ptr(), src, rnd);
        if (!is_finite_val(out)) {
            throw std::overflow_error(std::string("Overflow in ") + context);
        }
        return out;
    } else if constexpr (std::is_same_v<T, long double>) {
        long double r = mpfr_get_ld(src, rnd);
        if (!std::isfinite(r)) {
            throw std::overflow_error(std::string("Overflow in ") + context);
        }
        return normalize_zero(r);
    } else if constexpr (std::is_same_v<T, double>) {
        double r = mpfr_get_d(src, rnd);
        if (!std::isfinite(r)) {
            throw std::overflow_error(std::string("Overflow in ") + context);
        }
        return normalize_zero(r);
    } else {
        float r = mpfr_get_flt(src, rnd);
        if (!std::isfinite(r)) {
            throw std::overflow_error(std::string("Overflow in ") + context);
        }
        return normalize_zero(static_cast<T>(r));
    }
}

inline std::string_view trim_ascii(std::string_view sv) noexcept {
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
        sv.remove_suffix(1);
    }
    return sv;
}

inline bool is_valid_decimal_literal(std::string_view s) noexcept {
    if (s.empty()) {
        return false;
    }
    std::size_t i = 0;
    if (s[i] == '+' || s[i] == '-') {
        ++i;
    }
    if (i >= s.size()) {
        return false;
    }
    std::size_t int_digits = 0;
    while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
        ++int_digits;
        ++i;
    }
    std::size_t frac_digits = 0;
    if (i < s.size() && s[i] == '.') {
        ++i;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
            ++frac_digits;
            ++i;
        }
    }
    if (int_digits == 0 && frac_digits == 0) {
        return false;
    }
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
        ++i;
        if (i < s.size() && (s[i] == '+' || s[i] == '-')) {
            ++i;
        }
        std::size_t exp_digits = 0;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) {
            ++exp_digits;
            ++i;
        }
        if (exp_digits == 0) {
            return false;
        }
    }
    return i == s.size();
}

template<typename T>
inline std::string format_endpoint(const T& val, int sig_digits, mpfr_rnd_t rnd) {
    if (sig_digits < 1) {
        sig_digits = 1;
    }
    if (!is_finite_val(val)) {
        throw std::runtime_error("Cannot format non-finite interval endpoint");
    }

    MpfrVar mv(load_prec_for(val));
    to_mpfr(mv.v, val);

    if (mpfr_zero_p(mv.v)) {
        if (sig_digits == 1) {
            return "0E+00";
        }
        return "0." + std::string(static_cast<std::size_t>(sig_digits - 1), '0') + "E+00";
    }

    mpfr_exp_t exponent = 0;
    char* raw = mpfr_get_str(nullptr, &exponent, 10, static_cast<std::size_t>(sig_digits), mv.v, rnd);
    if (raw == nullptr) {
        throw std::runtime_error("MPFR failed to format interval endpoint");
    }
    MpfrStrGuard guard(raw);

    std::string digits(raw);
    bool negative = (!digits.empty() && digits.front() == '-');
    if (negative) {
        digits.erase(digits.begin());
    }

    std::string out;
    if (negative) {
        out.push_back('-');
    }
    if (digits.empty()) {
        out += "0";
    } else if (digits.size() == 1) {
        out += digits;
    } else {
        out.push_back(digits[0]);
        out.push_back('.');
        out.append(digits.substr(1));
    }

    long long exp10 = static_cast<long long>(exponent) - 1;
    out.push_back('E');
    if (exp10 >= 0) {
        out.push_back('+');
    } else {
        out.push_back('-');
        exp10 = -exp10;
    }
    std::string exp_str = std::to_string(exp10);
    if (exp_str.size() < 2) {
        out.push_back('0');
    }
    out += exp_str;
    return out;
}

template<typename T>
inline mpfr_prec_t trig_prec_for(const T& a, const T& b) {
    MpfrVar ma(load_prec_for(a));
    MpfrVar mb(load_prec_for(b));
    to_mpfr(ma.v, a);
    to_mpfr(mb.v, b);
    mpfr_exp_t exp_a = mpfr_zero_p(ma.v) ? 0 : mpfr_get_exp(ma.v);
    mpfr_exp_t exp_b = mpfr_zero_p(mb.v) ? 0 : mpfr_get_exp(mb.v);
    mpfr_exp_t max_exp = std::max<mpfr_exp_t>(0, std::max(exp_a, exp_b));
    return kWorkPrec + static_cast<mpfr_prec_t>(max_exp);
}

template<typename T>
inline bool contains_periodic_point(
    const T& a_val,
    const T& b_val,
    mpfr_prec_t prec,
    double shift_pi_mult_num,
    double shift_pi_mult_den,
    double period_pi_mult) {
    MpfrVar ma(prec), mb(prec);
    to_mpfr(ma.v, a_val);
    to_mpfr(mb.v, b_val);

    MpfrVar pi_lo(prec), pi_hi(prec);
    mpfr_const_pi(pi_lo.v, MPFR_RNDD);
    mpfr_const_pi(pi_hi.v, MPFR_RNDU);

    MpfrVar width_lo(prec), period_hi(prec);
    mpfr_sub(width_lo.v, mb.v, ma.v, MPFR_RNDD);
    mpfr_mul_d(period_hi.v, pi_hi.v, period_pi_mult, MPFR_RNDU);
    if (mpfr_cmp(width_lo.v, period_hi.v) >= 0) {
        return true;
    }

    MpfrVar s_lo(prec), s_hi(prec);
    if (shift_pi_mult_num == 0.0) {
        mpfr_set_zero(s_lo.v, 1);
        mpfr_set_zero(s_hi.v, 1);
    } else if (shift_pi_mult_num > 0.0) {
        mpfr_mul_d(s_lo.v, pi_lo.v, shift_pi_mult_num, MPFR_RNDD);
        mpfr_div_d(s_lo.v, s_lo.v, shift_pi_mult_den, MPFR_RNDD);
        mpfr_mul_d(s_hi.v, pi_hi.v, shift_pi_mult_num, MPFR_RNDU);
        mpfr_div_d(s_hi.v, s_hi.v, shift_pi_mult_den, MPFR_RNDU);
    } else {
        mpfr_mul_d(s_lo.v, pi_hi.v, shift_pi_mult_num, MPFR_RNDD);
        mpfr_div_d(s_lo.v, s_lo.v, shift_pi_mult_den, MPFR_RNDD);
        mpfr_mul_d(s_hi.v, pi_lo.v, shift_pi_mult_num, MPFR_RNDU);
        mpfr_div_d(s_hi.v, s_hi.v, shift_pi_mult_den, MPFR_RNDU);
    }

    MpfrVar p_lo(prec), p_hi(prec);
    mpfr_mul_d(p_lo.v, pi_lo.v, period_pi_mult, MPFR_RNDD);
    mpfr_mul_d(p_hi.v, pi_hi.v, period_pi_mult, MPFR_RNDU);

    MpfrVar num_lo(prec), u_lo(prec);
    mpfr_sub(num_lo.v, ma.v, s_hi.v, MPFR_RNDD);
    if (mpfr_sgn(num_lo.v) >= 0) {
        mpfr_div(u_lo.v, num_lo.v, p_hi.v, MPFR_RNDD);
    } else {
        mpfr_div(u_lo.v, num_lo.v, p_lo.v, MPFR_RNDD);
    }

    MpfrVar num_hi(prec), u_hi(prec);
    mpfr_sub(num_hi.v, mb.v, s_lo.v, MPFR_RNDU);
    if (mpfr_sgn(num_hi.v) >= 0) {
        mpfr_div(u_hi.v, num_hi.v, p_lo.v, MPFR_RNDU);
    } else {
        mpfr_div(u_hi.v, num_hi.v, p_hi.v, MPFR_RNDU);
    }

    MpfrVar k_min(prec), k_max(prec);
    mpfr_ceil(k_min.v, u_lo.v);
    mpfr_floor(k_max.v, u_hi.v);

    return mpfr_cmp(k_min.v, k_max.v) <= 0;
}

template<typename T>
struct RoundingGuard {
    RoundingGuard() noexcept = default;
    ~RoundingGuard() {
        SetRounding<T>(FE_TONEAREST);
    }
    RoundingGuard(const RoundingGuard&) = delete;
    RoundingGuard& operator=(const RoundingGuard&) = delete;
};

}  // namespace detail

template<typename T>
class Interval {
private:
    inline static IAPrecision precision =
        std::is_same_v<T, mpfr::mpreal>
            ? MPREAL_PREC
            : (std::is_same_v<T, long double>
                   ? LONGDOUBLE_PREC
                   : (std::is_same_v<T, double> ? DOUBLE_PREC : FLOAT_PREC));
    inline static IAOutDigits outdigits =
        std::is_same_v<T, float>
            ? FLOAT_DIGITS
            : (std::is_same_v<T, double> ? DOUBLE_DIGITS : LONGDOUBLE_DIGITS);

public:
    inline static IAMode mode = PINT_MODE;
    T a;
    T b;

    Interval() : a(static_cast<T>(0)), b(static_cast<T>(0)) {}
    explicit Interval(T point)
        : a(detail::normalize_zero(point)), b(detail::normalize_zero(point)) {}
    Interval(const Interval& copy) = default;
    Interval(T a_in, T b_in)
        : a(detail::normalize_zero(std::move(a_in))),
          b(detail::normalize_zero(std::move(b_in))) {}
    ~Interval() = default;

    Interval& operator=(const Interval<T>& i) = default;

    Interval operator+() const { return *this; }
    Interval operator-() const {
        return Interval(detail::normalize_zero(-b), detail::normalize_zero(-a));
    }

    Interval operator+(const Interval<T>& i) const;
    Interval operator-(const Interval<T>& i) const;
    Interval operator*(const Interval<T>& i) const;
    Interval operator/(const Interval<T>& i) const;

    bool operator==(const Interval<T>& i) const { return a == i.a && b == i.b; }
    bool operator!=(const Interval<T>& i) const { return !(*this == i); }

    Interval Projection() const;
    Interval Opposite() const;
    Interval Dual() const;
    Interval Inverse() const;
    T Mid() const;
    T GetWidth() const;

    static void Initialize();
    static Interval<T> ISqr2();
    static Interval<T> ISqr3();
    static Interval<T> IPi();
    static void SetMode(IAMode m) { mode = m; }
    static IAMode GetMode() { return mode; }
    static void SetPrecision(IAPrecision p);
    static IAPrecision GetPrecision() { return precision; }
    static void SetOutDigits(IAOutDigits o) { outdigits = o; }
    static IAOutDigits GetOutDigits() { return outdigits; }
    static T GetEpsilon() { return std::numeric_limits<T>::epsilon(); }

    void IEndsToStrings(std::string& left, std::string& right) const;
};

template<typename T>
inline int SetRounding(int rounding) {
    std::fesetround(rounding);
    return rounding;
}

template<>
inline int SetRounding<mpfr::mpreal>(int rounding) {
    if (rounding == FE_UPWARD) {
        mpfr::mpreal::set_default_rnd(MPFR_RNDU);
    } else if (rounding == FE_DOWNWARD) {
        mpfr::mpreal::set_default_rnd(MPFR_RNDD);
    } else {
        mpfr::mpreal::set_default_rnd(MPFR_RNDN);
    }
    return rounding;
}

template<typename T>
inline void Interval<T>::SetPrecision(IAPrecision p) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        mpfr::mpreal::set_default_prec(static_cast<mpfr_prec_t>(p));
    }
    precision = p;
}

template<typename T>
inline void Interval<T>::Initialize() {
    if constexpr (std::is_same_v<T, long double>) {
        SetPrecision(LONGDOUBLE_PREC);
        SetOutDigits(LONGDOUBLE_DIGITS);
    } else if constexpr (std::is_same_v<T, double>) {
        SetPrecision(DOUBLE_PREC);
        SetOutDigits(DOUBLE_DIGITS);
    } else if constexpr (std::is_same_v<T, float>) {
        SetPrecision(FLOAT_PREC);
        SetOutDigits(FLOAT_DIGITS);
    } else if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        SetPrecision(MPREAL_PREC);
        SetOutDigits(LONGDOUBLE_DIGITS);
    }
}

template<typename T>
inline Interval<T> IntRead(const std::string& sa) {
    std::string_view trimmed = detail::trim_ascii(sa);
    if (!detail::is_valid_decimal_literal(trimmed)) {
        throw std::invalid_argument("Invalid numeric string: '" + sa + "'");
    }

    std::string owned(trimmed);
    mpfr_prec_t prec = detail::kWorkPrec;
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        prec = std::max<mpfr_prec_t>(
            mpfr::mpreal::get_default_prec(),
            static_cast<mpfr_prec_t>(Interval<T>::GetPrecision()));
    }

    detail::MpfrVar lo_mp(prec), hi_mp(prec);
    char* end_lo = nullptr;
    mpfr_strtofr(lo_mp.v, owned.c_str(), &end_lo, 10, MPFR_RNDD);
    if (end_lo != owned.c_str() + owned.size()) {
        throw std::invalid_argument("Trailing characters in numeric string: '" + sa + "'");
    }

    char* end_hi = nullptr;
    mpfr_strtofr(hi_mp.v, owned.c_str(), &end_hi, 10, MPFR_RNDU);
    if (end_hi != owned.c_str() + owned.size()) {
        throw std::invalid_argument("Trailing characters in numeric string: '" + sa + "'");
    }

    T le = detail::from_mpfr<T>(lo_mp.v, MPFR_RNDD, "IntRead");
    T re = detail::from_mpfr<T>(hi_mp.v, MPFR_RNDU, "IntRead");
    if (le > re) {
        le = re;
    }
    return Interval<T>(le, re);
}

template<typename T>
inline T LeftRead(const std::string& sa) {
    return IntRead<T>(sa).a;
}

template<typename T>
inline T RightRead(const std::string& sa) {
    return IntRead<T>(sa).b;
}

template<typename T>
inline void Interval<T>::IEndsToStrings(std::string& left, std::string& right) const {
    left = detail::format_endpoint(this->a, static_cast<int>(outdigits), MPFR_RNDD);
    right = detail::format_endpoint(this->b, static_cast<int>(outdigits), MPFR_RNDU);
}

template<typename T>
inline Interval<T> Interval<T>::Projection() const {
    if (a > b) {
        return Interval<T>(b, a);
    }
    return *this;
}

template<typename T>
inline Interval<T> Interval<T>::Opposite() const {
    return Interval<T>(detail::normalize_zero(-a), detail::normalize_zero(-b));
}

template<typename T>
inline Interval<T> Interval<T>::Dual() const {
    return Interval<T>(b, a);
}

template<typename T>
inline Interval<T> Interval<T>::Inverse() const {
    Interval<T> one(static_cast<T>(1), static_cast<T>(1));
    if (mode == DINT_MODE) {
        return DIDiv(one, *this);
    }
    return IDiv(one, *this);
}

template<typename T>
inline T Interval<T>::Mid() const {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_TONEAREST);
        mpfr::mpreal mid = (a + b) * static_cast<long double>(0.5L);
        return mid;
    } else {
        T mid = (a * static_cast<T>(0.5)) + (b * static_cast<T>(0.5));
        if (!std::isfinite(mid)) {
            return a;
        }
        if (a <= b) {
            mid = std::clamp(mid, a, b);
        }
        return detail::normalize_zero(mid);
    }
}

template<typename T>
inline T Interval<T>::GetWidth() const {
    if (mode == DINT_MODE) {
        return DIntWidth(*this);
    }
    return IntWidth(*this);
}

template<typename T>
inline Interval<T> Interval<T>::ISqr2() {
    return Interval<T>(
        LeftRead<T>("1.4142135623730950488016887"),
        RightRead<T>("1.4142135623730950488016887"));
}

template<typename T>
inline Interval<T> Interval<T>::ISqr3() {
    return Interval<T>(
        LeftRead<T>("1.7320508075688772935274463"),
        RightRead<T>("1.7320508075688772935274463"));
}

template<typename T>
inline Interval<T> Interval<T>::IPi() {
    detail::MpfrVar lo_mp(detail::kWorkPrec), hi_mp(detail::kWorkPrec);
    mpfr_const_pi(lo_mp.v, MPFR_RNDD);
    mpfr_const_pi(hi_mp.v, MPFR_RNDU);
    return Interval<T>(
        detail::from_mpfr<T>(lo_mp.v, MPFR_RNDD, "IPi"),
        detail::from_mpfr<T>(hi_mp.v, MPFR_RNDU, "IPi"));
}

template<typename T>
inline T IntWidth(const Interval<T>& x) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_UPWARD);
        T w = x.b - x.a;
        return w;
    } else {
        detail::MpfrVar ma(detail::load_prec_for(x.a)), mb(detail::load_prec_for(x.b));
        detail::to_mpfr(ma.v, x.a);
        detail::to_mpfr(mb.v, x.b);
        detail::MpfrVar w(detail::kWorkPrec);
        mpfr_sub(w.v, mb.v, ma.v, MPFR_RNDU);
        return detail::from_mpfr<T>(w.v, MPFR_RNDU, "IntWidth");
    }
}

template<typename T>
inline T DIntWidth(const Interval<T>& x) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_UPWARD);
        T w1 = detail::abs_val(x.b - x.a);
        SetRounding<T>(FE_DOWNWARD);
        T w2 = detail::abs_val(x.b - x.a);
        return (w1 > w2) ? w1 : w2;
    } else {
        detail::MpfrVar ma(detail::load_prec_for(x.a)), mb(detail::load_prec_for(x.b));
        detail::to_mpfr(ma.v, x.a);
        detail::to_mpfr(mb.v, x.b);
        detail::MpfrVar w(detail::kWorkPrec);
        mpfr_sub(w.v, mb.v, ma.v, MPFR_RNDU);
        T w1 = detail::abs_val(detail::from_mpfr<T>(w.v, MPFR_RNDU, "DIntWidth"));
        mpfr_sub(w.v, mb.v, ma.v, MPFR_RNDD);
        T w2 = detail::abs_val(detail::from_mpfr<T>(w.v, MPFR_RNDD, "DIntWidth"));
        return (w1 > w2) ? w1 : w2;
    }
}

template<typename T>
inline Interval<T> IAdd(const Interval<T>& x, const Interval<T>& y) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_DOWNWARD);
        T lo = x.a + y.a;
        SetRounding<T>(FE_UPWARD);
        T hi = x.b + y.b;
        return Interval<T>(lo, hi);
    } else {
        detail::MpfrVar ax(detail::load_prec_for(x.a)), bx(detail::load_prec_for(x.b));
        detail::MpfrVar ay(detail::load_prec_for(y.a)), by(detail::load_prec_for(y.b));
        detail::to_mpfr(ax.v, x.a);
        detail::to_mpfr(bx.v, x.b);
        detail::to_mpfr(ay.v, y.a);
        detail::to_mpfr(by.v, y.b);
        detail::MpfrVar rlo(detail::kWorkPrec), rhi(detail::kWorkPrec);
        mpfr_add(rlo.v, ax.v, ay.v, MPFR_RNDD);
        mpfr_add(rhi.v, bx.v, by.v, MPFR_RNDU);
        return Interval<T>(
            detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "IAdd"),
            detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "IAdd"));
    }
}

template<typename T>
inline Interval<T> ISub(const Interval<T>& x, const Interval<T>& y) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_DOWNWARD);
        T lo = x.a - y.b;
        SetRounding<T>(FE_UPWARD);
        T hi = x.b - y.a;
        return Interval<T>(lo, hi);
    } else {
        detail::MpfrVar ax(detail::load_prec_for(x.a)), bx(detail::load_prec_for(x.b));
        detail::MpfrVar ay(detail::load_prec_for(y.a)), by(detail::load_prec_for(y.b));
        detail::to_mpfr(ax.v, x.a);
        detail::to_mpfr(bx.v, x.b);
        detail::to_mpfr(ay.v, y.a);
        detail::to_mpfr(by.v, y.b);
        detail::MpfrVar rlo(detail::kWorkPrec), rhi(detail::kWorkPrec);
        mpfr_sub(rlo.v, ax.v, by.v, MPFR_RNDD);
        mpfr_sub(rhi.v, bx.v, ay.v, MPFR_RNDU);
        return Interval<T>(
            detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "ISub"),
            detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "ISub"));
    }
}

template<typename T>
inline Interval<T> IMul(const Interval<T>& x, const Interval<T>& y) {
    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_DOWNWARD);
        T x1y1 = x.a * y.a;
        T x1y2 = x.a * y.b;
        T x2y1 = x.b * y.a;
        T x2y2 = x.b * y.b;
        T lo = std::min({x1y1, x1y2, x2y1, x2y2});

        SetRounding<T>(FE_UPWARD);
        x1y1 = x.a * y.a;
        x1y2 = x.a * y.b;
        x2y1 = x.b * y.a;
        x2y2 = x.b * y.b;
        T hi = std::max({x1y1, x1y2, x2y1, x2y2});
        return Interval<T>(lo, hi);
    } else {
        detail::MpfrVar ax(detail::load_prec_for(x.a)), bx(detail::load_prec_for(x.b));
        detail::MpfrVar ay(detail::load_prec_for(y.a)), by(detail::load_prec_for(y.b));
        detail::to_mpfr(ax.v, x.a);
        detail::to_mpfr(bx.v, x.b);
        detail::to_mpfr(ay.v, y.a);
        detail::to_mpfr(by.v, y.b);

        detail::MpfrVar p1(detail::kWorkPrec), p2(detail::kWorkPrec),
                        p3(detail::kWorkPrec), p4(detail::kWorkPrec);

        mpfr_mul(p1.v, ax.v, ay.v, MPFR_RNDD);
        mpfr_mul(p2.v, ax.v, by.v, MPFR_RNDD);
        mpfr_mul(p3.v, bx.v, ay.v, MPFR_RNDD);
        mpfr_mul(p4.v, bx.v, by.v, MPFR_RNDD);
        T lo = std::min({
            detail::from_mpfr<T>(p1.v, MPFR_RNDD, "IMul"),
            detail::from_mpfr<T>(p2.v, MPFR_RNDD, "IMul"),
            detail::from_mpfr<T>(p3.v, MPFR_RNDD, "IMul"),
            detail::from_mpfr<T>(p4.v, MPFR_RNDD, "IMul")
        });

        mpfr_mul(p1.v, ax.v, ay.v, MPFR_RNDU);
        mpfr_mul(p2.v, ax.v, by.v, MPFR_RNDU);
        mpfr_mul(p3.v, bx.v, ay.v, MPFR_RNDU);
        mpfr_mul(p4.v, bx.v, by.v, MPFR_RNDU);
        T hi = std::max({
            detail::from_mpfr<T>(p1.v, MPFR_RNDU, "IMul"),
            detail::from_mpfr<T>(p2.v, MPFR_RNDU, "IMul"),
            detail::from_mpfr<T>(p3.v, MPFR_RNDU, "IMul"),
            detail::from_mpfr<T>(p4.v, MPFR_RNDU, "IMul")
        });
        return Interval<T>(lo, hi);
    }
}

template<typename T>
inline Interval<T> IDiv(const Interval<T>& x, const Interval<T>& y) {
    if ((y.a <= static_cast<T>(0)) && (y.b >= static_cast<T>(0))) {
        throw std::runtime_error("Division by an interval containing 0.");
    }

    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_DOWNWARD);
        T q1 = x.a / y.a;
        T q2 = x.a / y.b;
        T q3 = x.b / y.a;
        T q4 = x.b / y.b;
        T lo = std::min({q1, q2, q3, q4});

        SetRounding<T>(FE_UPWARD);
        q1 = x.a / y.a;
        q2 = x.a / y.b;
        q3 = x.b / y.a;
        q4 = x.b / y.b;
        T hi = std::max({q1, q2, q3, q4});
        return Interval<T>(lo, hi);
    } else {
        detail::MpfrVar ax(detail::load_prec_for(x.a)), bx(detail::load_prec_for(x.b));
        detail::MpfrVar ay(detail::load_prec_for(y.a)), by(detail::load_prec_for(y.b));
        detail::to_mpfr(ax.v, x.a);
        detail::to_mpfr(bx.v, x.b);
        detail::to_mpfr(ay.v, y.a);
        detail::to_mpfr(by.v, y.b);

        detail::MpfrVar q1(detail::kWorkPrec), q2(detail::kWorkPrec),
                        q3(detail::kWorkPrec), q4(detail::kWorkPrec);

        mpfr_div(q1.v, ax.v, ay.v, MPFR_RNDD);
        mpfr_div(q2.v, ax.v, by.v, MPFR_RNDD);
        mpfr_div(q3.v, bx.v, ay.v, MPFR_RNDD);
        mpfr_div(q4.v, bx.v, by.v, MPFR_RNDD);
        T lo = std::min({
            detail::from_mpfr<T>(q1.v, MPFR_RNDD, "IDiv"),
            detail::from_mpfr<T>(q2.v, MPFR_RNDD, "IDiv"),
            detail::from_mpfr<T>(q3.v, MPFR_RNDD, "IDiv"),
            detail::from_mpfr<T>(q4.v, MPFR_RNDD, "IDiv")
        });

        mpfr_div(q1.v, ax.v, ay.v, MPFR_RNDU);
        mpfr_div(q2.v, ax.v, by.v, MPFR_RNDU);
        mpfr_div(q3.v, bx.v, ay.v, MPFR_RNDU);
        mpfr_div(q4.v, bx.v, by.v, MPFR_RNDU);
        T hi = std::max({
            detail::from_mpfr<T>(q1.v, MPFR_RNDU, "IDiv"),
            detail::from_mpfr<T>(q2.v, MPFR_RNDU, "IDiv"),
            detail::from_mpfr<T>(q3.v, MPFR_RNDU, "IDiv"),
            detail::from_mpfr<T>(q4.v, MPFR_RNDU, "IDiv")
        });
        return Interval<T>(lo, hi);
    }
}

template<typename T>
inline Interval<T> DIAdd(const Interval<T>& x, const Interval<T>& y) {
    if ((x.a <= x.b) && (y.a <= y.b)) {
        return IAdd<T>(x, y);
    }
    detail::RoundingGuard<T> guard;
    Interval<T> z1, z2;
    SetRounding<T>(FE_DOWNWARD);
    z1.a = x.a + y.a;
    z2.b = x.b + y.b;
    SetRounding<T>(FE_UPWARD);
    z1.b = x.b + y.b;
    z2.a = x.a + y.a;
    SetRounding<T>(FE_TONEAREST);
    return (z1.GetWidth() >= z2.GetWidth()) ? z1 : z2;
}

template<typename T>
inline Interval<T> DISub(const Interval<T>& x, const Interval<T>& y) {
    if ((x.a <= x.b) && (y.a <= y.b)) {
        return ISub<T>(x, y);
    }
    detail::RoundingGuard<T> guard;
    Interval<T> z1, z2;
    SetRounding<T>(FE_DOWNWARD);
    z1.a = x.a - y.b;
    z2.b = x.b - y.a;
    SetRounding<T>(FE_UPWARD);
    z1.b = x.b - y.a;
    z2.a = x.a - y.b;
    SetRounding<T>(FE_TONEAREST);
    return (z1.GetWidth() >= z2.GetWidth()) ? z1 : z2;
}

template<typename T>
inline Interval<T> DIMul(const Interval<T>& x, const Interval<T>& y) {
    if ((x.a <= x.b) && (y.a <= y.b)) {
        return IMul<T>(x, y);
    }

    detail::RoundingGuard<T> guard;
    Interval<T> z1, z2, r;
    const T zero_val = static_cast<T>(0);
    const bool xn = (x.a < zero_val) && (x.b < zero_val);
    const bool xp = (x.a > zero_val) && (x.b > zero_val);
    const bool yn = (y.a < zero_val) && (y.b < zero_val);
    const bool yp = (y.a > zero_val) && (y.b > zero_val);
    bool is_zero = false;

    if ((xn || xp) && (yn || yp)) {
        if (xp && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.a;
            z2.b = x.b * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.b;
            z2.a = x.a * y.a;
        } else if (xp && yn) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.a;
            z2.b = x.a * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.b;
            z2.a = x.b * y.a;
        } else if (xn && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.b;
            z2.b = x.b * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.a;
            z2.a = x.a * y.b;
        } else {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.b;
            z2.b = x.a * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.a;
            z2.a = x.b * y.b;
        }
    } else if ((xn || xp) && (((y.a <= zero_val) && (y.b >= zero_val)) || ((y.a >= zero_val) && (y.b <= zero_val)))) {
        if (xp && (y.a <= y.b)) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.a;
            z2.b = x.b * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.b;
            z2.a = x.b * y.a;
        } else if (xp && (y.a > y.b)) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.a;
            z2.b = x.a * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.b;
            z2.a = x.a * y.a;
        } else if (xn && (y.a <= y.b)) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.b;
            z2.b = x.a * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.a;
            z2.a = x.a * y.b;
        } else {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.b;
            z2.b = x.b * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.a;
            z2.a = x.b * y.b;
        }
    } else if ((((x.a <= zero_val) && (x.b >= zero_val)) || ((x.a >= zero_val) && (x.b <= zero_val))) && (yn || yp)) {
        if ((x.a <= x.b) && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.b;
            z2.b = x.b * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.b;
            z2.a = x.a * y.b;
        } else if ((x.a <= zero_val) && yn) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.a;
            z2.b = x.a * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.a;
            z2.a = x.b * y.a;
        } else if ((x.a > x.b) && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a * y.a;
            z2.b = x.b * y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b * y.a;
            z2.a = x.a * y.a;
        } else {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b * y.b;
            z2.b = x.a * y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a * y.b;
            z2.a = x.b * y.b;
        }
    } else if ((x.a >= zero_val) && (x.b <= zero_val) && (y.a >= zero_val) && (y.b <= zero_val)) {
        SetRounding<T>(FE_DOWNWARD);
        z1.a = x.a * y.a;
        T z = x.b * y.b;
        if (z1.a < z) z1.a = z;
        z2.b = x.a * y.b;
        z = x.b * y.a;
        if (z < z2.b) z2.b = z;

        SetRounding<T>(FE_UPWARD);
        z1.b = x.a * y.b;
        z = x.b * y.a;
        if (z < z1.b) z1.b = z;
        z2.a = x.a * y.a;
        z = x.b * y.b;
        if (z2.a < z) z2.a = z;
    } else {
        is_zero = true;
    }

    SetRounding<T>(FE_TONEAREST);
    if (is_zero) {
        r = Interval<T>(zero_val, zero_val);
    } else if (z1.GetWidth() >= z2.GetWidth()) {
        r = z1;
    } else {
        r = z2;
    }
    return r;
}

template<typename T>
inline Interval<T> DIDiv(const Interval<T>& x, const Interval<T>& y) {
    if ((x.a <= x.b) && (y.a <= y.b)) {
        return IDiv<T>(x, y);
    }

    detail::RoundingGuard<T> guard;
    Interval<T> z1, z2;
    const T zero_val = static_cast<T>(0);
    const bool xn = (x.a < zero_val) && (x.b < zero_val);
    const bool xp = (x.a > zero_val) && (x.b > zero_val);
    const bool yn = (y.a < zero_val) && (y.b < zero_val);
    const bool yp = (y.a > zero_val) && (y.b > zero_val);
    bool div_by_zero = false;

    if ((xn || xp) && (yn || yp)) {
        if (xp && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a / y.b;
            z2.b = x.b / y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b / y.a;
            z2.a = x.a / y.b;
        } else if (xp && yn) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b / y.b;
            z2.b = x.a / y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a / y.a;
            z2.a = x.b / y.b;
        } else if (xn && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a / y.a;
            z2.b = x.b / y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b / y.b;
            z2.a = x.a / y.a;
        } else {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b / y.a;
            z2.b = x.a / y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a / y.b;
            z2.a = x.b / y.a;
        }
    } else if ((((x.a <= zero_val) && (x.b >= zero_val)) || ((x.a >= zero_val) && (x.b <= zero_val))) && (yn || yp)) {
        if ((x.a <= x.b) && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a / y.a;
            z2.b = x.b / y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b / y.a;
            z2.a = x.a / y.a;
        } else if ((x.a <= x.b) && yn) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b / y.b;
            z2.b = x.a / y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a / y.b;
            z2.a = x.b / y.b;
        } else if ((x.a > x.b) && yp) {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.a / y.b;
            z2.b = x.b / y.b;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.b / y.b;
            z2.a = x.a / y.b;
        } else {
            SetRounding<T>(FE_DOWNWARD);
            z1.a = x.b / y.a;
            z2.b = x.a / y.a;
            SetRounding<T>(FE_UPWARD);
            z1.b = x.a / y.a;
            z2.a = x.b / y.a;
        }
    } else {
        div_by_zero = true;
    }

    SetRounding<T>(FE_TONEAREST);
    if (div_by_zero) {
        throw std::runtime_error("Division by an interval containing 0.");
    }
    return (z1.GetWidth() >= z2.GetWidth()) ? z1 : z2;
}

template<typename T>
inline Interval<T> ISin(const Interval<T>& x) {
    if (x.a > x.b) {
        throw std::invalid_argument("ISin: improper interval (a > b)");
    }
    const mpfr_prec_t prec = detail::trig_prec_for(x.a, x.b);
    const bool has_max = detail::contains_periodic_point(x.a, x.b, prec, 1.0, 2.0, 2.0);
    const bool has_min = detail::contains_periodic_point(x.a, x.b, prec, -1.0, 2.0, 2.0);

    const T neg_one = static_cast<T>(-1);
    const T pos_one = static_cast<T>(1);
    if (has_min && has_max) {
        return Interval<T>(neg_one, pos_one);
    }

    detail::MpfrVar ma(prec), mb(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);

    detail::MpfrVar sa_lo(prec), sb_lo(prec), sa_hi(prec), sb_hi(prec);
    mpfr_sin(sa_lo.v, ma.v, MPFR_RNDD);
    mpfr_sin(sb_lo.v, mb.v, MPFR_RNDD);
    mpfr_sin(sa_hi.v, ma.v, MPFR_RNDU);
    mpfr_sin(sb_hi.v, mb.v, MPFR_RNDU);

    T lo = has_min
        ? neg_one
        : std::min(
              detail::from_mpfr<T>(sa_lo.v, MPFR_RNDD, "ISin"),
              detail::from_mpfr<T>(sb_lo.v, MPFR_RNDD, "ISin"));
    T hi = has_max
        ? pos_one
        : std::max(
              detail::from_mpfr<T>(sa_hi.v, MPFR_RNDU, "ISin"),
              detail::from_mpfr<T>(sb_hi.v, MPFR_RNDU, "ISin"));

    if (lo < neg_one) lo = neg_one;
    if (hi > pos_one) hi = pos_one;
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> ICos(const Interval<T>& x) {
    if (x.a > x.b) {
        throw std::invalid_argument("ICos: improper interval (a > b)");
    }
    const mpfr_prec_t prec = detail::trig_prec_for(x.a, x.b);
    const bool has_max = detail::contains_periodic_point(x.a, x.b, prec, 0.0, 1.0, 2.0);
    const bool has_min = detail::contains_periodic_point(x.a, x.b, prec, 1.0, 1.0, 2.0);

    const T neg_one = static_cast<T>(-1);
    const T pos_one = static_cast<T>(1);
    if (has_min && has_max) {
        return Interval<T>(neg_one, pos_one);
    }

    detail::MpfrVar ma(prec), mb(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);

    detail::MpfrVar ca_lo(prec), cb_lo(prec), ca_hi(prec), cb_hi(prec);
    mpfr_cos(ca_lo.v, ma.v, MPFR_RNDD);
    mpfr_cos(cb_lo.v, mb.v, MPFR_RNDD);
    mpfr_cos(ca_hi.v, ma.v, MPFR_RNDU);
    mpfr_cos(cb_hi.v, mb.v, MPFR_RNDU);

    T lo = has_min
        ? neg_one
        : std::min(
              detail::from_mpfr<T>(ca_lo.v, MPFR_RNDD, "ICos"),
              detail::from_mpfr<T>(cb_lo.v, MPFR_RNDD, "ICos"));
    T hi = has_max
        ? pos_one
        : std::max(
              detail::from_mpfr<T>(ca_hi.v, MPFR_RNDU, "ICos"),
              detail::from_mpfr<T>(cb_hi.v, MPFR_RNDU, "ICos"));

    if (lo < neg_one) lo = neg_one;
    if (hi > pos_one) hi = pos_one;
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> ITan(const Interval<T>& x) {
    if (x.a > x.b) {
        throw std::invalid_argument("ITan: improper interval (a > b)");
    }
    const mpfr_prec_t prec = detail::trig_prec_for(x.a, x.b);
    if (detail::contains_periodic_point(x.a, x.b, prec, 1.0, 2.0, 1.0)) {
        throw std::domain_error("ITan: interval contains a tangent pole (pi/2 + k*pi)");
    }

    detail::MpfrVar ma(prec), mb(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);

    detail::MpfrVar rlo(prec), rhi(prec);
    mpfr_tan(rlo.v, ma.v, MPFR_RNDD);
    mpfr_tan(rhi.v, mb.v, MPFR_RNDU);
    T lo = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "ITan");
    T hi = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "ITan");
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> IExp(const Interval<T>& x) {
    if (x.a > x.b) {
        throw std::invalid_argument("IExp: improper interval (a > b)");
    }
    mpfr_prec_t prec = std::max(detail::kWorkPrec, std::max(detail::load_prec_for(x.a), detail::load_prec_for(x.b)));
    detail::MpfrVar ma(prec), mb(prec), rlo(prec), rhi(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);
    mpfr_exp(rlo.v, ma.v, MPFR_RNDD);
    mpfr_exp(rhi.v, mb.v, MPFR_RNDU);
    T lo = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "IExp");
    T hi = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "IExp");
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> ILn(const Interval<T>& x) {
    if (x.a > x.b) {
        throw std::invalid_argument("ILn: improper interval (a > b)");
    }
    if (x.a <= static_cast<T>(0)) {
        throw std::domain_error("ILn: interval must be strictly positive");
    }
    mpfr_prec_t prec = std::max(detail::kWorkPrec, std::max(detail::load_prec_for(x.a), detail::load_prec_for(x.b)));
    detail::MpfrVar ma(prec), mb(prec), rlo(prec), rhi(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);
    mpfr_log(rlo.v, ma.v, MPFR_RNDD);
    mpfr_log(rhi.v, mb.v, MPFR_RNDU);
    T lo = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "ILn");
    T hi = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "ILn");
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> ILog(const Interval<T>& x) {
    return ILn(x);
}

template<typename T>
inline Interval<T> DISin(const Interval<T>& x) {
    if (x.a <= x.b) {
        return ISin(x);
    }
    return ISin(x.Dual()).Dual();
}

template<typename T>
inline Interval<T> DICos(const Interval<T>& x) {
    if (x.a <= x.b) {
        return ICos(x);
    }
    return ICos(x.Dual()).Dual();
}

template<typename T>
inline Interval<T> DIExp(const Interval<T>& x) {
    if (x.a <= x.b) {
        return IExp(x);
    }
    return IExp(x.Dual()).Dual();
}

template<typename T>
inline Interval<T> ISqr(const Interval<T>& x, int& st) {
    Interval<T> r(static_cast<T>(0), static_cast<T>(0));
    if (x.a > x.b) {
        st = 1;
        return r;
    }
    st = 0;
    const T zero_val = static_cast<T>(0);
    T minx = zero_val;
    if ((x.a <= zero_val) && (x.b >= zero_val)) {
        minx = zero_val;
    } else if (x.a > zero_val) {
        minx = x.a;
    } else {
        minx = x.b;
    }

    T abs_a = detail::abs_val(x.a);
    T abs_b = detail::abs_val(x.b);
    T maxx = (abs_a > abs_b) ? abs_a : abs_b;

    if constexpr (std::is_same_v<T, mpfr::mpreal>) {
        detail::RoundingGuard<T> guard;
        SetRounding<T>(FE_DOWNWARD);
        r.a = minx * minx;
        SetRounding<T>(FE_UPWARD);
        r.b = maxx * maxx;
    } else {
        detail::MpfrVar mmin(detail::load_prec_for(minx)), mmax(detail::load_prec_for(maxx));
        detail::to_mpfr(mmin.v, minx);
        detail::to_mpfr(mmax.v, maxx);
        detail::MpfrVar rlo(detail::kWorkPrec), rhi(detail::kWorkPrec);
        mpfr_mul(rlo.v, mmin.v, mmin.v, MPFR_RNDD);
        mpfr_mul(rhi.v, mmax.v, mmax.v, MPFR_RNDU);
        r.a = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "ISqr");
        r.b = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "ISqr");
    }
    return r;
}

template<typename T>
inline Interval<T> ISqr(const Interval<T>& x) {
    int st = 0;
    Interval<T> r = ISqr(x, st);
    if (st != 0) {
        throw std::invalid_argument("ISqr: improper interval (a > b)");
    }
    return r;
}

template<typename T>
inline Interval<T> DISqr(const Interval<T>& x) {
    if (x.a <= x.b) {
        return ISqr(x);
    }
    return ISqr(x.Dual()).Dual();
}

template<typename T>
inline Interval<T> ISqrt(const Interval<T>& x, int& st) {
    Interval<T> r(static_cast<T>(0), static_cast<T>(0));
    if (x.a > x.b) {
        st = 1;
        return r;
    }
    if (x.a < static_cast<T>(0)) {
        st = 2;
        return r;
    }
    st = 0;

    mpfr_prec_t prec = std::max(detail::kWorkPrec, std::max(detail::load_prec_for(x.a), detail::load_prec_for(x.b)));
    detail::MpfrVar ma(prec), mb(prec), rlo(prec), rhi(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);
    mpfr_sqrt(rlo.v, ma.v, MPFR_RNDD);
    mpfr_sqrt(rhi.v, mb.v, MPFR_RNDU);
    r.a = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "ISqrt");
    r.b = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "ISqrt");
    return r;
}

template<typename T>
inline Interval<T> ISqrt(const Interval<T>& x) {
    int st = 0;
    Interval<T> r = ISqrt(x, st);
    if (st == 1) {
        throw std::invalid_argument("ISqrt: improper interval (a > b)");
    }
    if (st == 2) {
        throw std::domain_error("ISqrt: interval contains negative values");
    }
    return r;
}

template<typename T>
inline Interval<T> IPow(const Interval<T>& x, int exponent) {
    if (x.a > x.b) {
        throw std::invalid_argument("IPow: improper interval (a > b)");
    }
    const T zero_val = static_cast<T>(0);
    const T one_val = static_cast<T>(1);
    if (exponent == 0) {
        return Interval<T>(one_val, one_val);
    }
    if (exponent < 0 && x.a <= zero_val && x.b >= zero_val) {
        throw std::runtime_error("Negative integer power of interval containing zero.");
    }

    const bool even = (exponent % 2) == 0;
    mpfr_prec_t prec = std::max(detail::kWorkPrec, std::max(detail::load_prec_for(x.a), detail::load_prec_for(x.b)));
    detail::MpfrVar ma(prec), mb(prec), rlo(prec), rhi(prec);
    detail::to_mpfr(ma.v, x.a);
    detail::to_mpfr(mb.v, x.b);

    if (exponent > 0) {
        const unsigned long p = static_cast<unsigned long>(exponent);
        if (!even) {
            mpfr_pow_ui(rlo.v, ma.v, p, MPFR_RNDD);
            mpfr_pow_ui(rhi.v, mb.v, p, MPFR_RNDU);
        } else if (x.a <= zero_val && x.b >= zero_val) {
            T mag = std::max(detail::abs_val(x.a), detail::abs_val(x.b));
            detail::MpfrVar mmag(prec);
            detail::to_mpfr(mmag.v, mag);
            mpfr_pow_ui(rhi.v, mmag.v, p, MPFR_RNDU);
            return Interval<T>(zero_val, detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "IPow"));
        } else if (x.a > zero_val) {
            mpfr_pow_ui(rlo.v, ma.v, p, MPFR_RNDD);
            mpfr_pow_ui(rhi.v, mb.v, p, MPFR_RNDU);
        } else {
            mpfr_pow_ui(rlo.v, mb.v, p, MPFR_RNDD);
            mpfr_pow_ui(rhi.v, ma.v, p, MPFR_RNDU);
        }
        T lo = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "IPow");
        T hi = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "IPow");
        if (lo > hi) lo = hi;
        return Interval<T>(lo, hi);
    }

    const long p_neg = static_cast<long>(exponent);
    if (!even) {
        mpfr_pow_si(rlo.v, mb.v, p_neg, MPFR_RNDD);
        mpfr_pow_si(rhi.v, ma.v, p_neg, MPFR_RNDU);
    } else {
        T abs_a = detail::abs_val(x.a);
        T abs_b = detail::abs_val(x.b);
        T mig = std::min(abs_a, abs_b);
        T mag = std::max(abs_a, abs_b);
        detail::MpfrVar mmig(prec), mmag(prec);
        detail::to_mpfr(mmig.v, mig);
        detail::to_mpfr(mmag.v, mag);
        mpfr_pow_si(rlo.v, mmag.v, p_neg, MPFR_RNDD);
        mpfr_pow_si(rhi.v, mmig.v, p_neg, MPFR_RNDU);
    }
    T lo = detail::from_mpfr<T>(rlo.v, MPFR_RNDD, "IPow");
    T hi = detail::from_mpfr<T>(rhi.v, MPFR_RNDU, "IPow");
    if (lo > hi) lo = hi;
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> Hull(const Interval<T>& x, const Interval<T>& y) {
    T lo = std::min({x.a, x.b, y.a, y.b});
    T hi = std::max({x.a, x.b, y.a, y.b});
    return Interval<T>(lo, hi);
}

template<typename T>
inline Interval<T> IAbs(const Interval<T>& x) {
    const T zero_val = static_cast<T>(0);
    if (x.a > x.b) {
        return IAbs(x.Dual()).Dual();
    }
    if (x.a >= zero_val) {
        return x;
    }
    if (x.b <= zero_val) {
        return Interval<T>(detail::normalize_zero(-x.b), detail::normalize_zero(-x.a));
    }
    T abs_a = detail::abs_val(x.a);
    T abs_b = detail::abs_val(x.b);
    return Interval<T>(zero_val, (abs_a > abs_b) ? abs_a : abs_b);
}

template<typename T>
inline Interval<T> Interval<T>::operator+(const Interval<T>& y) const {
    return (mode == DINT_MODE) ? DIAdd<T>(*this, y) : IAdd<T>(*this, y);
}

template<typename T>
inline Interval<T> Interval<T>::operator-(const Interval<T>& y) const {
    return (mode == DINT_MODE) ? DISub<T>(*this, y) : ISub<T>(*this, y);
}

template<typename T>
inline Interval<T> Interval<T>::operator*(const Interval<T>& y) const {
    return (mode == DINT_MODE) ? DIMul<T>(*this, y) : IMul<T>(*this, y);
}

template<typename T>
inline Interval<T> Interval<T>::operator/(const Interval<T>& y) const {
    return (mode == DINT_MODE) ? DIDiv<T>(*this, y) : IDiv<T>(*this, y);
}

template<typename T, typename Scalar,
         typename = std::enable_if_t<std::is_arithmetic_v<Scalar>>>
inline Interval<T> operator*(Scalar s, const Interval<T>& y) {
    T val = static_cast<T>(s);
    Interval<T> x(val, val);
    return (Interval<T>::mode == DINT_MODE) ? DIMul<T>(x, y) : IMul<T>(x, y);
}

template<typename T, typename Scalar,
         typename = std::enable_if_t<std::is_arithmetic_v<Scalar>>>
inline Interval<T> operator*(const Interval<T>& y, Scalar s) {
    T val = static_cast<T>(s);
    Interval<T> x(val, val);
    return (Interval<T>::mode == DINT_MODE) ? DIMul<T>(y, x) : IMul<T>(y, x);
}

} /* namespace interval_arithmetic */

#endif /* INTERVAL_H_ */
