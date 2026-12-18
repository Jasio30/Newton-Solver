#include "newton/interval.hpp"

#include <mpfr.h>

#include <algorithm>
#include <cctype>
#include <cfloat>
#include <cmath>
#include <string>

namespace newton {

namespace {

constexpr mpfr_prec_t kDefaultWorkPrec = 256;

long double normalize_zero(long double v) noexcept {
    return (v == 0.0L) ? 0.0L : v;
}

class MpfrVal {
public:
    explicit MpfrVal(mpfr_prec_t prec = kDefaultWorkPrec) {
        mpfr_init2(val_, prec);
    }

    ~MpfrVal() {
        mpfr_clear(val_);
    }

    MpfrVal(const MpfrVal&) = delete;
    MpfrVal& operator=(const MpfrVal&) = delete;

    mpfr_ptr ptr() noexcept { return val_; }
    mpfr_srcptr cptr() const noexcept { return val_; }

private:
    mpfr_t val_;
};

class MpfrStrGuard {
public:
    explicit MpfrStrGuard(char* s) noexcept : str_(s) {}
    ~MpfrStrGuard() {
        if (str_ != nullptr) {
            mpfr_free_str(str_);
        }
    }

    MpfrStrGuard(const MpfrStrGuard&) = delete;
    MpfrStrGuard& operator=(const MpfrStrGuard&) = delete;

private:
    char* str_;
};

mpfr_prec_t load_prec() noexcept {
    return std::max<mpfr_prec_t>(LDBL_MANT_DIG, 128);
}

void set_ld(MpfrVal& dst, long double value) {
    mpfr_set_ld(dst.ptr(), value, MPFR_RNDN);
}

long double to_ld_down(const MpfrVal& src, const char* context) {
    long double res = mpfr_get_ld(src.cptr(), MPFR_RNDD);
    if (!std::isfinite(res)) {
        throw OverflowError(std::string("Overflow in ") + context);
    }
    return normalize_zero(res);
}

long double to_ld_up(const MpfrVal& src, const char* context) {
    long double res = mpfr_get_ld(src.cptr(), MPFR_RNDU);
    if (!std::isfinite(res)) {
        throw OverflowError(std::string("Overflow in ") + context);
    }
    return normalize_zero(res);
}

Interval to_interval_from_mpfr(const MpfrVal& lo_mp, const MpfrVal& hi_mp, const char* context) {
    long double lo = to_ld_down(lo_mp, context);
    long double hi = to_ld_up(hi_mp, context);
    if (lo > hi) {
        lo = hi;
    }
    return Interval(lo, hi);
}

mpfr_prec_t trig_prec_for(const Interval& x) noexcept {
    MpfrVal ma(load_prec());
    MpfrVal mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());
    mpfr_exp_t exp_a = mpfr_zero_p(ma.cptr()) ? 0 : mpfr_get_exp(ma.cptr());
    mpfr_exp_t exp_b = mpfr_zero_p(mb.cptr()) ? 0 : mpfr_get_exp(mb.cptr());
    mpfr_exp_t max_exp = std::max<mpfr_exp_t>(0, std::max(exp_a, exp_b));
    return kDefaultWorkPrec + static_cast<mpfr_prec_t>(max_exp);
}

bool is_valid_decimal_literal(std::string_view s) noexcept {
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

std::string_view trim_ascii(std::string_view sv) noexcept {
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front()))) {
        sv.remove_prefix(1);
    }
    while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back()))) {
        sv.remove_suffix(1);
    }
    return sv;
}

std::string format_single_endpoint(long double val, int sig_digits, mpfr_rnd_t rnd) {
    MpfrVal mv(load_prec());
    set_ld(mv, val);

    if (mpfr_zero_p(mv.cptr())) {
        if (sig_digits == 1) {
            return "0E+00";
        }
        return "0." + std::string(static_cast<std::size_t>(sig_digits - 1), '0') + "E+00";
    }

    mpfr_exp_t exponent = 0;
    char* raw = mpfr_get_str(nullptr, &exponent, 10, static_cast<std::size_t>(sig_digits), mv.cptr(), rnd);
    if (raw == nullptr) {
        throw IntervalError("Failed to format interval endpoint with MPFR");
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

// Conservative check whether there exists an integer k such that
// shift + k * period lies inside [a, b] (using MPFR interval bounds).
bool contains_periodic_point(
    long double a_ld,
    long double b_ld,
    mpfr_prec_t prec,
    double shift_pi_mult_num,
    double shift_pi_mult_den,
    double period_pi_mult) {
    MpfrVal ma(prec), mb(prec);
    set_ld(ma, a_ld);
    set_ld(mb, b_ld);

    MpfrVal pi_lo(prec), pi_hi(prec);
    mpfr_const_pi(pi_lo.ptr(), MPFR_RNDD);
    mpfr_const_pi(pi_hi.ptr(), MPFR_RNDU);

    // Quick full-period width check: if (b - a)_down >= (period_mult * pi)_up, definitely contains one.
    MpfrVal width_lo(prec), period_hi(prec);
    mpfr_sub(width_lo.ptr(), mb.cptr(), ma.cptr(), MPFR_RNDD);
    mpfr_mul_d(period_hi.ptr(), pi_hi.cptr(), period_pi_mult, MPFR_RNDU);
    if (mpfr_cmp(width_lo.cptr(), period_hi.cptr()) >= 0) {
        return true;
    }

    // Compute shift interval [s_lo, s_hi] = (shift_pi_mult_num / shift_pi_mult_den) * [pi_lo, pi_hi].
    MpfrVal s_lo(prec), s_hi(prec);
    if (shift_pi_mult_num == 0.0) {
        mpfr_set_zero(s_lo.ptr(), 1);
        mpfr_set_zero(s_hi.ptr(), 1);
    } else if (shift_pi_mult_num > 0.0) {
        mpfr_mul_d(s_lo.ptr(), pi_lo.cptr(), shift_pi_mult_num, MPFR_RNDD);
        mpfr_div_d(s_lo.ptr(), s_lo.cptr(), shift_pi_mult_den, MPFR_RNDD);
        mpfr_mul_d(s_hi.ptr(), pi_hi.cptr(), shift_pi_mult_num, MPFR_RNDU);
        mpfr_div_d(s_hi.ptr(), s_hi.cptr(), shift_pi_mult_den, MPFR_RNDU);
    } else {
        mpfr_mul_d(s_lo.ptr(), pi_hi.cptr(), shift_pi_mult_num, MPFR_RNDD);
        mpfr_div_d(s_lo.ptr(), s_lo.cptr(), shift_pi_mult_den, MPFR_RNDD);
        mpfr_mul_d(s_hi.ptr(), pi_lo.cptr(), shift_pi_mult_num, MPFR_RNDU);
        mpfr_div_d(s_hi.ptr(), s_hi.cptr(), shift_pi_mult_den, MPFR_RNDU);
    }

    // Period interval [p_lo, p_hi] = period_pi_mult * [pi_lo, pi_hi] (period_pi_mult > 0).
    MpfrVal p_lo(prec), p_hi(prec);
    mpfr_mul_d(p_lo.ptr(), pi_lo.cptr(), period_pi_mult, MPFR_RNDD);
    mpfr_mul_d(p_hi.ptr(), pi_hi.cptr(), period_pi_mult, MPFR_RNDU);

    // Lower bound on (a - shift) / period:
    // num_lo = (a - s_hi)_down; divide by p_hi if num_lo >= 0, else divide by p_lo.
    MpfrVal num_lo(prec), u_lo(prec);
    mpfr_sub(num_lo.ptr(), ma.cptr(), s_hi.cptr(), MPFR_RNDD);
    if (mpfr_sgn(num_lo.cptr()) >= 0) {
        mpfr_div(u_lo.ptr(), num_lo.cptr(), p_hi.cptr(), MPFR_RNDD);
    } else {
        mpfr_div(u_lo.ptr(), num_lo.cptr(), p_lo.cptr(), MPFR_RNDD);
    }

    // Upper bound on (b - shift) / period:
    // num_hi = (b - s_lo)_up; divide by p_lo if num_hi >= 0, else divide by p_hi.
    MpfrVal num_hi(prec), u_hi(prec);
    mpfr_sub(num_hi.ptr(), mb.cptr(), s_lo.cptr(), MPFR_RNDU);
    if (mpfr_sgn(num_hi.cptr()) >= 0) {
        mpfr_div(u_hi.ptr(), num_hi.cptr(), p_lo.cptr(), MPFR_RNDU);
    } else {
        mpfr_div(u_hi.ptr(), num_hi.cptr(), p_hi.cptr(), MPFR_RNDU);
    }

    MpfrVal k_min(prec), k_max(prec);
    mpfr_ceil(k_min.ptr(), u_lo.cptr());
    mpfr_floor(k_max.ptr(), u_hi.cptr());

    return mpfr_cmp(k_min.cptr(), k_max.cptr()) <= 0;
}

}  // namespace

Interval::Interval(long double point) {
    if (!std::isfinite(point)) {
        throw IntervalError("Interval endpoint must be finite");
    }
    lo_ = normalize_zero(point);
    hi_ = lo_;
}

Interval::Interval(long double lo, long double hi) {
    if (!std::isfinite(lo) || !std::isfinite(hi)) {
        throw IntervalError("Interval endpoints must be finite");
    }
    if (lo > hi) {
        throw IntervalError("Invalid interval: lower endpoint exceeds upper endpoint");
    }
    lo_ = normalize_zero(lo);
    hi_ = normalize_zero(hi);
}

Interval Interval::from_string(std::string_view text) {
    std::string_view trimmed = trim_ascii(text);
    if (!is_valid_decimal_literal(trimmed)) {
        throw ParseError("Invalid decimal number: '" + std::string(text) + "'");
    }

    std::string owned(trimmed);
    MpfrVal lo_mp(kDefaultWorkPrec);
    MpfrVal hi_mp(kDefaultWorkPrec);

    char* end_lo = nullptr;
    mpfr_strtofr(lo_mp.ptr(), owned.c_str(), &end_lo, 10, MPFR_RNDD);
    if (end_lo != owned.c_str() + owned.size()) {
        throw ParseError("Trailing characters in numeric literal: '" + std::string(text) + "'");
    }

    char* end_hi = nullptr;
    mpfr_strtofr(hi_mp.ptr(), owned.c_str(), &end_hi, 10, MPFR_RNDU);
    if (end_hi != owned.c_str() + owned.size()) {
        throw ParseError("Trailing characters in numeric literal: '" + std::string(text) + "'");
    }

    long double lo = to_ld_down(lo_mp, "from_string");
    long double hi = to_ld_up(hi_mp, "from_string");
    if (lo > hi) {
        lo = hi;
    }
    return Interval(lo, hi);
}

Interval Interval::from_endpoint_strings(std::string_view lo_text, std::string_view hi_text) {
    Interval lo_iv = from_string(lo_text);
    Interval hi_iv = from_string(hi_text);
    if (lo_iv.lo() > hi_iv.hi()) {
        throw IntervalError("Invalid interval: left endpoint exceeds right endpoint");
    }
    return Interval(lo_iv.lo(), hi_iv.hi());
}

Interval Interval::pi() {
    MpfrVal lo_mp(kDefaultWorkPrec);
    MpfrVal hi_mp(kDefaultWorkPrec);
    mpfr_const_pi(lo_mp.ptr(), MPFR_RNDD);
    mpfr_const_pi(hi_mp.ptr(), MPFR_RNDU);
    return to_interval_from_mpfr(lo_mp, hi_mp, "pi");
}

Interval Interval::e() {
    MpfrVal one(kDefaultWorkPrec);
    mpfr_set_ui(one.ptr(), 1, MPFR_RNDN);
    MpfrVal lo_mp(kDefaultWorkPrec);
    MpfrVal hi_mp(kDefaultWorkPrec);
    mpfr_exp(lo_mp.ptr(), one.cptr(), MPFR_RNDD);
    mpfr_exp(hi_mp.ptr(), one.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(lo_mp, hi_mp, "e");
}

std::optional<Interval> Interval::intersect(const Interval& a, const Interval& b) {
    long double lo = std::max(a.lo_, b.lo_);
    long double hi = std::min(a.hi_, b.hi_);
    if (lo > hi) {
        return std::nullopt;
    }
    return Interval(lo, hi);
}

Interval Interval::hull(const Interval& a, const Interval& b) {
    return Interval(std::min(a.lo_, b.lo_), std::max(a.hi_, b.hi_));
}

bool Interval::contains(long double value) const noexcept {
    return std::isfinite(value) && value >= lo_ && value <= hi_;
}

bool Interval::contains_zero() const noexcept {
    return lo_ <= 0.0L && hi_ >= 0.0L;
}

bool Interval::is_subset_of(const Interval& other) const noexcept {
    return lo_ >= other.lo_ && hi_ <= other.hi_;
}

bool Interval::is_strict_subset_of(const Interval& other) const noexcept {
    return lo_ > other.lo_ && hi_ < other.hi_;
}

long double Interval::midpoint() const noexcept {
    long double mid = (lo_ * 0.5L) + (hi_ * 0.5L);
    if (!std::isfinite(mid)) {
        return lo_;
    }
    return normalize_zero(std::clamp(mid, lo_, hi_));
}

long double Interval::width() const {
    MpfrVal ma(load_prec());
    MpfrVal mb(load_prec());
    set_ld(ma, lo_);
    set_ld(mb, hi_);
    MpfrVal w(kDefaultWorkPrec);
    mpfr_sub(w.ptr(), mb.cptr(), ma.cptr(), MPFR_RNDU);
    long double res = to_ld_up(w, "width");
    return (res < 0.0L) ? 0.0L : res;
}

long double Interval::radius() const {
    MpfrVal ma(load_prec());
    MpfrVal mb(load_prec());
    set_ld(ma, lo_);
    set_ld(mb, hi_);
    MpfrVal w(kDefaultWorkPrec);
    mpfr_sub(w.ptr(), mb.cptr(), ma.cptr(), MPFR_RNDU);
    mpfr_div_ui(w.ptr(), w.cptr(), 2, MPFR_RNDU);
    long double res = to_ld_up(w, "radius");
    return (res < 0.0L) ? 0.0L : res;
}

long double Interval::mig() const noexcept {
    if (contains_zero()) {
        return 0.0L;
    }
    return std::min(std::abs(lo_), std::abs(hi_));
}

long double Interval::mag() const noexcept {
    return std::max(std::abs(lo_), std::abs(hi_));
}

std::pair<std::string, std::string> Interval::to_strings(int sig_digits) const {
    if (sig_digits < 1) {
        throw IntervalError("Significant digits must be at least 1");
    }
    return {
        format_single_endpoint(lo_, sig_digits, MPFR_RNDD),
        format_single_endpoint(hi_, sig_digits, MPFR_RNDU)
    };
}

Interval Interval::operator+() const noexcept {
    return *this;
}

Interval Interval::operator-() const noexcept {
    return Interval(normalize_zero(-hi_), normalize_zero(-lo_));
}

Interval Interval::operator+(const Interval& rhs) const {
    MpfrVal al(load_prec()), ah(load_prec()), bl(load_prec()), bh(load_prec());
    set_ld(al, lo_);
    set_ld(ah, hi_);
    set_ld(bl, rhs.lo_);
    set_ld(bh, rhs.hi_);

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_add(rlo.ptr(), al.cptr(), bl.cptr(), MPFR_RNDD);
    mpfr_add(rhi.ptr(), ah.cptr(), bh.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "addition");
}

Interval Interval::operator-(const Interval& rhs) const {
    MpfrVal al(load_prec()), ah(load_prec()), bl(load_prec()), bh(load_prec());
    set_ld(al, lo_);
    set_ld(ah, hi_);
    set_ld(bl, rhs.lo_);
    set_ld(bh, rhs.hi_);

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_sub(rlo.ptr(), al.cptr(), bh.cptr(), MPFR_RNDD);
    mpfr_sub(rhi.ptr(), ah.cptr(), bl.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "subtraction");
}

Interval Interval::operator*(const Interval& rhs) const {
    MpfrVal al(load_prec()), ah(load_prec()), bl(load_prec()), bh(load_prec());
    set_ld(al, lo_);
    set_ld(ah, hi_);
    set_ld(bl, rhs.lo_);
    set_ld(bh, rhs.hi_);

    MpfrVal p1(kDefaultWorkPrec), p2(kDefaultWorkPrec), p3(kDefaultWorkPrec), p4(kDefaultWorkPrec);

    mpfr_mul(p1.ptr(), al.cptr(), bl.cptr(), MPFR_RNDD);
    mpfr_mul(p2.ptr(), al.cptr(), bh.cptr(), MPFR_RNDD);
    mpfr_mul(p3.ptr(), ah.cptr(), bl.cptr(), MPFR_RNDD);
    mpfr_mul(p4.ptr(), ah.cptr(), bh.cptr(), MPFR_RNDD);

    long double lo = std::min({
        to_ld_down(p1, "multiplication"),
        to_ld_down(p2, "multiplication"),
        to_ld_down(p3, "multiplication"),
        to_ld_down(p4, "multiplication")
    });

    mpfr_mul(p1.ptr(), al.cptr(), bl.cptr(), MPFR_RNDU);
    mpfr_mul(p2.ptr(), al.cptr(), bh.cptr(), MPFR_RNDU);
    mpfr_mul(p3.ptr(), ah.cptr(), bl.cptr(), MPFR_RNDU);
    mpfr_mul(p4.ptr(), ah.cptr(), bh.cptr(), MPFR_RNDU);

    long double hi = std::max({
        to_ld_up(p1, "multiplication"),
        to_ld_up(p2, "multiplication"),
        to_ld_up(p3, "multiplication"),
        to_ld_up(p4, "multiplication")
    });

    return Interval(lo, hi);
}

Interval Interval::operator/(const Interval& rhs) const {
    if (rhs.contains_zero()) {
        throw DivisionByZeroError("Division by an interval containing zero");
    }

    MpfrVal al(load_prec()), ah(load_prec()), bl(load_prec()), bh(load_prec());
    set_ld(al, lo_);
    set_ld(ah, hi_);
    set_ld(bl, rhs.lo_);
    set_ld(bh, rhs.hi_);

    MpfrVal q1(kDefaultWorkPrec), q2(kDefaultWorkPrec), q3(kDefaultWorkPrec), q4(kDefaultWorkPrec);

    mpfr_div(q1.ptr(), al.cptr(), bl.cptr(), MPFR_RNDD);
    mpfr_div(q2.ptr(), al.cptr(), bh.cptr(), MPFR_RNDD);
    mpfr_div(q3.ptr(), ah.cptr(), bl.cptr(), MPFR_RNDD);
    mpfr_div(q4.ptr(), ah.cptr(), bh.cptr(), MPFR_RNDD);

    long double lo = std::min({
        to_ld_down(q1, "division"),
        to_ld_down(q2, "division"),
        to_ld_down(q3, "division"),
        to_ld_down(q4, "division")
    });

    mpfr_div(q1.ptr(), al.cptr(), bl.cptr(), MPFR_RNDU);
    mpfr_div(q2.ptr(), al.cptr(), bh.cptr(), MPFR_RNDU);
    mpfr_div(q3.ptr(), ah.cptr(), bl.cptr(), MPFR_RNDU);
    mpfr_div(q4.ptr(), ah.cptr(), bh.cptr(), MPFR_RNDU);

    long double hi = std::max({
        to_ld_up(q1, "division"),
        to_ld_up(q2, "division"),
        to_ld_up(q3, "division"),
        to_ld_up(q4, "division")
    });

    return Interval(lo, hi);
}

bool Interval::operator==(const Interval& rhs) const noexcept {
    return lo_ == rhs.lo_ && hi_ == rhs.hi_;
}

bool Interval::operator!=(const Interval& rhs) const noexcept {
    return !(*this == rhs);
}

Interval abs(const Interval& x) {
    if (x.lo() >= 0.0L) {
        return x;
    }
    if (x.hi() <= 0.0L) {
        return -x;
    }
    return Interval(0.0L, std::max(-x.lo(), x.hi()));
}

Interval sqr(const Interval& x) {
    return ipow(x, 2);
}

Interval ipow(const Interval& x, int exponent) {
    if (exponent == 0) {
        return Interval(1.0L);
    }
    if (exponent < 0 && x.contains_zero()) {
        throw DivisionByZeroError("Negative integer power of interval containing zero");
    }

    const bool even = (exponent % 2) == 0;
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);

    if (exponent > 0) {
        const unsigned long p = static_cast<unsigned long>(exponent);
        if (!even) {
            mpfr_pow_ui(rlo.ptr(), ma.cptr(), p, MPFR_RNDD);
            mpfr_pow_ui(rhi.ptr(), mb.cptr(), p, MPFR_RNDU);
            return to_interval_from_mpfr(rlo, rhi, "ipow");
        }
        if (x.contains_zero()) {
            MpfrVal mag_mp(load_prec());
            set_ld(mag_mp, x.mag());
            mpfr_pow_ui(rhi.ptr(), mag_mp.cptr(), p, MPFR_RNDU);
            return Interval(0.0L, to_ld_up(rhi, "ipow"));
        }
        if (x.lo() > 0.0L) {
            mpfr_pow_ui(rlo.ptr(), ma.cptr(), p, MPFR_RNDD);
            mpfr_pow_ui(rhi.ptr(), mb.cptr(), p, MPFR_RNDU);
        } else {
            mpfr_pow_ui(rlo.ptr(), mb.cptr(), p, MPFR_RNDD);
            mpfr_pow_ui(rhi.ptr(), ma.cptr(), p, MPFR_RNDU);
        }
        return to_interval_from_mpfr(rlo, rhi, "ipow");
    }

    // Negative integer exponent (0 not in x)
    const long p_neg = static_cast<long>(exponent);
    if (!even) {
        mpfr_pow_si(rlo.ptr(), mb.cptr(), p_neg, MPFR_RNDD);
        mpfr_pow_si(rhi.ptr(), ma.cptr(), p_neg, MPFR_RNDU);
        return to_interval_from_mpfr(rlo, rhi, "ipow");
    }

    MpfrVal mig_mp(load_prec()), mag_mp(load_prec());
    set_ld(mig_mp, x.mig());
    set_ld(mag_mp, x.mag());
    mpfr_pow_si(rlo.ptr(), mag_mp.cptr(), p_neg, MPFR_RNDD);
    mpfr_pow_si(rhi.ptr(), mig_mp.cptr(), p_neg, MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "ipow");
}

Interval pow(const Interval& base, const Interval& exponent) {
    if (exponent.lo() == exponent.hi()) {
        long double e = exponent.lo();
        if (std::trunc(e) == e && std::abs(e) <= 1000000.0L) {
            return ipow(base, static_cast<int>(e));
        }
    }
    if (base.lo() <= 0.0L) {
        throw DomainError("Real power with non-integer exponent requires strictly positive base");
    }
    return exp(exponent * ln(base));
}

Interval sqrt(const Interval& x) {
    if (x.lo() < 0.0L) {
        throw DomainError("Square root of interval containing negative values");
    }
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_sqrt(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_sqrt(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "sqrt");
}

Interval cbrt(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_cbrt(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_cbrt(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "cbrt");
}

Interval exp(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_exp(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_exp(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "exp");
}

Interval ln(const Interval& x) {
    if (x.lo() <= 0.0L) {
        throw DomainError("Natural logarithm requires strictly positive interval");
    }
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_log(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_log(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "ln");
}

Interval log10(const Interval& x) {
    if (x.lo() <= 0.0L) {
        throw DomainError("Base-10 logarithm requires strictly positive interval");
    }
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_log10(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_log10(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "log10");
}

Interval sinh(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_sinh(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_sinh(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "sinh");
}

Interval cosh(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);

    if (x.contains_zero()) {
        MpfrVal mag_mp(load_prec());
        set_ld(mag_mp, x.mag());
        mpfr_cosh(rhi.ptr(), mag_mp.cptr(), MPFR_RNDU);
        return Interval(1.0L, std::max(1.0L, to_ld_up(rhi, "cosh")));
    }

    if (x.lo() > 0.0L) {
        set_ld(ma, x.lo());
        set_ld(mb, x.hi());
    } else {
        set_ld(ma, x.hi());
        set_ld(mb, x.lo());
    }
    mpfr_cosh(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_cosh(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    Interval res = to_interval_from_mpfr(rlo, rhi, "cosh");
    return Interval(std::max(1.0L, res.lo()), std::max(1.0L, res.hi()));
}

Interval tanh(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_tanh(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_tanh(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    long double lo = std::clamp(to_ld_down(rlo, "tanh"), -1.0L, 1.0L);
    long double hi = std::clamp(to_ld_up(rhi, "tanh"), -1.0L, 1.0L);
    if (lo > hi) {
        lo = hi;
    }
    return Interval(lo, hi);
}

Interval asin(const Interval& x) {
    if (x.lo() < -1.0L || x.hi() > 1.0L) {
        throw DomainError("asin domain error: interval must lie within [-1, 1]");
    }
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_asin(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_asin(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "asin");
}

Interval acos(const Interval& x) {
    if (x.lo() < -1.0L || x.hi() > 1.0L) {
        throw DomainError("acos domain error: interval must lie within [-1, 1]");
    }
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.hi());
    set_ld(mb, x.lo());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_acos(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_acos(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "acos");
}

Interval atan(const Interval& x) {
    MpfrVal ma(load_prec()), mb(load_prec());
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(kDefaultWorkPrec), rhi(kDefaultWorkPrec);
    mpfr_atan(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_atan(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "atan");
}

Interval sin(const Interval& x) {
    const mpfr_prec_t prec = trig_prec_for(x);

    const bool has_max = contains_periodic_point(x.lo(), x.hi(), prec, 1.0, 2.0, 2.0);
    const bool has_min = contains_periodic_point(x.lo(), x.hi(), prec, -1.0, 2.0, 2.0);

    if (has_min && has_max) {
        return Interval(-1.0L, 1.0L);
    }

    MpfrVal ma(prec), mb(prec);
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal sa_lo(prec), sb_lo(prec), sa_hi(prec), sb_hi(prec);
    mpfr_sin(sa_lo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_sin(sb_lo.ptr(), mb.cptr(), MPFR_RNDD);
    mpfr_sin(sa_hi.ptr(), ma.cptr(), MPFR_RNDU);
    mpfr_sin(sb_hi.ptr(), mb.cptr(), MPFR_RNDU);

    long double lo = has_min
        ? -1.0L
        : std::min(to_ld_down(sa_lo, "sin"), to_ld_down(sb_lo, "sin"));
    long double hi = has_max
        ? 1.0L
        : std::max(to_ld_up(sa_hi, "sin"), to_ld_up(sb_hi, "sin"));

    lo = std::clamp(lo, -1.0L, 1.0L);
    hi = std::clamp(hi, -1.0L, 1.0L);
    if (lo > hi) {
        lo = hi;
    }
    return Interval(lo, hi);
}

Interval cos(const Interval& x) {
    const mpfr_prec_t prec = trig_prec_for(x);

    const bool has_max = contains_periodic_point(x.lo(), x.hi(), prec, 0.0, 1.0, 2.0);
    const bool has_min = contains_periodic_point(x.lo(), x.hi(), prec, 1.0, 1.0, 2.0);

    if (has_min && has_max) {
        return Interval(-1.0L, 1.0L);
    }

    MpfrVal ma(prec), mb(prec);
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal ca_lo(prec), cb_lo(prec), ca_hi(prec), cb_hi(prec);
    mpfr_cos(ca_lo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_cos(cb_lo.ptr(), mb.cptr(), MPFR_RNDD);
    mpfr_cos(ca_hi.ptr(), ma.cptr(), MPFR_RNDU);
    mpfr_cos(cb_hi.ptr(), mb.cptr(), MPFR_RNDU);

    long double lo = has_min
        ? -1.0L
        : std::min(to_ld_down(ca_lo, "cos"), to_ld_down(cb_lo, "cos"));
    long double hi = has_max
        ? 1.0L
        : std::max(to_ld_up(ca_hi, "cos"), to_ld_up(cb_hi, "cos"));

    lo = std::clamp(lo, -1.0L, 1.0L);
    hi = std::clamp(hi, -1.0L, 1.0L);
    if (lo > hi) {
        lo = hi;
    }
    return Interval(lo, hi);
}

Interval tan(const Interval& x) {
    const mpfr_prec_t prec = trig_prec_for(x);

    if (contains_periodic_point(x.lo(), x.hi(), prec, 1.0, 2.0, 1.0)) {
        throw DomainError("tan domain error: interval contains or touches a pole (pi/2 + k*pi)");
    }

    MpfrVal ma(prec), mb(prec);
    set_ld(ma, x.lo());
    set_ld(mb, x.hi());

    MpfrVal rlo(prec), rhi(prec);
    mpfr_tan(rlo.ptr(), ma.cptr(), MPFR_RNDD);
    mpfr_tan(rhi.ptr(), mb.cptr(), MPFR_RNDU);
    return to_interval_from_mpfr(rlo, rhi, "tan");
}

Interval sgn(const Interval& x) {
    if (x.contains_zero()) {
        throw DomainError("sgn domain error: interval contains discontinuity at zero");
    }
    return Interval(x.hi() < 0.0L ? -1.0L : 1.0L);
}

}  // namespace newton
