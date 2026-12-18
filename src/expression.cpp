#include "newton/expression.hpp"

#include <mpfr.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace newton {

enum class NodeKind {
    Number,
    Const,
    Var,
    Neg,
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Func
};

enum class ConstKind {
    Pi,
    E
};

enum class FuncKind {
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Tanh,
    Exp,
    Ln,
    Log10,
    Sqrt,
    Cbrt,
    Abs,
    Sgn
};

struct Expression::Node {
    NodeKind kind;
    bool has_x{false};

    // Number payload
    std::string raw;
    long double real_val{0.0L};
    Interval iv_val{0.0L};
    bool is_exact_int{false};
    long long int_val{0};

    // Const / Func payload
    ConstKind const_kind{ConstKind::Pi};
    FuncKind func_kind{FuncKind::Sin};

    // Children
    std::shared_ptr<const Node> left;
    std::shared_ptr<const Node> right;
};

namespace {

using NodePtr = std::shared_ptr<const Expression::Node>;
constexpr int kMaxParseDepth = 256;

long double parse_real_mpfr(const std::string& text) {
    mpfr_t val;
    mpfr_init2(val, 256);
    char* endptr = nullptr;
    mpfr_strtofr(val, text.c_str(), &endptr, 10, MPFR_RNDN);
    long double res = mpfr_get_ld(val, MPFR_RNDN);
    mpfr_clear(val);
    if (!std::isfinite(res)) {
        throw OverflowError("Numeric literal overflows long double: " + text);
    }
    return (res == 0.0L) ? 0.0L : res;
}

std::optional<long long> parse_exact_int_literal(std::string_view raw) noexcept {
    if (raw.empty()) {
        return std::nullopt;
    }
    std::size_t i = 0;
    bool neg = false;
    if (raw[i] == '+' || raw[i] == '-') {
        neg = (raw[i] == '-');
        ++i;
    }
    if (i >= raw.size()) {
        return std::nullopt;
    }
    unsigned long long acc = 0;
    const unsigned long long limit = neg
        ? static_cast<unsigned long long>(std::numeric_limits<long long>::max()) + 1ULL
        : static_cast<unsigned long long>(std::numeric_limits<long long>::max());

    for (; i < raw.size(); ++i) {
        unsigned char ch = static_cast<unsigned char>(raw[i]);
        if (!std::isdigit(ch)) {
            return std::nullopt;
        }
        unsigned long long digit = static_cast<unsigned long long>(ch - '0');
        if (acc > (limit - digit) / 10ULL) {
            return std::nullopt;
        }
        acc = acc * 10ULL + digit;
    }
    if (neg) {
        if (acc == static_cast<unsigned long long>(std::numeric_limits<long long>::max()) + 1ULL) {
            return std::numeric_limits<long long>::min();
        }
        return -static_cast<long long>(acc);
    }
    return static_cast<long long>(acc);
}

NodePtr make_number_raw(std::string raw) {
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Number;
    node->has_x = false;
    node->raw = std::move(raw);
    node->iv_val = Interval::from_string(node->raw);
    node->real_val = parse_real_mpfr(node->raw);
    if (auto iv = parse_exact_int_literal(node->raw)) {
        node->is_exact_int = true;
        node->int_val = *iv;
    }
    return node;
}

NodePtr make_int(long long v) {
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Number;
    node->has_x = false;
    node->raw = std::to_string(v);
    node->real_val = static_cast<long double>(v);
    node->iv_val = Interval(static_cast<long double>(v));
    // Note: if |v| > 2^63, long double conversion is exact up to 2^64-1 on x86_64.
    // Still compute exact outward bounds from string if large.
    if (v > (1LL << 52) || v < -(1LL << 52)) {
        node->iv_val = Interval::from_string(node->raw);
        node->real_val = parse_real_mpfr(node->raw);
    }
    node->is_exact_int = true;
    node->int_val = v;
    return node;
}

NodePtr make_const(ConstKind ck) {
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Const;
    node->has_x = false;
    node->const_kind = ck;
    return node;
}

NodePtr make_var() {
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Var;
    node->has_x = true;
    return node;
}

bool is_exact_zero(const NodePtr& n) noexcept {
    return n->kind == NodeKind::Number && n->iv_val.lo() == 0.0L && n->iv_val.hi() == 0.0L;
}

bool is_exact_one(const NodePtr& n) noexcept {
    return n->kind == NodeKind::Number && n->iv_val.lo() == 1.0L && n->iv_val.hi() == 1.0L;
}

bool is_exact_neg_one(const NodePtr& n) noexcept {
    return n->kind == NodeKind::Number && n->iv_val.lo() == -1.0L && n->iv_val.hi() == -1.0L;
}

bool is_nonzero_const_number(const NodePtr& n) noexcept {
    return n->kind == NodeKind::Number && !n->iv_val.contains_zero();
}

std::optional<long long> checked_add(long long a, long long b) noexcept {
    constexpr long long kMax = std::numeric_limits<long long>::max();
    constexpr long long kMin = std::numeric_limits<long long>::min();
    if (b > 0 && a > kMax - b) {
        return std::nullopt;
    }
    if (b < 0 && a < kMin - b) {
        return std::nullopt;
    }
    return a + b;
}

std::optional<long long> checked_sub(long long a, long long b) noexcept {
    constexpr long long kMax = std::numeric_limits<long long>::max();
    constexpr long long kMin = std::numeric_limits<long long>::min();
    if (b < 0 && a > kMax + b) {
        return std::nullopt;
    }
    if (b > 0 && a < kMin + b) {
        return std::nullopt;
    }
    return a - b;
}

std::optional<long long> checked_mul(long long a, long long b) noexcept {
    constexpr long long kMax = std::numeric_limits<long long>::max();
    constexpr long long kMin = std::numeric_limits<long long>::min();
    if (a == 0 || b == 0) {
        return 0;
    }
    if ((a == -1 && b == kMin) || (b == -1 && a == kMin)) {
        return std::nullopt;
    }
    if (a > 0) {
        if (b > 0) {
            if (a > kMax / b) {
                return std::nullopt;
            }
        } else {
            if (b < kMin / a) {
                return std::nullopt;
            }
        }
    } else {
        if (b > 0) {
            if (a < kMin / b) {
                return std::nullopt;
            }
        } else {
            if (a < kMax / b) {
                return std::nullopt;
            }
        }
    }
    return a * b;
}

NodePtr make_neg(NodePtr u) {
    if (is_exact_zero(u)) {
        return make_int(0);
    }
    if (u->kind == NodeKind::Neg) {
        return u->left;
    }
    if (u->kind == NodeKind::Number && u->is_exact_int &&
        u->int_val != std::numeric_limits<long long>::min()) {
        return make_int(-u->int_val);
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Neg;
    node->has_x = u->has_x;
    node->left = std::move(u);
    return node;
}

NodePtr make_add(NodePtr a, NodePtr b);
NodePtr make_sub(NodePtr a, NodePtr b);

NodePtr make_add(NodePtr a, NodePtr b) {
    if (is_exact_zero(a)) {
        return b;
    }
    if (is_exact_zero(b)) {
        return a;
    }
    if (a->kind == NodeKind::Number && a->is_exact_int &&
        b->kind == NodeKind::Number && b->is_exact_int) {
        if (auto sum = checked_add(a->int_val, b->int_val)) {
            return make_int(*sum);
        }
    }
    if (b->kind == NodeKind::Neg) {
        return make_sub(std::move(a), b->left);
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Add;
    node->has_x = a->has_x || b->has_x;
    node->left = std::move(a);
    node->right = std::move(b);
    return node;
}

NodePtr make_sub(NodePtr a, NodePtr b) {
    if (is_exact_zero(b)) {
        return a;
    }
    if (is_exact_zero(a)) {
        return make_neg(std::move(b));
    }
    if (a->kind == NodeKind::Number && a->is_exact_int &&
        b->kind == NodeKind::Number && b->is_exact_int) {
        if (auto diff = checked_sub(a->int_val, b->int_val)) {
            return make_int(*diff);
        }
    }
    if (b->kind == NodeKind::Neg) {
        return make_add(std::move(a), b->left);
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Sub;
    node->has_x = a->has_x || b->has_x;
    node->left = std::move(a);
    node->right = std::move(b);
    return node;
}

NodePtr make_mul(NodePtr a, NodePtr b) {
    if (is_exact_zero(a) || is_exact_zero(b)) {
        return make_int(0);
    }
    if (is_exact_one(a)) {
        return b;
    }
    if (is_exact_one(b)) {
        return a;
    }
    if (is_exact_neg_one(a)) {
        return make_neg(std::move(b));
    }
    if (is_exact_neg_one(b)) {
        return make_neg(std::move(a));
    }
    if (a->kind == NodeKind::Number && a->is_exact_int &&
        b->kind == NodeKind::Number && b->is_exact_int) {
        if (auto prod = checked_mul(a->int_val, b->int_val)) {
            return make_int(*prod);
        }
    }
    if (a->kind == NodeKind::Neg && b->kind == NodeKind::Neg) {
        return make_mul(a->left, b->left);
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Mul;
    node->has_x = a->has_x || b->has_x;
    node->left = std::move(a);
    node->right = std::move(b);
    return node;
}

NodePtr make_div(NodePtr a, NodePtr b) {
    if (is_exact_zero(a) && is_nonzero_const_number(b)) {
        return make_int(0);
    }
    if (is_exact_one(b)) {
        return a;
    }
    if (is_exact_neg_one(b)) {
        return make_neg(std::move(a));
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Div;
    node->has_x = a->has_x || b->has_x;
    node->left = std::move(a);
    node->right = std::move(b);
    return node;
}

NodePtr make_pow(NodePtr a, NodePtr b, bool simplify = true) {
    if (simplify) {
        if (is_exact_zero(b)) {
            return make_int(1);
        }
        if (is_exact_one(b)) {
            return a;
        }
        if (is_exact_one(a)) {
            return make_int(1);
        }
        if (is_exact_zero(a) && b->kind == NodeKind::Number && b->is_exact_int && b->int_val > 0) {
            return make_int(0);
        }
    }
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Pow;
    node->has_x = a->has_x || b->has_x;
    node->left = std::move(a);
    node->right = std::move(b);
    return node;
}

NodePtr make_func(FuncKind fk, NodePtr arg) {
    auto node = std::make_shared<Expression::Node>();
    node->kind = NodeKind::Func;
    node->has_x = arg->has_x;
    node->func_kind = fk;
    node->left = std::move(arg);
    return node;
}

std::optional<long long> extract_int_constant(const NodePtr& n) noexcept {
    if (n->kind == NodeKind::Number && n->is_exact_int) {
        return n->int_val;
    }
    if (n->kind == NodeKind::Neg) {
        if (auto inner = extract_int_constant(n->left)) {
            if (*inner != std::numeric_limits<long long>::min()) {
                return -(*inner);
            }
        }
    }
    return std::nullopt;
}

// --- Lexer ---

enum class TokenKind {
    Number,
    Identifier,
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    Equals,
    LParen,
    RParen,
    End
};

struct Token {
    TokenKind kind;
    std::string text;
    std::size_t pos;
};

std::string to_lower_ascii(std::string_view sv) {
    std::string out;
    out.reserve(sv.size());
    for (unsigned char c : sv) {
        out.push_back(static_cast<char>(std::tolower(c)));
    }
    return out;
}

std::vector<Token> tokenize(std::string_view input) {
    std::vector<Token> tokens;
    std::size_t i = 0;
    const std::size_t n = input.size();

    while (i < n) {
        unsigned char ch = static_cast<unsigned char>(input[i]);
        if (std::isspace(ch)) {
            ++i;
            continue;
        }

        const std::size_t start = i;

        if (std::isdigit(ch) || ch == '.') {
            std::size_t j = i;
            bool has_digit = false;
            while (j < n && std::isdigit(static_cast<unsigned char>(input[j]))) {
                has_digit = true;
                ++j;
            }
            if (j < n && input[j] == '.') {
                ++j;
                while (j < n && std::isdigit(static_cast<unsigned char>(input[j]))) {
                    has_digit = true;
                    ++j;
                }
            }
            if (!has_digit) {
                throw SyntaxError("Unexpected '.' without digits", start);
            }
            if (j < n && input[j] == '.') {
                throw SyntaxError("Unexpected extra '.' in numeric literal", j);
            }
            // Only consume 'e'/'E' as scientific exponent if followed by [0-9] or [+-][0-9]
            if (j < n && (input[j] == 'e' || input[j] == 'E')) {
                std::size_t exp_pos = j + 1;
                if (exp_pos < n && (input[exp_pos] == '+' || input[exp_pos] == '-')) {
                    ++exp_pos;
                }
                if (exp_pos < n && std::isdigit(static_cast<unsigned char>(input[exp_pos]))) {
                    j = exp_pos;
                    while (j < n && std::isdigit(static_cast<unsigned char>(input[j]))) {
                        ++j;
                    }
                }
            }
            tokens.push_back({TokenKind::Number, std::string(input.substr(start, j - start)), start});
            i = j;
            continue;
        }

        if (std::isalpha(ch) || ch == '_') {
            std::size_t j = i + 1;
            while (j < n && (std::isalnum(static_cast<unsigned char>(input[j])) || input[j] == '_')) {
                ++j;
            }
            tokens.push_back({
                TokenKind::Identifier,
                to_lower_ascii(input.substr(start, j - start)),
                start
            });
            i = j;
            continue;
        }

        ++i;
        switch (ch) {
            case '+': tokens.push_back({TokenKind::Plus, "+", start}); break;
            case '-': tokens.push_back({TokenKind::Minus, "-", start}); break;
            case '*': tokens.push_back({TokenKind::Star, "*", start}); break;
            case '/': tokens.push_back({TokenKind::Slash, "/", start}); break;
            case '^': tokens.push_back({TokenKind::Caret, "^", start}); break;
            case '=': tokens.push_back({TokenKind::Equals, "=", start}); break;
            case '(': tokens.push_back({TokenKind::LParen, "(", start}); break;
            case ')': tokens.push_back({TokenKind::RParen, ")", start}); break;
            default:
                throw SyntaxError(
                    std::string("Unexpected character '") + static_cast<char>(ch) + "'",
                    start);
        }
    }

    tokens.push_back({TokenKind::End, "", n});
    return tokens;
}

std::optional<FuncKind> lookup_function(std::string_view name) noexcept {
    if (name == "sin") return FuncKind::Sin;
    if (name == "cos") return FuncKind::Cos;
    if (name == "tan") return FuncKind::Tan;
    if (name == "asin") return FuncKind::Asin;
    if (name == "acos") return FuncKind::Acos;
    if (name == "atan") return FuncKind::Atan;
    if (name == "sinh") return FuncKind::Sinh;
    if (name == "cosh") return FuncKind::Cosh;
    if (name == "tanh") return FuncKind::Tanh;
    if (name == "exp") return FuncKind::Exp;
    if (name == "ln" || name == "log") return FuncKind::Ln;
    if (name == "log10") return FuncKind::Log10;
    if (name == "sqrt") return FuncKind::Sqrt;
    if (name == "cbrt") return FuncKind::Cbrt;
    if (name == "abs") return FuncKind::Abs;
    if (name == "sgn") return FuncKind::Sgn;
    return std::nullopt;
}

const char* func_name(FuncKind fk) noexcept {
    switch (fk) {
        case FuncKind::Sin: return "sin";
        case FuncKind::Cos: return "cos";
        case FuncKind::Tan: return "tan";
        case FuncKind::Asin: return "asin";
        case FuncKind::Acos: return "acos";
        case FuncKind::Atan: return "atan";
        case FuncKind::Sinh: return "sinh";
        case FuncKind::Cosh: return "cosh";
        case FuncKind::Tanh: return "tanh";
        case FuncKind::Exp: return "exp";
        case FuncKind::Ln: return "ln";
        case FuncKind::Log10: return "log10";
        case FuncKind::Sqrt: return "sqrt";
        case FuncKind::Cbrt: return "cbrt";
        case FuncKind::Abs: return "abs";
        case FuncKind::Sgn: return "sgn";
    }
    return "unknown";
}

// --- Recursive-Descent Parser ---

class Parser {
public:
    explicit Parser(std::vector<Token> tokens) : tokens_(std::move(tokens)) {}

    NodePtr parse_top() {
        if (peek().kind == TokenKind::End) {
            throw SyntaxError("Expression cannot be empty", 0);
        }
        NodePtr lhs = parse_add_sub(0);
        if (peek().kind == TokenKind::Equals) {
            std::size_t eq_pos = peek().pos;
            consume();
            if (peek().kind == TokenKind::End) {
                throw SyntaxError("Expected right-hand side after '='", eq_pos + 1);
            }
            NodePtr rhs = parse_add_sub(0);
            if (peek().kind == TokenKind::Equals) {
                throw SyntaxError("Multiple '=' signs are not allowed in an equation", peek().pos);
            }
            if (peek().kind != TokenKind::End) {
                throw SyntaxError("Unexpected token '" + peek().text + "'", peek().pos);
            }
            if (is_exact_zero(rhs)) {
                return lhs;
            }
            auto node = std::make_shared<Expression::Node>();
            node->kind = NodeKind::Sub;
            node->has_x = lhs->has_x || rhs->has_x;
            node->left = std::move(lhs);
            node->right = std::move(rhs);
            return node;
        }
        if (peek().kind != TokenKind::End) {
            throw SyntaxError("Unexpected token '" + peek().text + "'", peek().pos);
        }
        return lhs;
    }

private:
    const Token& peek(std::size_t offset = 0) const noexcept {
        std::size_t idx = std::min(pos_ + offset, tokens_.size() - 1);
        return tokens_[idx];
    }

    const Token& consume() noexcept {
        const Token& tok = tokens_[pos_];
        if (pos_ + 1 < tokens_.size()) {
            ++pos_;
        }
        return tok;
    }

    static bool can_start_implicit_factor(TokenKind k) noexcept {
        return k == TokenKind::Number || k == TokenKind::Identifier || k == TokenKind::LParen;
    }

    void check_depth(int depth, std::size_t pos) const {
        if (depth > kMaxParseDepth) {
            throw SyntaxError("Expression nesting depth exceeds maximum limit (256)", pos);
        }
    }

    NodePtr parse_add_sub(int depth) {
        check_depth(depth, peek().pos);
        NodePtr lhs = parse_mul_div(depth + 1);
        while (peek().kind == TokenKind::Plus || peek().kind == TokenKind::Minus) {
            TokenKind op = consume().kind;
            NodePtr rhs = parse_mul_div(depth + 1);
            auto node = std::make_shared<Expression::Node>();
            node->kind = (op == TokenKind::Plus) ? NodeKind::Add : NodeKind::Sub;
            node->has_x = lhs->has_x || rhs->has_x;
            node->left = std::move(lhs);
            node->right = std::move(rhs);
            lhs = std::move(node);
        }
        return lhs;
    }

    NodePtr parse_mul_div(int depth) {
        check_depth(depth, peek().pos);
        NodePtr lhs = parse_unary(depth + 1);
        while (true) {
            if (peek().kind == TokenKind::Star || peek().kind == TokenKind::Slash) {
                TokenKind op = consume().kind;
                NodePtr rhs = parse_unary(depth + 1);
                auto node = std::make_shared<Expression::Node>();
                node->kind = (op == TokenKind::Star) ? NodeKind::Mul : NodeKind::Div;
                node->has_x = lhs->has_x || rhs->has_x;
                node->left = std::move(lhs);
                node->right = std::move(rhs);
                lhs = std::move(node);
            } else if (can_start_implicit_factor(peek().kind)) {
                NodePtr rhs = parse_unary(depth + 1);
                auto node = std::make_shared<Expression::Node>();
                node->kind = NodeKind::Mul;
                node->has_x = lhs->has_x || rhs->has_x;
                node->left = std::move(lhs);
                node->right = std::move(rhs);
                lhs = std::move(node);
            } else {
                break;
            }
        }
        return lhs;
    }

    NodePtr parse_unary(int depth) {
        check_depth(depth, peek().pos);
        if (peek().kind == TokenKind::Plus) {
            consume();
            return parse_unary(depth + 1);
        }
        if (peek().kind == TokenKind::Minus) {
            consume();
            NodePtr operand = parse_unary(depth + 1);
            auto node = std::make_shared<Expression::Node>();
            node->kind = NodeKind::Neg;
            node->has_x = operand->has_x;
            node->left = std::move(operand);
            return node;
        }
        return parse_power(depth + 1);
    }

    NodePtr parse_power(int depth) {
        check_depth(depth, peek().pos);
        NodePtr base = parse_primary(depth + 1);
        if (peek().kind == TokenKind::Caret) {
            consume();
            NodePtr exponent = parse_unary(depth + 1);
            return make_pow(std::move(base), std::move(exponent), false);
        }
        return base;
    }

    // Parses a single exponent atom for shorthand `func^power(arg)` without implicit multiplication.
    NodePtr parse_fn_exponent(int depth) {
        check_depth(depth, peek().pos);
        if (peek().kind == TokenKind::Plus) {
            consume();
            return parse_fn_exponent(depth + 1);
        }
        if (peek().kind == TokenKind::Minus) {
            consume();
            NodePtr inner = parse_fn_exponent(depth + 1);
            auto node = std::make_shared<Expression::Node>();
            node->kind = NodeKind::Neg;
            node->has_x = inner->has_x;
            node->left = std::move(inner);
            return node;
        }
        const Token& tok = peek();
        if (tok.kind == TokenKind::Number) {
            consume();
            try {
                return make_number_raw(tok.text);
            } catch (const IntervalError& e) {
                throw SyntaxError(e.what(), tok.pos);
            }
        }
        if (tok.kind == TokenKind::Identifier) {
            consume();
            if (tok.text == "x") {
                return make_var();
            }
            if (tok.text == "pi") {
                return make_const(ConstKind::Pi);
            }
            if (tok.text == "e") {
                return make_const(ConstKind::E);
            }
            throw SyntaxError("Invalid exponent identifier '" + tok.text + "'", tok.pos);
        }
        if (tok.kind == TokenKind::LParen) {
            std::size_t lp_pos = tok.pos;
            consume();
            NodePtr inner = parse_add_sub(depth + 1);
            if (peek().kind != TokenKind::RParen) {
                throw SyntaxError("Expected matching ')' for exponent", lp_pos);
            }
            consume();
            return inner;
        }
        throw SyntaxError("Expected exponent after '^'", tok.pos);
    }

    NodePtr parse_primary(int depth) {
        check_depth(depth, peek().pos);
        const Token& tok = peek();

        if (tok.kind == TokenKind::Number) {
            consume();
            try {
                return make_number_raw(tok.text);
            } catch (const IntervalError& e) {
                throw SyntaxError(e.what(), tok.pos);
            }
        }

        if (tok.kind == TokenKind::Identifier) {
            consume();
            if (tok.text == "x") {
                return make_var();
            }
            if (tok.text == "pi") {
                return make_const(ConstKind::Pi);
            }
            if (tok.text == "e") {
                return make_const(ConstKind::E);
            }
            if (auto fk = lookup_function(tok.text)) {
                NodePtr fn_exp;
                if (peek().kind == TokenKind::Caret) {
                    consume();
                    fn_exp = parse_fn_exponent(depth + 1);
                }
                if (peek().kind != TokenKind::LParen) {
                    throw SyntaxError(
                        "Expected '(' after function '" + tok.text + "'",
                        peek().pos);
                }
                std::size_t lp_pos = peek().pos;
                consume();
                if (peek().kind == TokenKind::RParen) {
                    throw SyntaxError(
                        "Function '" + tok.text + "' requires an argument",
                        peek().pos);
                }
                NodePtr arg = parse_add_sub(depth + 1);
                if (peek().kind != TokenKind::RParen) {
                    throw SyntaxError("Expected matching ')' for '" + tok.text + "(...)'", lp_pos);
                }
                consume();
                NodePtr call = make_func(*fk, std::move(arg));
                if (fn_exp) {
                    return make_pow(std::move(call), std::move(fn_exp), false);
                }
                return call;
            }
            throw SyntaxError("Unknown identifier '" + tok.text + "'", tok.pos);
        }

        if (tok.kind == TokenKind::LParen) {
            std::size_t lp_pos = tok.pos;
            consume();
            if (peek().kind == TokenKind::RParen) {
                throw SyntaxError("Empty parentheses '()' are not allowed", lp_pos);
            }
            NodePtr inner = parse_add_sub(depth + 1);
            if (peek().kind != TokenKind::RParen) {
                throw SyntaxError("Expected matching ')'", lp_pos);
            }
            consume();
            return inner;
        }

        throw SyntaxError(
            tok.kind == TokenKind::End
                ? "Unexpected end of expression"
                : ("Unexpected token '" + tok.text + "'"),
            tok.pos);
    }

    std::vector<Token> tokens_;
    std::size_t pos_{0};
};

// --- Symbolic Differentiation ---

NodePtr diff_node(const NodePtr& n) {
    switch (n->kind) {
        case NodeKind::Number:
        case NodeKind::Const:
            return make_int(0);
        case NodeKind::Var:
            return make_int(1);
        case NodeKind::Neg:
            return make_neg(diff_node(n->left));
        case NodeKind::Add:
            return make_add(diff_node(n->left), diff_node(n->right));
        case NodeKind::Sub:
            return make_sub(diff_node(n->left), diff_node(n->right));
        case NodeKind::Mul:
            return make_add(
                make_mul(diff_node(n->left), n->right),
                make_mul(n->left, diff_node(n->right)));
        case NodeKind::Div:
            return make_div(
                make_sub(
                    make_mul(diff_node(n->left), n->right),
                    make_mul(n->left, diff_node(n->right))),
                make_pow(n->right, make_int(2)));
        case NodeKind::Pow: {
            const NodePtr& u = n->left;
            const NodePtr& v = n->right;
            if (!v->has_x) {
                NodePtr v_minus_1 = make_sub(v, make_int(1));
                return make_mul(
                    make_mul(v, make_pow(u, std::move(v_minus_1))),
                    diff_node(u));
            }
            if (!u->has_x) {
                return make_mul(
                    make_mul(n, make_func(FuncKind::Ln, u)),
                    diff_node(v));
            }
            return make_mul(
                n,
                make_add(
                    make_mul(diff_node(v), make_func(FuncKind::Ln, u)),
                    make_div(make_mul(v, diff_node(u)), u)));
        }
        case NodeKind::Func: {
            const NodePtr& u = n->left;
            NodePtr du = diff_node(u);
            switch (n->func_kind) {
                case FuncKind::Sin:
                    return make_mul(make_func(FuncKind::Cos, u), std::move(du));
                case FuncKind::Cos:
                    return make_mul(make_neg(make_func(FuncKind::Sin, u)), std::move(du));
                case FuncKind::Tan:
                    return make_div(
                        std::move(du),
                        make_pow(make_func(FuncKind::Cos, u), make_int(2)));
                case FuncKind::Asin:
                    return make_div(
                        std::move(du),
                        make_func(FuncKind::Sqrt, make_sub(make_int(1), make_pow(u, make_int(2)))));
                case FuncKind::Acos:
                    return make_div(
                        make_neg(std::move(du)),
                        make_func(FuncKind::Sqrt, make_sub(make_int(1), make_pow(u, make_int(2)))));
                case FuncKind::Atan:
                    return make_div(
                        std::move(du),
                        make_add(make_int(1), make_pow(u, make_int(2))));
                case FuncKind::Sinh:
                    return make_mul(make_func(FuncKind::Cosh, u), std::move(du));
                case FuncKind::Cosh:
                    return make_mul(make_func(FuncKind::Sinh, u), std::move(du));
                case FuncKind::Tanh:
                    return make_div(
                        std::move(du),
                        make_pow(make_func(FuncKind::Cosh, u), make_int(2)));
                case FuncKind::Exp:
                    return make_mul(make_func(FuncKind::Exp, u), std::move(du));
                case FuncKind::Ln:
                    return make_div(std::move(du), u);
                case FuncKind::Log10:
                    return make_div(
                        std::move(du),
                        make_mul(u, make_func(FuncKind::Ln, make_int(10))));
                case FuncKind::Sqrt:
                    return make_div(
                        std::move(du),
                        make_mul(make_int(2), make_func(FuncKind::Sqrt, u)));
                case FuncKind::Cbrt:
                    return make_div(
                        std::move(du),
                        make_mul(make_int(3), make_pow(make_func(FuncKind::Cbrt, u), make_int(2))));
                case FuncKind::Abs:
                    return make_mul(make_func(FuncKind::Sgn, u), std::move(du));
                case FuncKind::Sgn:
                    return make_int(0);
            }
            break;
        }
    }
    return make_int(0);
}

// --- Pretty-Printer ---

enum class Prec {
    AddSub = 1,
    MulDiv = 2,
    Unary = 3,
    Pow = 4,
    Atom = 5
};

int node_prec(const NodePtr& n) noexcept {
    switch (n->kind) {
        case NodeKind::Number:
        case NodeKind::Const:
        case NodeKind::Var:
        case NodeKind::Func:
            return static_cast<int>(Prec::Atom);
        case NodeKind::Pow:
            return static_cast<int>(Prec::Pow);
        case NodeKind::Neg:
            return static_cast<int>(Prec::Unary);
        case NodeKind::Mul:
        case NodeKind::Div:
            return static_cast<int>(Prec::MulDiv);
        case NodeKind::Add:
        case NodeKind::Sub:
            return static_cast<int>(Prec::AddSub);
    }
    return static_cast<int>(Prec::Atom);
}

std::string format_node(const NodePtr& n, int parent_prec, bool parens_on_equal) {
    int my_prec = node_prec(n);
    std::string body;

    switch (n->kind) {
        case NodeKind::Number:
            body = n->raw;
            break;
        case NodeKind::Const:
            body = (n->const_kind == ConstKind::Pi) ? "pi" : "e";
            break;
        case NodeKind::Var:
            body = "x";
            break;
        case NodeKind::Neg:
            body = "-" + format_node(n->left, static_cast<int>(Prec::Unary), false);
            break;
        case NodeKind::Add:
            body = format_node(n->left, static_cast<int>(Prec::AddSub), false)
                 + " + "
                 + format_node(n->right, static_cast<int>(Prec::AddSub), false);
            break;
        case NodeKind::Sub:
            body = format_node(n->left, static_cast<int>(Prec::AddSub), false)
                 + " - "
                 + format_node(n->right, static_cast<int>(Prec::AddSub), true);
            break;
        case NodeKind::Mul: {
            bool rhs_neg = (n->right->kind == NodeKind::Neg);
            body = format_node(n->left, static_cast<int>(Prec::MulDiv), false)
                 + " * "
                 + (rhs_neg
                        ? "(" + format_node(n->right, 0, false) + ")"
                        : format_node(n->right, static_cast<int>(Prec::MulDiv), false));
            break;
        }
        case NodeKind::Div: {
            bool rhs_neg = (n->right->kind == NodeKind::Neg);
            body = format_node(n->left, static_cast<int>(Prec::MulDiv), false)
                 + " / "
                 + (rhs_neg
                        ? "(" + format_node(n->right, 0, false) + ")"
                        : format_node(n->right, static_cast<int>(Prec::MulDiv), true));
            break;
        }
        case NodeKind::Pow: {
            bool rhs_neg = (n->right->kind == NodeKind::Neg);
            body = format_node(n->left, static_cast<int>(Prec::Pow), true)
                 + "^"
                 + (rhs_neg
                        ? "(" + format_node(n->right, 0, false) + ")"
                        : format_node(n->right, static_cast<int>(Prec::Pow), false));
            break;
        }
        case NodeKind::Func:
            body = std::string(func_name(n->func_kind))
                 + "(" + format_node(n->left, 0, false) + ")";
            break;
    }

    if (my_prec < parent_prec || (parens_on_equal && my_prec == parent_prec)) {
        return "(" + body + ")";
    }
    return body;
}

// --- Evaluators ---

long double eval_real_node(const NodePtr& n, long double x) {
    long double res = 0.0L;
    switch (n->kind) {
        case NodeKind::Number:
            return n->real_val;
        case NodeKind::Const:
            return (n->const_kind == ConstKind::Pi)
                ? std::numbers::pi_v<long double>
                : std::numbers::e_v<long double>;
        case NodeKind::Var:
            if (!std::isfinite(x)) {
                throw DomainError("Evaluation point x is not finite");
            }
            return x;
        case NodeKind::Neg:
            res = -eval_real_node(n->left, x);
            break;
        case NodeKind::Add:
            res = eval_real_node(n->left, x) + eval_real_node(n->right, x);
            break;
        case NodeKind::Sub:
            res = eval_real_node(n->left, x) - eval_real_node(n->right, x);
            break;
        case NodeKind::Mul:
            res = eval_real_node(n->left, x) * eval_real_node(n->right, x);
            break;
        case NodeKind::Div: {
            long double num = eval_real_node(n->left, x);
            long double den = eval_real_node(n->right, x);
            if (den == 0.0L) {
                throw DivisionByZeroError("Division by zero in real evaluation");
            }
            res = num / den;
            break;
        }
        case NodeKind::Pow: {
            long double base = eval_real_node(n->left, x);
            long double exp = eval_real_node(n->right, x);
            if (exp == 0.0L) {
                return 1.0L;
            }
            const bool is_int = (std::trunc(exp) == exp && std::abs(exp) <= 1000000.0L);
            if (base == 0.0L && exp < 0.0L) {
                throw DivisionByZeroError("Zero raised to negative power");
            }
            if (!is_int && base < 0.0L) {
                throw DomainError("Negative base in non-integer real power");
            }
            res = std::pow(base, exp);
            break;
        }
        case NodeKind::Func: {
            long double u = eval_real_node(n->left, x);
            switch (n->func_kind) {
                case FuncKind::Sin: res = std::sin(u); break;
                case FuncKind::Cos: res = std::cos(u); break;
                case FuncKind::Tan: res = std::tan(u); break;
                case FuncKind::Asin:
                    if (u < -1.0L || u > 1.0L) {
                        throw DomainError("asin argument outside [-1, 1]");
                    }
                    res = std::asin(u);
                    break;
                case FuncKind::Acos:
                    if (u < -1.0L || u > 1.0L) {
                        throw DomainError("acos argument outside [-1, 1]");
                    }
                    res = std::acos(u);
                    break;
                case FuncKind::Atan: res = std::atan(u); break;
                case FuncKind::Sinh: res = std::sinh(u); break;
                case FuncKind::Cosh: res = std::cosh(u); break;
                case FuncKind::Tanh: res = std::tanh(u); break;
                case FuncKind::Exp: res = std::exp(u); break;
                case FuncKind::Ln:
                    if (u <= 0.0L) {
                        throw DomainError("ln argument must be positive");
                    }
                    res = std::log(u);
                    break;
                case FuncKind::Log10:
                    if (u <= 0.0L) {
                        throw DomainError("log10 argument must be positive");
                    }
                    res = std::log10(u);
                    break;
                case FuncKind::Sqrt:
                    if (u < 0.0L) {
                        throw DomainError("sqrt argument must be non-negative");
                    }
                    res = std::sqrt(u);
                    break;
                case FuncKind::Cbrt: res = std::cbrt(u); break;
                case FuncKind::Abs: res = std::abs(u); break;
                case FuncKind::Sgn:
                    if (u > 0.0L) {
                        res = 1.0L;
                    } else if (u < 0.0L) {
                        res = -1.0L;
                    } else {
                        res = 0.0L;
                    }
                    break;
            }
            break;
        }
    }

    if (!std::isfinite(res)) {
        throw OverflowError("Non-finite result in real evaluation");
    }
    return (res == 0.0L) ? 0.0L : res;
}

Interval eval_interval_node(const NodePtr& n, const Interval& x) {
    switch (n->kind) {
        case NodeKind::Number:
            return n->iv_val;
        case NodeKind::Const:
            return (n->const_kind == ConstKind::Pi) ? Interval::pi() : Interval::e();
        case NodeKind::Var:
            return x;
        case NodeKind::Neg:
            return -eval_interval_node(n->left, x);
        case NodeKind::Add:
            return eval_interval_node(n->left, x) + eval_interval_node(n->right, x);
        case NodeKind::Sub:
            return eval_interval_node(n->left, x) - eval_interval_node(n->right, x);
        case NodeKind::Mul:
            return eval_interval_node(n->left, x) * eval_interval_node(n->right, x);
        case NodeKind::Div:
            return eval_interval_node(n->left, x) / eval_interval_node(n->right, x);
        case NodeKind::Pow: {
            Interval base = eval_interval_node(n->left, x);
            if (auto int_exp = extract_int_constant(n->right)) {
                if (*int_exp >= -1000000LL && *int_exp <= 1000000LL) {
                    return ipow(base, static_cast<int>(*int_exp));
                }
            }
            Interval exp = eval_interval_node(n->right, x);
            return pow(base, exp);
        }
        case NodeKind::Func: {
            Interval u = eval_interval_node(n->left, x);
            switch (n->func_kind) {
                case FuncKind::Sin: return sin(u);
                case FuncKind::Cos: return cos(u);
                case FuncKind::Tan: return tan(u);
                case FuncKind::Asin: return asin(u);
                case FuncKind::Acos: return acos(u);
                case FuncKind::Atan: return atan(u);
                case FuncKind::Sinh: return sinh(u);
                case FuncKind::Cosh: return cosh(u);
                case FuncKind::Tanh: return tanh(u);
                case FuncKind::Exp: return exp(u);
                case FuncKind::Ln: return ln(u);
                case FuncKind::Log10: return log10(u);
                case FuncKind::Sqrt: return sqrt(u);
                case FuncKind::Cbrt: return cbrt(u);
                case FuncKind::Abs: return abs(u);
                case FuncKind::Sgn: return sgn(u);
            }
            break;
        }
    }
    throw std::logic_error("Unhandled expression node kind");
}

}  // namespace

Expression Expression::parse(std::string_view input) {
    auto tokens = tokenize(input);
    Parser parser(std::move(tokens));
    return Expression(parser.parse_top());
}

Expression Expression::derivative() const {
    if (!root_) {
        throw std::logic_error("Cannot differentiate an empty Expression");
    }
    return Expression(diff_node(root_));
}

std::string Expression::to_string() const {
    if (!root_) {
        return "";
    }
    return format_node(root_, 0, false);
}

long double Expression::eval_real(long double x) const {
    if (!root_) {
        throw std::logic_error("Cannot evaluate an empty Expression");
    }
    return eval_real_node(root_, x);
}

Interval Expression::eval_interval(const Interval& x) const {
    if (!root_) {
        throw std::logic_error("Cannot evaluate an empty Expression");
    }
    return eval_interval_node(root_, x);
}

bool Expression::is_constant() const noexcept {
    return root_ && !root_->has_x;
}

bool Expression::depends_on_x() const noexcept {
    return root_ && root_->has_x;
}

}  // namespace newton
