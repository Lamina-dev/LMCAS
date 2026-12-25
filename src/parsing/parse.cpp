#include <lmcas/text.hpp>
#include <lmcas/calculus.hpp>
#include <lmcas/summation.hpp>
#include <lmcas/algebraic.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/scalar_tasks.hpp>
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/number_domains.hpp"
#include "text_names.hpp"

#include <array>
#include <optional>

namespace lmcas {
namespace {
std::optional<Function> text_function(std::string_view name) {
    if (auto function = find_function(name)) return function;
    static constexpr std::pair<std::string_view, Function> names[] = {
        {"re", Function::RealPart}, {"im", Function::ImagPart}, {"conj", Function::Conjugate},
        {"Si", Function::Si}, {"Ci", Function::Ci}, {"Ei", Function::Ei}, {"E1", Function::E1},
        {"lgamma", Function::LogGamma}, {"lambert_w_negative_one", Function::LambertWMinusOne},
    };
    for (const auto &[spelling, function] : names)
        if (name == spelling) return function;
    return std::nullopt;
}

class Parser {
public:
    Parser(std::string_view text, detail::Execution &execution) : text_(text), execution_(execution) {}
    Outcome<Expression> run() {
        auto checked = execution_.input_bytes(text_.size());
        if (!checked) return checked.error();
        checked = execution_.step(text_.size());
        if (!checked) return checked.error();
        auto result = sum();
        if (!result) return result.error();
        spaces();
        if (pos_ != text_.size()) return error("unexpected trailing input");
        return result;
    }
private:
    Failure error(const char *message) const { return {ErrorCode::InvalidArgument, message, pos_}; }
    void spaces() {
        while (pos_ < text_.size() && (text_[pos_] == ' ' || text_[pos_] == '\t' || text_[pos_] == '\r' || text_[pos_] == '\n')) ++pos_;
    }
    bool take(char ch) {
        spaces();
        if (pos_ == text_.size() || text_[pos_] != ch) return false;
        ++pos_;
        return true;
    }
    static bool digit(char ch) { return ch >= '0' && ch <= '9'; }
    static bool letter(char ch) { return (ch >= 'a' && ch <= 'z') || (ch >= 'A' && ch <= 'Z') || ch == '_'; }
    static int hex_digit(char ch) {
        if (digit(ch)) return ch - '0';
        if (ch >= 'a' && ch <= 'f') return ch - 'a' + 10;
        if (ch >= 'A' && ch <= 'F') return ch - 'A' + 10;
        return -1;
    }
    Outcome<std::string> quoted() {
        if (!take('"')) return error("expected quoted name");
        std::string name;
        while (pos_ < text_.size()) {
            const auto ch = static_cast<unsigned char>(text_[pos_]);
            if (ch == '"') { ++pos_; return name; }
            if (ch == '\\') {
                ++pos_;
                if (pos_ == text_.size()) return error("incomplete name escape");
                if (text_[pos_] == '"' || text_[pos_] == '\\') {
                    name.push_back(text_[pos_++]);
                } else if (text_[pos_] == 'x') {
                    ++pos_;
                    unsigned char value = 0;
                    for (int i = 0; i < 2; ++i) {
                        if (pos_ == text_.size()) return error("incomplete hexadecimal escape");
                        const auto digit_value = hex_digit(text_[pos_]);
                        if (digit_value < 0) return error("expected hexadecimal digit");
                        value = static_cast<unsigned char>(value * 16 + digit_value);
                        ++pos_;
                    }
                    name.push_back(static_cast<char>(value));
                } else {
                    return error("unknown name escape");
                }
            } else {
                if (ch < 0x20 || ch > 0x7e) return error("expected printable name byte or escape");
                name.push_back(text_[pos_++]);
            }
        }
        return error("expected closing quote");
    }
    Outcome<std::size_t> unsigned_integer() {
        spaces();
        if (pos_ == text_.size() || !digit(text_[pos_])) return error("expected unsigned integer");
        std::size_t value = 0;
        while (pos_ < text_.size() && digit(text_[pos_])) {
            const auto d = static_cast<std::size_t>(text_[pos_] - '0');
            if (value > (std::numeric_limits<std::size_t>::max() - d) / 10)
                return error("integer parameter out of range");
            value = value * 10 + d;
            ++pos_;
        }
        return value;
    }
    Outcome<Expression> compound(detail::Kind kind, detail::Children children,
        std::size_t rows = 0, std::size_t cols = 0, std::int64_t precision = 0,
        detail::CompoundMetadata metadata = Function::Sin) {
        return structural_ ?
            detail::make_compound(kind, std::move(children), rows, cols, precision, execution_, std::move(metadata)) :
            detail::checked_compound(kind, std::move(children), rows, cols, precision, execution_, std::move(metadata));
    }
    Outcome<Expression> binary(detail::Kind kind, Expression left, Expression right) {
        if (structural_) return compound(kind, {std::move(left), std::move(right)});
        return detail::binary(kind, std::move(left), std::move(right), execution_);
    }
    Outcome<Expression> sum() {
        auto left = product();
        if (!left) return left.error();
        while (true) {
            detail::Kind kind;
            if (take('+')) kind = detail::Kind::Add;
            else if (take('-')) kind = detail::Kind::Subtract;
            else return left;
            auto right = product();
            if (!right) return right.error();
            left = binary(kind, std::move(left).value(), std::move(right).value());
            if (!left) return left.error();
        }
    }
    Outcome<Expression> product() {
        auto left = unary();
        if (!left) return left.error();
        while (true) {
            detail::Kind kind;
            if (take('*')) kind = detail::Kind::Multiply;
            else if (take('/')) kind = detail::Kind::Divide;
            else return left;
            auto right = unary();
            if (!right) return right.error();
            left = binary(kind, std::move(left).value(), std::move(right).value());
            if (!left) return left.error();
        }
    }
    Outcome<Expression> unary() {
        detail::Recursion recursion(execution_);
        if (!recursion) return recursion.error();
        if (take('+')) return unary();
        if (take('-')) {
            auto value = unary();
            if (!value) return value.error();
            if (structural_ && !detail::number(value.value()))
                return compound(detail::Kind::Negate, {std::move(value).value()});
            return detail::unary(detail::Kind::Negate, std::move(value).value(), 0, execution_);
        }
        auto left = atom();
        if (!left) return left.error();
        if (!take('^')) return left;
        auto right = unary();
        if (!right) return right.error();
        return binary(detail::Kind::Power, std::move(left).value(), std::move(right).value());
    }
    Outcome<Expression> declaration() {
        const auto saved = bindings_;
        bindings_.fill(SymbolDomain::Complex);
        auto variable = sum();
        bindings_ = saved;
        return variable;
    }
    Outcome<Expression> bound_body(const Expression &variable, std::optional<BindingDomain> domain = {}) {
        if (variable.kind() != detail::Kind::Symbol) return error("expected binding variable");
        std::optional<detail::AssumptionScope> scope;
        if (domain) scope.emplace(execution_.context(), variable, *domain);
        const auto index = detail::text_constant(variable.symbol_name());
        if (index == bindings_.size()) return sum();
        const auto saved = bindings_[index];
        bindings_[index] = variable.symbol_domain();
        auto body = sum();
        bindings_[index] = saved;
        return body;
    }
    Outcome<Expression> logarithm(Expression value, Expression base) {
        if (!structural_) return scalar::log(std::move(value), std::move(base), execution_.context());
        // Held bodies cannot use outer assumptions or evaluate a branch to decide its domain.
        const auto *b = detail::number(base), *x = detail::number(value);
        if (b && b->is_finite() && !b->is_zero() && !b->is_negative() && (!x || x->is_finite()))
            return compound(detail::Kind::Call, {std::move(value), std::move(base)}, 0, 0, 0, Function::Log);
        auto numerator = compound(detail::Kind::Call, {std::move(value)}, 0, 0, 0, Function::Ln);
        if (!numerator) return numerator.error();
        auto denominator = compound(detail::Kind::Call, {std::move(base)}, 0, 0, 0, Function::Ln);
        if (!denominator) return denominator.error();
        return binary(detail::Kind::Divide, std::move(numerator).value(), std::move(denominator).value());
    }
    Outcome<Expression> atom() {
        spaces();
        if (pos_ == text_.size()) return error("expected expression");
        if (take('(')) {
            auto value = sum();
            if (!value) return value.error();
            if (!take(')')) return error("expected closing parenthesis");
            return value;
        }
        if (digit(text_[pos_]) || text_[pos_] == '.') {
            const auto start = pos_;
            bool digits = false;
            while (pos_ < text_.size() && digit(text_[pos_])) { ++pos_; digits = true; }
            if (pos_ < text_.size() && text_[pos_] == '.') {
                ++pos_;
                while (pos_ < text_.size() && digit(text_[pos_])) { ++pos_; digits = true; }
            }
            if (!digits) return error("expected decimal digits");
            if (pos_ < text_.size() && (text_[pos_] == 'e' || text_[pos_] == 'E')) {
                ++pos_;
                if (pos_ < text_.size() && (text_[pos_] == '+' || text_[pos_] == '-')) ++pos_;
                const auto exponent = pos_;
                while (pos_ < text_.size() && digit(text_[pos_])) ++pos_;
                if (pos_ == exponent) return error("expected exponent digits");
            }
            auto value = detail::Number::exact(text_.substr(start, pos_ - start), execution_);
            if (!value) { auto failure = value.error(); failure.offset += start; return failure; }
            return detail::make_number(std::move(value), execution_);
        }
        if (!letter(text_[pos_])) return error("expected decimal, symbol or constructor");
        const auto start = pos_++;
        while (pos_ < text_.size() && (letter(text_[pos_]) || digit(text_[pos_]))) ++pos_;
        const auto name = text_.substr(start, pos_ - start);
        if (!take('(')) {
            const auto index = detail::text_constant(name);
            if (index == bindings_.size()) return detail::make_symbol(name, execution_);
            if (bindings_[index]) return detail::make_symbol(name, execution_, *bindings_[index]);
            return scalar::constant(name == "I" ? "i" : name, execution_.context());
        }
        if (name == "quantity" || name == "convert_unit") {
            auto value = sum();
            if (!value) return value.error();
            if (!take(',')) return error("expected unit label");
            auto label = quoted();
            if (!label) return label.error();
            if (take(')')) {
                if (name == "convert_unit")
                    return units::convert(std::move(value).value(), label.value(), execution_.context());
                if (structural_) {
                    auto unit = units::resolve(label.value(), execution_.context());
                    if (!unit) return unit.error();
                    auto info = std::make_shared<const units::QuantityInfo>(
                        units::QuantityInfo{std::move(unit).value(), std::move(label).value()});
                    return compound(detail::Kind::Quantity, {std::move(value).value()}, 0, 0, 0, std::move(info));
                }
                return units::quantity(std::move(value).value(), label.value(), execution_.context());
            }
            if (!take(',')) return error("expected exact unit scale");
            const auto previous = structural_;
            structural_ = false;
            auto scale = sum();
            if (!scale) return scale.error();
            std::vector<units::DimensionPower> powers;
            while (!take(')')) {
                if (!take(',')) return error("expected dimension name");
                auto dimension_name = quoted();
                if (!dimension_name) return dimension_name.error();
                if (!take(',')) return error("expected dimension exponent");
                auto exponent = sum();
                if (!exponent) return exponent.error();
                auto checked = execution_.nodes(powers.size() + 2);
                if (!checked) return checked.error();
                powers.push_back({std::move(dimension_name).value(), std::move(exponent).value()});
            }
            structural_ = previous;
            auto dimension = units::dimension(std::move(powers), execution_.context());
            if (!dimension) return dimension.error();
            auto unit = units::definition(std::move(dimension).value(), std::move(scale).value(), execution_.context());
            if (!unit) return unit.error();
            if (name == "convert_unit")
                return units::convert(std::move(value).value(), std::move(label).value(),
                                      std::move(unit).value(), execution_.context());
            auto info = std::make_shared<const units::QuantityInfo>(
                units::QuantityInfo{std::move(unit).value(), std::move(label).value()});
            return compound(detail::Kind::Quantity, {std::move(value).value()}, 0, 0, 0, std::move(info));
        }
        if (name == "relation") {
            auto op = quoted();
            if (!op) return op.error();
            const auto &names = detail::relation_names;
            const auto found = std::find(names.begin(), names.end(), op.value());
            if (found == names.end()) return error("unknown relation operator");
            if (!take(',')) return error("expected left relation operand");
            auto left = sum();
            if (!left) return left.error();
            if (!take(',')) return error("expected right relation operand");
            auto right = sum();
            if (!right) return right.error();
            if (!take(')')) return error("expected closing parenthesis");
            return compound(detail::Kind::Relation,
                {std::move(left).value(), std::move(right).value()}, 0, 0, 0,
                static_cast<RelationOp>(found - names.begin()));
        }
        if (name == "number_domain") {
            auto name = quoted();
            if (!name) return name.error();
            if (!take(')')) return error("expected closing parenthesis");
            const auto &names = detail::number_domain_names;
            const auto found = std::find(names.begin(), names.end(), name.value());
            if (found == names.end()) return error("unknown number domain");
            return sets::number_domain(static_cast<NumberDomain>(found - names.begin()), execution_.context());
        }
        if (name == "transform" || name == "quantifier" || name == "set_builder") {
            auto transform_type = TransformType::Laplace;
            auto quantifier_type = QuantifierType::ForAll;
            if (name != "set_builder") {
                auto type = quoted();
                if (!type) return type.error();
                if (name == "transform") {
                    const auto &names = detail::transform_names;
                    const auto found = std::find(names.begin(), names.end(), type.value());
                    if (found == names.end()) return error("invalid transform type");
                    transform_type = static_cast<TransformType>(found - names.begin());
                } else {
                    const auto &names = detail::quantifier_names;
                    const auto found = std::find(names.begin(), names.end(), type.value());
                    if (found == names.end()) return error("invalid quantifier type");
                    quantifier_type = static_cast<QuantifierType>(found - names.begin());
                }
                if (!take(',')) return error("expected binding variable");
            }
            const auto previous = structural_;
            structural_ = true;
            auto variable = declaration();
            if (!variable) return variable.error();
            if (!take(',')) return error("expected binding domain or target");
            auto outside = sum();
            if (!outside) return outside.error();
            if (!take(',')) return error("expected bound expression");
            auto body = bound_body(variable.value());
            structural_ = previous;
            if (!body) return body.error();
            if (!take(')')) return error("expected closing parenthesis");
            if (name == "transform")
                return transform(transform_type, std::move(variable).value(), std::move(outside).value(),
                    std::move(body).value(), execution_.context());
            if (name == "quantifier")
                return quantifier(quantifier_type, std::move(variable).value(), std::move(outside).value(),
                    std::move(body).value(), execution_.context());
            return set_builder(std::move(variable).value(), std::move(outside).value(),
                std::move(body).value(), execution_.context());
        }
        if (name == "symbol" || name == "value_symbol" || name == "call" || name == "value_call") {
            auto quoted_name = quoted();
            if (!quoted_name) return quoted_name.error();
            if (name == "symbol" || name == "value_symbol") {
                if (!take(')')) return error("expected closing parenthesis");
                return detail::make_symbol(quoted_name.value(), execution_,
                    name == "value_symbol" ? SymbolDomain::Value : SymbolDomain::Complex);
            }
            if (!take(',')) return error("expected function arity");
            auto arity = unsigned_integer();
            if (!arity) return arity.error();
            auto function = detail::make_symbolic_function(quoted_name.value(), arity.value(), execution_,
                name == "value_call" ? SymbolDomain::Value : SymbolDomain::Complex);
            if (!function) return function.error();
            std::vector<Expression> children;
            if (!take(')')) {
                if (!take(',')) return error("expected comma or closing parenthesis");
                while (true) {
                    auto checked = execution_.nodes(children.size() + 2);
                    if (!checked) return checked.error();
                    auto child = sum();
                    if (!child) return child.error();
                    children.push_back(std::move(child).value());
                    if (take(')')) break;
                    if (!take(',')) return error("expected comma or closing parenthesis");
                }
            }
            if (structural_)
                return compound(detail::Kind::Call, std::move(children), 0, 0, 0, std::move(function).value());
            return detail::make_call(std::move(function).value(), std::move(children), execution_);
        }
        if (name == "algebraic_root") {
            auto variable = declaration();
            if (!variable) return variable.error();
            if (variable.value().kind() != ExpressionKind::Symbol) return error("expected algebraic root variable");
            if (!take(',')) return error("expected algebraic root index");
            auto index = unsigned_integer();
            if (!index) return index.error();
            if (!take(',')) return error("expected algebraic polynomial");
            auto polynomial = bound_body(variable.value(), BindingDomain::Complex);
            if (!polynomial) return polynomial.error();
            if (!take(')')) return error("expected closing parenthesis");
            auto root = algebra::algebraic_root(std::move(polynomial).value(),
                std::move(variable).value(), index.value(), execution_.context());
            if (!root) return root.error();
            if (!root.value()) return error("algebraic root requires an exact rational polynomial");
            return std::move(*root.value());
        }
        if (name == "derivative" || name == "limit" || name == "primitive") {
            auto declared_domain = quoted();
            if (!declared_domain) return declared_domain.error();
            if (declared_domain.value() != "real" && declared_domain.value() != "complex")
                return error("expected real or complex binding domain");
            const auto domain = declared_domain.value() == "real" ? BindingDomain::Real : BindingDomain::Complex;
            auto direction = LimitDirection::Both;
            if (name == "limit") {
                if (!take(',')) return error("expected limit direction");
                auto declared_direction = quoted();
                if (!declared_direction) return declared_direction.error();
                const auto found = std::find(detail::limit_direction_names.begin(), detail::limit_direction_names.end(),
                    declared_direction.value());
                if (found == detail::limit_direction_names.end()) return error("expected both, below or above limit direction");
                direction = static_cast<LimitDirection>(found - detail::limit_direction_names.begin());
            }
            if (!take(',')) return error("expected binding variable");
            const auto previous = structural_;
            if (name == "primitive") structural_ = true;
            auto variable = declaration();
            if (!variable) return variable.error();
            if (!take(',')) return error("expected evaluation point");
            auto point = sum();
            if (!point) return point.error();
            if (!take(',')) return error("expected bound expression");
            auto body = bound_body(variable.value(), domain);
            structural_ = previous;
            if (!body) return body.error();
            if (!take(')')) return error("expected closing parenthesis");
            if (name == "limit")
                return limit(std::move(body).value(),
                    {std::move(variable).value(), std::move(point).value(), domain, direction}, execution_.context());
            if (name == "primitive")
                return primitive(std::move(body).value(),
                    {std::move(variable).value(), std::move(point).value(), domain}, execution_.context());
            return derivative(std::move(body).value(),
                {std::move(variable).value(), std::move(point).value(), domain}, execution_.context());
        }
        if (name == "integral" || name == "sum" || name == "product") {
            auto variable = declaration();
            if (!variable) return variable.error();
            if (!take(',')) return error("expected lower bound");
            auto lower = sum();
            if (!lower) return lower.error();
            if (!take(',')) return error("expected upper bound");
            auto upper = sum();
            if (!upper) return upper.error();
            if (!take(',')) return error("expected bound expression");
            const auto previous = structural_;
            if (name != "integral") structural_ = true;
            auto integrand = bound_body(variable.value(),
                name == "integral" ? BindingDomain::Real : BindingDomain::Integer);
            structural_ = previous;
            if (!integrand) return integrand.error();
            if (!take(')')) return error("expected closing parenthesis");
            if (name == "sum")
                return summation(std::move(integrand).value(),
                    {std::move(variable).value(), std::move(lower).value(), std::move(upper).value()},
                    execution_.context());
            if (name == "product")
                return lmcas::product(std::move(integrand).value(),
                    {std::move(variable).value(), std::move(lower).value(), std::move(upper).value()},
                    execution_.context());
            return integral(std::move(integrand).value(),
                {std::move(variable).value(), std::move(lower).value(), std::move(upper).value()},
                execution_.context());
        }
        if (name == "infinity") {
            auto argument = sum();
            if (!argument) return argument.error();
            if (!take(')')) return error("expected closing parenthesis");
            const auto *number = detail::number(argument.value());
            if (!number) return error("infinity requires sign -1 or 1");
            auto sign = number->to_i64(execution_);
            if (!sign) return sign.error();
            if (sign.value() != -1 && sign.value() != 1)
                return error("infinity requires sign -1 or 1");
            return detail::make_number(detail::Number::infinity(
                sign.value() < 0 ? InfinitySign::Negative : InfinitySign::Positive, execution_), execution_);
        }
        if (name == "approximate" || name == "round_result" || name == "evalf") {
            bool final = name != "approximate";
            bool has_mode = false;
            std::array<std::optional<Expression>, 2> arguments;
            std::array<std::string_view, 2> names;
            std::size_t count = 0;
            bool named = false, positional_after_named = false;
            if (!take(')')) {
                while (true) {
                    spaces();
                    const auto argument_start = pos_;
                    std::string_view argument_name;
                    if (pos_ < text_.size() && letter(text_[pos_])) {
                        ++pos_;
                        while (pos_ < text_.size() && (letter(text_[pos_]) || digit(text_[pos_]))) ++pos_;
                        const auto end = pos_;
                        if (take('=')) argument_name = text_.substr(argument_start, end - argument_start);
                        else pos_ = argument_start;
                    }
                    if (argument_name.empty()) positional_after_named |= named;
                    else named = true;
                    if (name == "evalf" && (argument_name == "mode" || (argument_name.empty() && count == 2))) {
                        auto mode = quoted();
                        if (!mode) return mode.error();
                        if (has_mode) return error("duplicate rounding parameter");
                        if (mode.value() != "final" && mode.value() != "step")
                            return error("evalf mode must be 'final' or 'step'");
                        final = mode.value() == "final";
                        has_mode = true;
                    } else {
                        const auto previous = structural_;
                        if (argument_name == "precision" || (argument_name.empty() && count == 1))
                            structural_ = false;
                        auto argument = sum();
                        structural_ = previous;
                        if (!argument) return argument.error();
                        if (count < arguments.size()) {
                            arguments[count] = std::move(argument).value();
                            names[count] = argument_name;
                        }
                        ++count;
                    }
                    if (take(')')) break;
                    if (!take(',')) return error("expected comma or closing parenthesis");
                }
            }
            // Parse every supplied expression before binding parameters.
            if (positional_after_named) return error("positional argument follows named argument");
            if (count > arguments.size()) return error("rounding operation requires two arguments");
            std::array<std::optional<Expression>, 2> bound;
            for (std::size_t i = 0; i < count; ++i) {
                std::size_t slot = i;
                if (!names[i].empty()) {
                    if (names[i] == "value") slot = 0;
                    else if (names[i] == "precision") slot = 1;
                    else return error("unknown rounding parameter");
                }
                if (bound[slot]) return error("duplicate rounding parameter");
                bound[slot] = std::move(arguments[i]);
            }
            if (!bound[0]) return error("missing value parameter");
            if (!bound[1]) return error("missing precision parameter");
            auto parts = detail::numeric_parts(*bound[1], execution_);
            if (!parts) return parts.error();
            if (!parts.value().real || (parts.value().imaginary && !parts.value().imaginary->is_zero()))
                return error("precision must be a positive signed integer");
            auto precision = parts.value().real->to_i64(execution_);
            if (!precision) {
                auto failure = precision.error();
                failure.offset = pos_;
                return failure;
            }
            if (precision.value() <= 0) return error("precision must be a positive signed integer");
            if (structural_)
                return compound(final ? detail::Kind::RoundResult : detail::Kind::Approximate,
                    {std::move(*bound[0])}, 0, 0, precision.value());
            if (name == "evalf" && !final)
                return scalar::approximate_step(std::move(*bound[0]), precision.value(), execution_.context());
            return final ?
                detail::round_result(std::move(*bound[0]), precision.value(), execution_) :
                detail::unary(detail::Kind::Approximate, std::move(*bound[0]), precision.value(), execution_);
        }
        if (name == "strip_base" || name == "strip_display") {
            auto argument = sum();
            if (!argument) return argument.error();
            if (!take(')')) return error("unit stripping requires one argument");
            return name == "strip_base" ? units::strip_base(std::move(argument).value(), execution_.context()) :
                units::strip_display(std::move(argument).value(), execution_.context());
        }
        auto function = text_function(name);
        if (!function && name != "complex" && name != "rational" && name != "vector" && name != "matrix" && name != "tensor" &&
            name != "pow" && name != "exp2" && name != "log2" &&
            name != "finite_set" && name != "interval" && name != "interval_union" &&
            name != "logical_and" && name != "logical_or" && name != "logical_not" &&
            name != "logical_implies" && name != "membership" && name != "piecewise" &&
            name != "nary_add" && name != "nary_multiply")
            return Failure{ErrorCode::UnknownName, "unknown constructor", start};
        std::size_t rows = 0, cols = 0;
        if (name == "matrix") {
            auto row = unsigned_integer();
            if (!row) return row.error();
            if (!take(',')) return error("expected matrix column count");
            auto col = unsigned_integer();
            if (!col) return col.error();
            rows = row.value(); cols = col.value();
            if (!take(',')) {
                if (!take(')')) return error("expected matrix elements or closing parenthesis");
                return compound(detail::Kind::Matrix, {}, rows, cols);
            }
        }
        const auto previous = structural_;
        if (name == "piecewise" || name == "nary_add" || name == "nary_multiply") structural_ = true;
        std::vector<Expression> children;
        if (!take(')')) {
            while (true) {
                auto checked = execution_.nodes(children.size() + 2);
                if (!checked) return checked.error();
                auto child = sum();
                if (!child) return child.error();
                children.push_back(std::move(child).value());
                if (take(')')) break;
                if (!take(',')) return error("expected comma or closing parenthesis");
            }
        }
        structural_ = previous;
        if (name == "tensor") {
            if (children.empty() || children[0].kind() != detail::Kind::Vector)
                return error("tensor requires a dimension vector followed by elements");
            std::vector<std::size_t> dimensions;
            const auto &source = detail::compound(*detail::ExpressionAccess::get(children[0]))->children;
            auto checked = execution_.terms(source.size());
            if (!checked) return checked.error();
            dimensions.reserve(source.size());
            for (const auto &dimension : source) {
                auto parts = detail::numeric_parts(dimension, execution_);
                if (!parts) return parts.error();
                if (!parts.value().real || (parts.value().imaginary && !parts.value().imaginary->is_zero()))
                    return error("tensor dimensions must be nonnegative integers");
                auto size = parts.value().real->to_i64(execution_);
                if (!size) return size.error();
                if (size.value() < 0 || static_cast<std::uint64_t>(size.value()) > std::numeric_limits<std::size_t>::max())
                    return error("tensor dimensions must be nonnegative integers");
                dimensions.push_back(static_cast<std::size_t>(size.value()));
            }
            children.erase(children.begin());
            return detail::make_compound(detail::Kind::Tensor, std::move(children), 0, 0, 0, execution_,
                std::make_shared<const std::vector<std::size_t>>(std::move(dimensions)));
        }
        if (name == "pow") {
            if (children.size() != 2) return error("pow requires two arguments");
            return binary(detail::Kind::Power, std::move(children[0]), std::move(children[1]));
        }
        if (name == "exp2" || name == "log2") {
            if (children.size() != 1) return error("function requires one argument");
            auto two = integer(2, execution_.context());
            if (!two) return two.error();
            if (name == "exp2")
                return binary(detail::Kind::Power, std::move(two).value(), std::move(children[0]));
            return logarithm(std::move(children[0]), std::move(two).value());
        }
        if (function == Function::Log) {
            if (children.size() == 1) function = Function::Ln;
            else if (children.size() == 2)
                return logarithm(std::move(children[0]), std::move(children[1]));
        }
        if (function)
            return structural_ ? compound(detail::Kind::Call, std::move(children), 0, 0, 0, *function) :
                detail::make_call(*function, std::move(children), execution_);
        if (name == "piecewise")
            return detail::make_compound(detail::Kind::Piecewise, std::move(children), 0, 0, 0, execution_);
        if (name == "nary_add" || name == "nary_multiply")
            return detail::make_compound(name == "nary_add" ? detail::Kind::NaryAdd : detail::Kind::NaryMultiply,
                std::move(children), 0, 0, 0, execution_);
        if (name == "logical_and" || name == "logical_or" || name == "logical_not" ||
            name == "logical_implies" || name == "membership") {
            const auto kind = name == "logical_and" ? detail::Kind::LogicalAnd :
                name == "logical_or" ? detail::Kind::LogicalOr :
                name == "logical_not" ? detail::Kind::LogicalNot :
                name == "logical_implies" ? detail::Kind::LogicalImplies : detail::Kind::Membership;
            return compound(kind, std::move(children));
        }
        if (name == "rational") {
            if (children.size() != 2) return error("rational requires two operands");
            if (structural_) {
                const auto *numerator = detail::number(children[0]), *denominator = detail::number(children[1]);
                if (!numerator || !denominator || !numerator->is_finite() || !denominator->is_finite() ||
                    numerator->is_approximate() || denominator->is_approximate() || denominator->is_zero())
                    return compound(detail::Kind::Divide, std::move(children));
            }
            return detail::make_rational(std::move(children[0]), std::move(children[1]), execution_);
        }
        if (name == "interval") {
            if (children.size() != 4) return error("interval requires two endpoints and two closed flags");
            std::array<bool, 2> closed{};
            for (std::size_t i = 0; i < 2; ++i) {
                auto parts = detail::numeric_parts(children[i + 2], execution_);
                if (!parts) return parts.error();
                if (!parts.value().real || (parts.value().imaginary && !parts.value().imaginary->is_zero()))
                    return error("interval closed flags must be zero or one");
                auto flag = parts.value().real->to_i64(execution_);
                if (!flag) return flag.error();
                if (flag.value() != 0 && flag.value() != 1) return error("interval closed flags must be zero or one");
                closed[i] = flag.value() == 1;
            }
            return sets::interval(std::move(children[0]), std::move(children[1]), closed[0], closed[1], execution_.context());
        }
        if (name == "interval_union") return sets::interval_union(std::move(children), execution_.context());
        const auto kind = name == "complex" ? detail::Kind::Complex : name == "vector" ? detail::Kind::Vector :
            name == "finite_set" ? detail::Kind::FiniteSet : detail::Kind::Matrix;
        return compound(kind, std::move(children), rows, cols);
    }
    std::string_view text_;
    detail::Execution &execution_;
    std::size_t pos_ = 0;
    bool structural_ = false;
    std::array<std::optional<SymbolDomain>, detail::text_constants.size()> bindings_{};
};
}

Outcome<Expression> parse(std::string_view text, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        detail::Execution execution(context);
        return Parser(text, execution).run();
    });
}
} // namespace lmcas
