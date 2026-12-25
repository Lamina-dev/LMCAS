#include "exponential.hpp"
#include "algebraic.hpp"
#include "algebra/sparse_polynomial.hpp"

#include <lmcas/multivariate.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/relations.hpp>
#include <lmcas/scalar_tasks.hpp>

#include <algorithm>
#include <map>
#include <set>

namespace lmcas::calculus::primitive_detail {
namespace {
using Kind = ExpressionKind;
using algebra::sparse_detail::Monomial;
using algebra::sparse_detail::Polynomial;
using algebra::sparse_detail::SparseWork;

// Free parameters are indeterminates with derivative zero. They can enter
// positive identities, but not the constant field of a negative decision.
bool generators(RealPrimitiveWork &work, const Expression &value, const Expression &variable,
    std::vector<Expression> &calls) {
    detail::Recursion recursion(work.execution());
    if (!recursion) throw recursion.error();
    work.step();
    if (value.precision() || value.quantity()) return false;
    switch (value.kind()) {
    case Kind::Number: return true;
    case Kind::Symbol:
        if (same_structure(value, variable)) return true;
        [[fallthrough]];
    case Kind::Call:
        if (value.kind() == Kind::Call && value.function() != Function::Exp &&
            value.function() != Function::Ln) return false;
        for (const auto &call : calls)
            if (take(detail::structural_equal(value, call, work.execution()))) return true;
        if (value.kind() == Kind::Call && !generators(work, take(value.child(0)), variable, calls)) return false;
        take(work.execution().terms(calls.size() + 1));
        calls.push_back(value);
        return true;
    case Kind::Power: {
        const auto power = take(value.child(1)).number_properties();
        if (!power || !power->integer) return false;
        break;
    }
    case Kind::Add: case Kind::Subtract: case Kind::Multiply: case Kind::Divide:
    case Kind::NaryAdd: case Kind::NaryMultiply: case Kind::Negate: break;
    default: return false;
    }
    for (std::size_t i = 0; i < value.child_count(); ++i)
        if (!generators(work, take(value.child(i)), variable, calls)) return false;
    return true;
}

struct Fraction {
    Polynomial numerator, denominator;
};

struct ExponentialReduction {
    const Fraction &phase;
    Polynomial numerator, denominator, divisor, candidate, residual;
};

// Generators are in dependency order; x is last. All field identities are
// checked over Q before restoring calls, never under a symbolic pivot guard.
class DifferentialField : public SparseWork {
public:
    DifferentialField(RealPrimitiveWork &work, const std::vector<Expression> &variables,
        const std::vector<Expression> &calls)
        : SparseWork(variables, algebra::MonomialOrder::Lex, work.context()),
          work_(work), original_(calls), calls_(calls), x_(calls.size()) {}

    std::optional<DifferentialIntegral> reduce(const Expression &value, IntegralGoal goal) {
        auto source = project(value);
        if (source.numerator.empty()) return PrimitiveParts{zero_, zero_, true, PrimitiveForm::Preserve};
        bool laurent = base_monomial(source.denominator);
        storage(x_);
        std::vector<Fraction> arguments;
        for (const auto &call : calls_) {
            if (call.kind() == Kind::Symbol) {
                laurent = false;
                arguments.push_back({{}, constant(one_)});
                continue;
            }
            auto argument = project(take(call.child(0)));
            laurent = laurent && call.function() == Function::Exp &&
                in_base(argument.numerator) && in_base(argument.denominator);
            arguments.push_back(std::move(argument));
        }
        if (laurent) return modes(std::move(source), arguments, goal);
        if (x_ > 1 && dependencies(arguments)) source = project(value);
        return tower(std::move(source), arguments, goal);
    }

private:
    bool base_monomial(const Polynomial &value) {
        for (std::size_t i = 0; i < x_; ++i)
            if (compare(value.front().powers, value.back().powers, i)) return false;
        return true;
    }
    bool in_base(const Polynomial &value) {
        if (value.empty()) return true;
        for (std::size_t i = 0; i < x_; ++i)
            if (!zero(value.front().powers, i)) return false;
        return true;
    }
    bool scalar(const Polynomial &value) {
        return value.size() == 1 && zero(degree(value.front().powers));
    }
    void scale(Polynomial &value, const Expression &factor) {
        for (auto &term : value) {
            step();
            term.coefficient = take(multiply(term.coefficient, factor, context()));
        }
    }
    void combine(Polynomial &left, Polynomial right, bool subtract = false) {
        for (auto &term : right) {
            step();
            if (subtract) term.coefficient = take(negate(term.coefficient, context()));
            insert(left, std::move(term.powers), std::move(term.coefficient));
        }
    }
    Expression ratio(const Polynomial &left, const Polynomial &right) {
        if (left.empty() || left.size() != right.size()) throw Unsupported{};
        const auto factor = take(divide(left.front().coefficient, right.front().coefficient, context()));
        for (std::size_t i = 0; i < left.size(); ++i) {
            step();
            if (compare(left[i].powers, right[i].powers) ||
                compare(left[i].coefficient, take(multiply(right[i].coefficient, factor, context()))))
                throw Unsupported{};
        }
        return factor;
    }
    void cancel(Fraction &value) {
        if (value.denominator.empty()) throw Failure{ErrorCode::Domain, "zero differential field divisor"};
        if (value.numerator.empty()) {
            value.denominator = constant(one_);
            return;
        }
        if (scalar(value.denominator) || scalar(value.numerator)) return;
        const auto common = monic_gcd(copy(value.numerator), copy(value.denominator));
        if (!scalar(common)) {
            value.numerator = quotient(std::move(value.numerator), common);
            value.denominator = quotient(std::move(value.denominator), common);
        }
    }
    Fraction project(const Expression &value) {
        // rational_form treats aggregate operations as atoms. Expose their
        // divisors while replacing the calls, before expanding any products.
        const auto replace = [&](const auto &self, const Expression &source) -> Expression {
            detail::Recursion recursion(execution_);
            if (!recursion) throw recursion.error();
            step();
            if (source.kind() == Kind::Call || (source.kind() == Kind::Symbol &&
                !same_structure(source, variables_[x_]))) {
                for (std::size_t i = 0; i < x_; ++i)
                    if (take(detail::structural_equal(source, original_[i], execution_)))
                        return i < images_.size() ? images_[i] : variables_[i];
                throw Failure{ErrorCode::InternalInvariant, "missing differential field generator"};
            }
            const auto kind = source.kind();
            if (kind == Kind::NaryAdd || kind == Kind::NaryMultiply) {
                const auto operation = kind == Kind::NaryAdd ? Kind::Add : Kind::Multiply;
                if (!source.child_count()) return kind == Kind::NaryAdd ? zero_ : one_;
                auto result = self(self, take(source.child(0)));
                for (std::size_t i = 1; i < source.child_count(); ++i)
                    result = binary(operation, result, self(self, take(source.child(i))));
                return result;
            }
            if (!source.child_count()) return source;
            const auto left = take(source.child(0));
            auto a = self(self, left);
            const bool changed = detail::ExpressionAccess::get(left) != detail::ExpressionAccess::get(a);
            if (kind == Kind::Negate) return changed ? take(negate(std::move(a), context())) : source;
            const auto right = take(source.child(1));
            auto b = self(self, right);
            return changed || detail::ExpressionAccess::get(right) != detail::ExpressionAccess::get(b) ?
                binary(kind, a, b) : source;
        };
        const auto form = take(semantics::detail::rational_form(replace(replace, value), context()));
        if (!form) throw Unsupported{};
        Fraction result{input(form->numerator), form->denominator ? input(*form->denominator) : constant(one_)};
        cancel(result);
        return result;
    }
    // A vector of logarithmic partial derivatives detects multiplicative
    // relations up to a constant. Pack the vector in the as-yet unused axis i.
    // Unit leading ratios and positivity on the real chart fix that constant.
    Fraction log_gradient(const Fraction &p, std::size_t i) {
        const auto &n = p.numerator, &d = p.denominator;
        Polynomial gradient;
        for (std::size_t j = 0; j <= x_; ++j) {
            auto term = multiply_polynomials(partial(n, j), d);
            combine(term, multiply_polynomials(partial(d, j), n), true);
            if (term.empty()) continue;
            const auto axis = take(numbers::from_unsigned(j, context()));
            for (auto &entry : term) set_power(entry.powers, i, axis);
            combine(gradient, std::move(term));
        }
        return {std::move(gradient), multiply_polynomials(n, d)};
    }

    // Eliminate over Q, not the lower function field. A pivot is the
    // leading Laurent monomial of a fraction, so clearing denominators
    // cannot change which rows cancel.
    std::optional<std::vector<Expression>> relation(const std::vector<Fraction> &arguments, std::size_t i) {
        const auto kind = calls_[i].function();
        if (std::none_of(calls_.begin(), calls_.begin() + i, [&](const auto &call) {
                return call.function() == kind;
            })) return {};
        struct Row {
            Fraction value;
            std::vector<Expression> weights;
        };
        const auto less = [&](const Monomial &a, const Monomial &b) { return compare(a, b) < 0; };
        std::map<Monomial, Row, decltype(less)> pivots(less);
        for (std::size_t j = 0; j <= i; ++j) {
            if (calls_[j].function() != kind) continue;
            const auto &p = arguments[j];
            if (kind == Function::Ln) {
                if (p.numerator.empty()) throw Unsupported{};
                auto a = p.numerator.front().coefficient, b = p.denominator.front().coefficient;
                if (compare(a, b) && !zero(take(add(a, b, context())))) continue;
            }
            auto row = kind == Function::Ln ? log_gradient(p, i) :
                Fraction{copy(p.numerator), copy(p.denominator)};
            storage(product(i, sum(pivots.size(), 1)));
            std::vector<Expression> weights(i, zero_);
            if (j < i) weights[j] = take(negate(one_, context()));
            while (!row.numerator.empty()) {
                auto key = difference(row.numerator.front().powers, row.denominator.front().powers);
                const auto it = pivots.find(key);
                if (it == pivots.end()) {
                    if (j == i) return {};
                    pivots.emplace(std::move(key), Row{std::move(row), std::move(weights)});
                    break;
                }
                const auto &pivot = it->second;
                const auto &v = pivot.value;
                auto left = multiply_polynomials(row.numerator, v.denominator);
                auto right = multiply_polynomials(v.numerator, row.denominator);
                const auto factor = take(divide(left.front().coefficient, right.front().coefficient, context()));
                scale(right, factor);
                combine(left, std::move(right), true);
                row = {std::move(left), multiply_polynomials(row.denominator, v.denominator)};
                cancel(row);
                for (std::size_t k = 0; k < i; ++k)
                    if (!zero(pivot.weights[k])) weights[k] = take(subtract(weights[k],
                        take(multiply(factor, pivot.weights[k], context())), context()));
            }
            if (j == i) return weights;
        }
        return {};
    }

    // Replace exp(g) by exp(g/d)^d throughout the lower tower, including
    // arguments of already constructed nested generators.
    void refine(std::vector<Fraction> &arguments, std::size_t j, std::size_t i, const Expression &d) {
        auto &p = arguments[j];
        scale(p.numerator, take(divide(one_, d, context())));
        calls_[j] = take(apply(Function::Exp, restore(phase_expression(p)), context()));
        restore_.clear();
        const auto replacement = take(rule(variables_[j], binary(Kind::Power, variables_[j], d), context()));
        for (std::size_t k = j; k < i; ++k) {
            images_[k] = take(substitute(images_[k], replacement, context()));
            for (auto *part : {&arguments[k].numerator, &arguments[k].denominator})
                for (auto &term : *part)
                    if (!zero(term.powers, j)) set_power(term.powers, j,
                        take(multiply(power_at(term.powers, j), d, context())));
        }
    }

    bool dependencies(std::vector<Fraction> &arguments) {
        bool changed = false;
        images_.reserve(x_);
        for (std::size_t i = 0; i < x_; ++i) {
            const auto &call = original_[i];
            auto image = variables_[i];
            if (call.kind() == Kind::Call) {
                const auto argument = take(call.child(0));
                if (changed) arguments[i] = project(argument);
                auto &p = arguments[i];
                const bool exponential = call.function() == Function::Exp;
                auto factor = one_;
                // Remove integral logarithmic derivatives from a mixed
                // phase before bounding the poles of the Risch equation.
                if (exponential && scalar(p.denominator)) {
                    auto out = p.numerator.begin();
                    for (auto it = out; it != p.numerator.end(); ++it) {
                        std::size_t j = 0;
                        while (j < i && zero(it->powers, j)) ++j;
                        if (j < i && calls_[j].function() == Function::Ln && !compare(degree(it->powers), one_)) {
                            const auto k = take(divide(it->coefficient, p.denominator.front().coefficient, context()));
                            if (k.number_properties()->integer) {
                                factor = binary(Kind::Multiply, factor,
                                    binary(Kind::Power, phase_expression(arguments[j]), k));
                                continue;
                            }
                        }
                        if (out != it) *out = std::move(*it);
                        ++out;
                    }
                    p.numerator.erase(out, p.numerator.end());
                }
                if (!exponential && argument.function() == Function::Exp) {
                    image = phase_expression(project(take(argument.child(0))));
                } else if (exponential && p.numerator.empty()) {
                    image = one_;
                } else if (auto weights = relation(arguments, i)) {
                    image = exponential ? one_ : zero_;
                    for (std::size_t j = 0; j < i; ++j) {
                        const auto &k = (*weights)[j];
                        if (zero(k)) continue;
                        if (!exponential) {
                            image = binary(Kind::Add, image, binary(Kind::Multiply, k, variables_[j]));
                            continue;
                        }
                        const auto parts = take(numbers::rational_parts(k, context()));
                        if (compare(parts.denominator, one_)) {
                            refine(arguments, j, i, parts.denominator);
                            const auto replacement = take(rule(variables_[j],
                                binary(Kind::Power, variables_[j], parts.denominator), context()));
                            factor = take(substitute(factor, replacement, context()));
                        }
                        image = binary(Kind::Multiply, image, binary(Kind::Power, variables_[j], parts.numerator));
                    }
                }
                if (!same_structure(image, variables_[i])) {
                    calls_[i] = variables_[i];
                    restore_.clear();
                } else if (!same_structure(factor, one_)) {
                    calls_[i] = take(apply(Function::Exp, restore(phase_expression(p)), context()));
                    restore_.clear();
                }
                if (!same_structure(factor, one_)) image = binary(Kind::Multiply, factor, image);
            }
            changed = changed || !same_structure(image, variables_[i]);
            images_.push_back(std::move(image));
        }
        return changed;
    }

    // Keep pole factors visible to source-domain and derivative checks.
    // A factor independent of the selected generator remains in the content.
    Expression divisor_expression(const Polynomial &d, std::size_t first = 0) {
        detail::Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        auto divisor = expression(d);
        if (d.size() < 2) return divisor;
        for (std::size_t i = first; i < variables_.size(); ++i) {
            if (std::none_of(d.begin(), d.end(), [&](const auto &term) {
                    return compare(power_at(term.powers, i), one_) > 0;
                })) continue;
            const auto split = take(algebra::multivariate_square_free_decompose(
                divisor, variables_[i], variables_, context()));
            if (!split || split->components.size() < 2) continue;
            auto product = split->coefficient;
            if (!product.number_properties() && i + 1 < variables_.size())
                product = divisor_expression(input(product), i + 1);
            for (std::size_t j = 0; j < split->components.size(); ++j) {
                auto factor = split->components[j];
                if (same_structure(factor, one_)) continue;
                if (j) factor = binary(Kind::Power, factor, take(numbers::from_unsigned(j + 1, context())));
                product = same_structure(product, one_) ? factor : binary(Kind::Multiply, product, factor);
            }
            return product;
        }
        return divisor;
    }
    Expression ratio_expression(const Polynomial &n, const Polynomial &d) {
        if (scalar(d) && !compare(d.front().coefficient, one_)) return expression(n);
        return binary(Kind::Divide, expression(n), divisor_expression(d));
    }
    Expression phase_expression(const Fraction &phase) {
        return ratio_expression(phase.numerator, phase.denominator);
    }
    Expression fraction(const Polynomial &numerator, const Polynomial &denominator, const Expression &t) {
        if (numerator.empty()) return zero_;
        auto product = work_.arithmetic(Kind::Multiply, expression(numerator), t);
        if (scalar(denominator) && !compare(denominator.front().coefficient, one_)) return product;
        return work_.arithmetic(Kind::Divide, product, divisor_expression(denominator));
    }

    Fraction phase(const Monomial &powers, const Monomial &divisor, const std::vector<Fraction> &arguments) {
        Fraction result{{}, constant(one_)};
        for (std::size_t i = 0; i < x_; ++i) {
            if (!compare(powers, divisor, i)) continue;
            const auto factor = take(subtract(power_at(powers, i), power_at(divisor, i), context()));
            const auto &p = arguments[i];
            auto term = multiply_polynomials(p.numerator, result.denominator);
            scale(term, factor);
            result.numerator = multiply_polynomials(result.numerator, p.denominator);
            combine(result.numerator, std::move(term));
            result.denominator = multiply_polynomials(result.denominator, p.denominator);
        }
        cancel(result);
        const auto &lc = result.denominator.front().coefficient;
        if (compare(lc, one_)) {
            const auto factor = take(divide(one_, lc, context()));
            scale(result.numerator, factor);
            scale(result.denominator, factor);
        }
        return result;
    }

    bool same(const Polynomial &a, const Polynomial &b) {
        step();
        if (a.size() != b.size()) return false;
        for (std::size_t i = 0; i < a.size(); ++i)
            if (compare(a[i].powers, b[i].powers) || compare(a[i].coefficient, b[i].coefficient)) return false;
        return true;
    }

    Expression base_primitive(const Polynomial &n, const Polynomial &d) {
        if (scalar(d)) {
            Polynomial result;
            for (const auto &term : n) {
                auto powers = copy(term.powers);
                increment(powers, x_);
                const auto factor = take(multiply(d.front().coefficient, power_at(powers, x_), context()));
                push_term(result, {std::move(powers), take(divide(term.coefficient, factor, context()))});
            }
            return expression(result);
        }
        const auto value = ratio_expression(n, d);
        const auto result = rational_primitive(work_, value, variables_[x_]);
        if (!result || !work_.is_zero(result->remainder) ||
            (!result->certified && !work_.primitive_certificate(*result, value, variables_[x_]))) throw Unsupported{};
        return result->primitive;
    }

    std::optional<DifferentialIntegral> modes(Fraction source, const std::vector<Fraction> &arguments,
        IntegralGoal goal) {
        struct Mode { Fraction phase; Polynomial coefficient; };
        std::vector<Mode> modes;
        auto &denominator = source.denominator;
        // Collect equal phases *before* deciding any component. After choosing
        // a Z-basis for the phases modulo constants, the exponentials are
        // independent Laurent monomials. Each nonconstant mode needs its own
        // rational solution; log derivatives cannot supply a Laurent tail.
        for (auto it = source.numerator.begin(); it != source.numerator.end();) {
            auto p = phase(it->powers, denominator.front().powers, arguments);
            auto end = it + 1;
            while (end != source.numerator.end()) {
                std::size_t i = 0;
                while (i < x_ && !compare(it->powers, end->powers, i)) ++i;
                if (i != x_) break;
                ++end;
            }
            auto mode = std::find_if(modes.begin(), modes.end(), [&](const Mode &m) {
                return same(m.phase.denominator, p.denominator) && same(m.phase.numerator, p.numerator);
            });
            if (mode == modes.end()) {
                extent(sum(modes.size(), 1));
                modes.push_back({std::move(p), {}});
                mode = modes.end() - 1;
            }
            for (; it != end; ++it) {
                step(x_ + 1);
                for (std::size_t i = 0; i < x_; ++i) set_power(it->powers, i, zero_);
                insert(mode->coefficient, std::move(it->powers), std::move(it->coefficient));
            }
        }
        for (auto &term : denominator) {
            step(x_ + 1);
            for (std::size_t i = 0; i < x_; ++i) set_power(term.powers, i, zero_);
        }
        auto result = zero_;
        for (auto &mode : modes) {
            if (mode.coefficient.empty()) continue;
            const auto &p = mode.phase;
            if (p.numerator.empty() || (scalar(p.numerator) && scalar(p.denominator))) {
                auto primitive = base_primitive(mode.coefficient, denominator);
                if (!p.numerator.empty()) primitive = work_.arithmetic(Kind::Multiply, primitive,
                    work_.function(Function::Exp, phase_expression(p)));
                result = work_.arithmetic(Kind::Add, result, primitive);
                continue;
            }
            Fraction coefficient{std::move(mode.coefficient), modes.size() == 1 ?
                std::move(denominator) : copy(denominator)};
            if (modes.size() > 1) cancel(coefficient);
            const auto reduction = solve(p, std::move(coefficient));
            if (goal == IntegralGoal::Elementary && !reduction.residual.empty()) {
                // A constant phase offset introduces a new coefficient e^c.
                // Do not infer independence over that larger constant field.
                for (const auto &other : modes) {
                    if (&mode == &other || !same(other.phase.denominator, p.denominator)) continue;
                    auto difference = copy(other.phase.numerator);
                    combine(difference, copy(p.numerator), true);
                    if (difference.empty()) throw Unsupported{};
                    auto scaled = copy(p.denominator);
                    scale(scaled, difference.front().coefficient);
                    if (same(difference, scaled)) throw Unsupported{};
                }
                return ExponentialObstruction{phase_expression(p), expression(reduction.numerator),
                    expression(reduction.denominator), expression(reduction.divisor),
                    expression(reduction.candidate), expression(reduction.residual), {}};
            }
            auto parts = primitive_parts(reduction);
            if (modes.size() == 1) return parts;
            if (!parts || !work_.is_zero(parts->remainder)) return {};
            result = work_.arithmetic(Kind::Add, result, parts->primitive);
        }
        return PrimitiveParts{std::move(result), zero_, true, PrimitiveForm::Preserve};
    }

    // With P'=S/T reduced, each finite pole of P' has order e >= 2.
    // For ord_h Q=m, ord_h R >= e-m there, and >= 1-m at other
    // denominator roots. Therefore R=q U/Q, q=lcm(rad Q,T).
    ExponentialReduction solve(const Fraction &p, Fraction source) {
        auto &n = source.numerator, &d = source.denominator;
        auto s = multiply_polynomials(partial(p.numerator, x_), p.denominator);
        combine(s, multiply_polynomials(partial(p.denominator, x_), p.numerator), true);
        Fraction slope{std::move(s), multiply_polynomials(p.denominator, p.denominator)};
        cancel(slope);
        const auto &t = slope.denominator;
        auto dd = partial(d, x_);
        auto w = dd.empty() ? constant(one_) : monic_gcd(copy(d), copy(dd));
        auto q = quotient(copy(d), w);
        auto extra = scalar(t) ? constant(one_) : quotient(copy(t), monic_gcd(copy(t), copy(q)));
        auto logarithmic = quotient(std::move(dd), w);
        if (!scalar(extra)) {
            q = multiply_polynomials(q, extra);
            logarithmic = multiply_polynomials(logarithmic, extra);
            const auto common = monic_gcd(copy(w), copy(extra));
            w = quotient(std::move(w), common);
            extra = quotient(std::move(extra), common);
        }
        auto c = multiply_polynomials(slope.numerator, quotient(copy(q), t));
        combine(c, partial(q, x_));
        combine(c, std::move(logarithmic), true);
        // At infinity L(U)=q U'+c U is triangular. If P is bounded,
        // the leading coefficient vanishes at just k=deg Q-deg q.
        const bool bounded = compare(p.numerator.front().powers, p.denominator.front().powers, x_) <= 0;
        const auto dq = power_at(q.front().powers, x_);
        const auto offset = bounded ? take(subtract(dq, one_, context())) : power_at(c.front().powers, x_);
        const auto resonance = take(subtract(power_at(d.front().powers, x_), dq, context()));
        const auto image = [&](const Polynomial &u) {
            auto value = multiply_polynomials(c, u);
            combine(value, multiply_polynomials(q, partial(u, x_)));
            return value;
        };
        const auto reduce = [&](Polynomial &rhs, Polynomial &u) {
            Polynomial skipped;
            while (!rhs.empty() && compare(power_at(rhs.front().powers, x_), offset) >= 0) {
                auto powers = identity();
                const auto k = take(subtract(power_at(rhs.front().powers, x_), offset, context()));
                set_power(powers, x_, k);
                if (bounded && !compare(k, resonance)) {
                    // This coefficient is outside the image even when lower
                    // degree terms remain reducible.
                    push_term(skipped, std::move(rhs.front()));
                    step(rhs.size());
                    rhs.erase(rhs.begin());
                    continue;
                }
                auto lc = bounded ? take(multiply(q.front().coefficient,
                    take(subtract(k, resonance, context())), context())) : c.front().coefficient;
                auto factor = take(divide(rhs.front().coefficient, lc, context()));
                Polynomial term;
                insert(term, copy(powers), factor);
                combine(rhs, image(term), true);
                insert(u, std::move(powers), std::move(factor));
            }
            combine(rhs, std::move(skipped));
        };
        Polynomial candidate;
        auto residual = copy(n);
        reduce(residual, candidate);
        if (bounded && compare(resonance, zero_) >= 0 && !residual.empty()) {
            // Reduce the exceptional column by the ordinary lower ones. Its
            // new pivot is below offset (a nonconstant exp(P) has no rational inverse).
            auto powers = identity();
            set_power(powers, x_, resonance);
            Polynomial u;
            insert(u, std::move(powers), one_);
            auto column = image(u);
            scale(column, take(negate(one_, context())));
            reduce(column, u);
            if (column.empty()) throw Failure{ErrorCode::InternalInvariant, "singular exponential equation"};
            for (const auto &term : residual) {
                if (compare(term.powers, column.front().powers)) continue;
                const auto factor = take(divide(term.coefficient, column.front().coefficient, context()));
                scale(column, factor);
                scale(u, factor);
                combine(residual, std::move(column), true);
                combine(candidate, std::move(u), true);
                break;
            }
        }
        if (!scalar(extra)) candidate = multiply_polynomials(extra, candidate);

        // Verify T Q (B' W - B W') + Q S B W = T (N-E) W².
        auto change = multiply_polynomials(partial(candidate, x_), w);
        combine(change, multiply_polynomials(candidate, partial(w, x_)), true);
        change = multiply_polynomials(change, t);
        combine(change, multiply_polynomials(slope.numerator, multiply_polynomials(candidate, w)));
        auto check = multiply_polynomials(d, change);
        auto difference = copy(n);
        combine(difference, copy(residual), true);
        combine(check, multiply_polynomials(multiply_polynomials(difference, t), multiply_polynomials(w, w)), true);
        if (!check.empty()) throw Failure{ErrorCode::InternalInvariant, "exponential reduction identity failed"};
        return {p, std::move(n), std::move(d), std::move(w), std::move(candidate), std::move(residual)};
    }

    Polynomial derivative(const Polynomial &p, const std::vector<Polynomial> &delta) {
        Polynomial result;
        for (std::size_t i = 0; i < delta.size(); ++i) {
            step();
            if (!delta[i].empty()) combine(result, multiply_polynomials(delta[i], partial(p, i)));
        }
        return result;
    }

    // Clear the derivation denominators one extension at a time. If δ=L D
    // and g=u/v, the new component is δg/g for log(g), z δg for exp(g).
    std::vector<Polynomial> derivation(const std::vector<Fraction> &arguments,
        std::vector<Polynomial> &multipliers) {
        storage(variables_.size());
        std::vector<Polynomial> delta(variables_.size());
        delta[x_] = constant(one_);
        for (std::size_t i = 0; i < x_; ++i) {
            if (calls_[i].kind() == Kind::Symbol) continue;
            const auto &u = arguments[i].numerator, &v = arguments[i].denominator;
            auto change = multiply_polynomials(derivative(u, delta), v);
            combine(change, multiply_polynomials(derivative(v, delta), u), true);
            const bool logarithm = calls_[i].function() == Function::Ln;
            Fraction rate{std::move(change), multiply_polynomials(logarithm ? u : v, v)};
            cancel(rate);
            if (!logarithm)
                for (auto &term : rate.numerator) { step(); set_power(term.powers, i, one_); }
            if (!scalar(rate.denominator) || compare(rate.denominator.front().coefficient, one_)) {
                for (auto &component : delta) {
                    step();
                    if (!component.empty()) component = multiply_polynomials(component, rate.denominator);
                }
                multipliers[i] = std::move(rate.denominator);
            }
            delta[i] = std::move(rate.numerator);
        }
        return delta;
    }

    struct Column {
        Polynomial image, numerator, residue;
    };

    // Solve q δB + c B + a W δq = L N in the monomial basis. Only visit
    // columns connected to a missing pivot, not the dense degree box. Keep
    // the transformations: a zero residual gives B/W + a log|q| directly.
    std::optional<Column> exact_part(Polynomial target, const Polynomial &w, const Polynomial &q,
        const std::vector<Polynomial> &delta, const Polynomial &c, const Polynomial &logarithm) {
        const auto degrees = [&](const Polynomial &p) {
            auto bounds = identity();
            for (const auto &term : p) bounds = lcm(bounds, term.powers);
            return bounds;
        };
        // At a primitive generator D can lower the degree once. At an
        // exponential generator its logarithmic derivative preserves it.
        // In a dependent or nested tower this is a search bound only.
        auto bounds = degrees(w);
        const auto excess = difference(degrees(target), degrees(q));
        for (std::size_t i = 0; i <= x_; ++i) {
            if (compare(excess, bounds, i) > 0) set_power(bounds, i, power_at(excess, i));
            if (i == x_ || calls_[i].function() == Function::Ln)
                increment(bounds, i);
        }
        const auto less = [&](const Monomial &a, const Monomial &b) { return compare(a, b) < 0; };
        std::map<Monomial, Column, decltype(less)> pivots(less);
        std::set<Monomial, decltype(less)> visited(less), rows(less);
        std::vector<const Monomial *> pending;
        const auto enqueue = [&](const Monomial &powers) {
            const auto [row, inserted] = rows.insert(powers);
            if (inserted) {
                extent(product(rows.size(), variables_.size()));
                pending.push_back(&*row);
            }
        };
        const auto reduce = [&](Column &column) {
            Polynomial scratch;
            const auto shift = identity();
            while (!column.image.empty()) {
                const auto it = pivots.find(column.image.front().powers);
                if (it == pivots.end()) return;
                const auto &pivot = it->second;
                const auto factor = take(negate(take(divide(column.image.front().coefficient,
                    pivot.image.front().coefficient, context())), context()));
                add_multiple(column.image, 0, pivot.image, 0, shift, factor, scratch);
                add_multiple(column.numerator, 0, pivot.numerator, 0, shift, factor, scratch);
                if (!pivot.residue.empty())
                    add_multiple(column.residue, 0, pivot.residue, 0, shift, factor, scratch);
            }
        };
        const auto extend = [&](Column column) {
            for (const auto &term : column.image) enqueue(term.powers);
            reduce(column);
            if (column.image.empty()) return;
            auto key = copy(column.image.front().powers);
            extent(product(sum(pivots.size(), 1), variables_.size()));
            pivots.emplace(std::move(key), std::move(column));
        };
        // The constant field also contains the free parameters. Generate
        // their monomials only when a row of the log column needs one.
        std::set<Monomial, decltype(less)> residues(less);
        if (!logarithm.empty()) {
            extend({copy(logarithm), {}, constant(one_)});
            residues.insert(identity());
        }
        scale(target, take(negate(one_, context())));
        Column solution{std::move(target), {}, {}};
        reduce(solution);
        while (!solution.image.empty()) {
            enqueue(solution.image.front().powers);
            if (pending.empty()) return {};
            const auto &row = *pending.back();
            pending.pop_back();
            for (const auto &term : logarithm) {
                if (!divides(term.powers, row)) continue;
                auto shift = difference(row, term.powers);
                if (!divides(shift, bounds) || residues.count(shift)) continue;
                std::size_t j = 0;
                while (j <= x_ && (zero(shift, j) || delta[j].empty())) ++j;
                if (j <= x_) continue;
                extent(product(sum(residues.size(), 1), variables_.size()));
                residues.insert(shift);
                Polynomial constant;
                insert(constant, std::move(shift), one_);
                extend({multiply_polynomials(logarithm, constant), {}, std::move(constant)});
                reduce(solution);
                if (solution.image.empty()) return solution;
            }
            // Prefer the lower generator degree when primitives differ by a constant.
            std::set<Monomial, decltype(less)> candidates(less);
            const auto incident = [&](const Polynomial &coefficient, std::size_t i) {
                for (const auto &term : coefficient) {
                    if (!divides(term.powers, row)) continue;
                    auto powers = difference(row, term.powers);
                    if (i < variables_.size()) increment(powers, i);
                    if (!divides(powers, bounds) || visited.count(powers)) continue;
                    candidates.insert(std::move(powers));
                    extent(product(sum(visited.size(), candidates.size()), variables_.size()));
                }
            };
            for (std::size_t i = variables_.size(); i > 0; --i) incident(delta[i - 1], i - 1);
            incident(c, variables_.size());
            while (!candidates.empty() && !solution.image.empty()) {
                auto node = candidates.extract(candidates.begin());
                Polynomial b;
                insert(b, copy(node.value()), one_);
                visited.insert(std::move(node));
                auto image = derivative(b, delta);
                combine(image, multiply_polynomials(c, b));
                extend({std::move(image), std::move(b), {}});
                reduce(solution);
            }
        }
        return solution;
    }

    // For f = Dp, invert 1 + d/dp on polynomials in p. Unlike the
    // polynomial column solve this permits rational parameter coefficients.
    // Stop if a derivative does not lower the active degree.
    Expression phase_polynomial(const Fraction &source, const std::vector<Polynomial> &delta,
        const Polynomial &rate) {
        Fraction term{multiply_polynomials(source.numerator, delta[x_]),
            multiply_polynomials(source.denominator, rate)};
        Fraction result{{}, constant(one_)};
        std::optional<Expression> previous;
        while (!term.numerator.empty()) {
            cancel(term);
            if (!derivative(term.denominator, delta).empty()) throw Unsupported{};
            auto bound = zero_;
            for (const auto &entry : term.numerator) {
                auto power = zero_;
                for (std::size_t j = 0; j <= x_; ++j)
                    if (!delta[j].empty() && !zero(entry.powers, j))
                        power = take(add(power, power_at(entry.powers, j), context()));
                if (compare(power, bound) > 0) bound = std::move(power);
            }
            if (previous && compare(*previous, bound) <= 0) throw Unsupported{};
            previous = std::move(bound);
            result.numerator = multiply_polynomials(result.numerator, term.denominator);
            combine(result.numerator, multiply_polynomials(term.numerator, result.denominator));
            result.denominator = multiply_polynomials(result.denominator, term.denominator);
            cancel(result);
            term.numerator = derivative(term.numerator, delta);
            if (term.numerator.empty()) break;
            scale(term.numerator, take(negate(one_, context())));
            term.denominator = multiply_polynomials(term.denominator, rate);
        }
        auto check = derivative(result.numerator, delta);
        combine(check, multiply_polynomials(result.numerator, rate));
        check = multiply_polynomials(check, source.denominator);
        combine(check, multiply_polynomials(result.denominator,
            multiply_polynomials(source.numerator, delta[x_])), true);
        if (!check.empty()) throw Failure{ErrorCode::InternalInvariant, "phase polynomial identity failed"};
        if (scalar(result.denominator)) return restore(phase_expression(result));
        const auto divisor = restore(divisor_expression(result.denominator));
        const auto proof = take(semantics::query(divisor, semantics::Property::Nonzero, context()));
        const auto regular = [&] { return binary(Kind::Divide, restore(expression(result.numerator)), divisor); };
        if (proof.verdict() == semantics::Verdict::Proven && proof.conditions().empty()) return regular();

        // On a parameter pole where Dp vanishes, exp(p) is constant.
        // Solve the coefficient equation again without the exponential rate.
        if (!work_.depends(divisor, variables_[x_])) {
            auto remaining = copy(result.denominator);
            while (!scalar(remaining)) {
                auto factor = monic_gcd(copy(remaining), copy(rate));
                if (scalar(factor)) break;
                remaining = quotient(std::move(remaining), factor);
            }
            if (scalar(remaining) && scalar(monic_gcd(copy(result.denominator), copy(delta[x_])))) {
                if (auto constant = equation(source, delta, {}, nullptr)) {
                    auto primitive = restore(phase_expression(constant->first));
                    if (proof.verdict() == semantics::Verdict::Disproven && proof.conditions().empty())
                        return primitive;
                    const auto guard = take(relations::relation(RelationOp::NotEqual, divisor, zero_, context()));
                    return take(piecewise({{regular(), guard}}, std::move(primitive), context()));
                }
            }
        }
        if (proof.verdict() == semantics::Verdict::Disproven) throw Unsupported{};
        work_.require(divisor, semantics::Property::Nonzero);
        return regular();
    }

    // Solve Dv + f v + a g = r. The derivative and f,g share the
    // multiplier L. In the integration case g is the log derivative of
    // the normal denominator, otherwise it is supplied by the next level.
    std::optional<std::pair<Fraction, Expression>> equation(const Fraction &source,
        const std::vector<Polynomial> &derivation,
        const Polynomial &rate, const Polynomial *parameter, bool integrate = false) {
        auto target = multiply_polynomials(source.numerator, derivation[x_]);
        auto change = derivative(source.denominator, derivation);
        // Normal poles lose one order under integration. Special factors
        // divide their own δ-derivative and remain in W with full multiplicity.
        auto w = monic_gcd(copy(source.denominator), copy(change));
        const auto q = quotient(copy(source.denominator), w);
        auto c = derivative(q, derivation);
        Polynomial logarithm;
        if (integrate) logarithm = multiply_polynomials(w, c);
        else if (parameter) logarithm = multiply_polynomials(source.denominator, *parameter);
        combine(c, quotient(std::move(change), w), true);
        if (!rate.empty()) combine(c, multiply_polynomials(q, rate));
        std::vector<Polynomial> scaled;
        if (!scalar(q) || compare(q.front().coefficient, one_)) {
            storage(derivation.size());
            scaled.reserve(derivation.size());
            for (const auto &component : derivation) scaled.push_back(multiply_polynomials(q, component));
        }
        const auto &delta = scaled.empty() ? derivation : scaled;
        // The constant in a parametric equation can itself be rational.
        // Clear its denominator with the constant-field content of D;
        // no new parameter pole is introduced on this chart.
        Polynomial residue_divisor;
        if (!logarithm.empty() && std::any_of(original_.begin(), original_.end(),
                [](const auto &call) { return call.kind() == Kind::Symbol; })) {
            auto common = copy(source.denominator);
            for (std::size_t j = 0; j <= x_ && !scalar(common); ++j) {
                if (j != x_ && calls_[j].kind() == Kind::Symbol) continue;
                if (std::all_of(common.begin(), common.end(),
                        [&](const auto &term) { return zero(term.powers, j); })) continue;
                const auto content = take(algebra::multivariate_content(
                    expression(common), variables_[j], variables_, context()));
                if (!content) throw Unsupported{};
                common = input(*content);
            }
            if (!scalar(common)) {
                logarithm = quotient(std::move(logarithm), common);
                residue_divisor = std::move(common);
            }
        }
        auto solution = exact_part(copy(target), w, q, delta, c, logarithm);
        if (!solution) return {};

        auto check = derivative(solution->numerator, delta);
        combine(check, multiply_polynomials(c, solution->numerator));
        if (!solution->residue.empty()) {
            if (!derivative(solution->residue, delta).empty())
                throw Failure{ErrorCode::InternalInvariant, "nonconstant logarithmic residue"};
            combine(check, multiply_polynomials(logarithm, solution->residue));
        }
        if (!same(check, target)) throw Failure{ErrorCode::InternalInvariant, "tower reduction identity failed"};

        Fraction exact{std::move(solution->numerator), std::move(w)};
        cancel(exact);
        auto residue = zero_;
        if (!solution->residue.empty()) {
            if (residue_divisor.empty()) residue = restore(expression(solution->residue));
            else {
                Fraction coefficient{std::move(solution->residue), std::move(residue_divisor)};
                cancel(coefficient);
                residue = restore(phase_expression(coefficient));
            }
            if (integrate)
                residue = binary(Kind::Multiply, residue, work_.logarithm(restore(expression(q))));
        }
        return std::pair{std::move(exact), std::move(residue)};
    }

    Expression restore(const Expression &value) {
        if (restore_.empty()) {
            storage(x_);
            restore_.reserve(x_);
            for (std::size_t i = 0; i < x_; ++i)
                restore_.push_back(take(rule(variables_[i], calls_[i], context())));
        }
        return take(substitute(value, restore_, context()));
    }

    // Extract the leading coefficient in t over the lower field. The
    // sparse order lists the inner generators first, not the outer one.
    Fraction leading(Fraction &source, std::size_t i, Expression &power) {
        power = power_at(source.numerator.front().powers, i);
        for (const auto &term : source.numerator)
            if (compare(power_at(term.powers, i), power) > 0) power = power_at(term.powers, i);
        Polynomial coefficient;
        auto out = source.numerator.begin();
        for (auto it = out; it != source.numerator.end(); ++it) {
            if (!compare(power_at(it->powers, i), power)) {
                set_power(it->powers, i, zero_);
                push_term(coefficient, std::move(*it));
            } else {
                if (out != it) *out = std::move(*it);
                ++out;
            }
        }
        source.numerator.erase(out, source.numerator.end());
        Fraction result{std::move(coefficient), copy(source.denominator)};
        const auto shift = power_at(result.denominator.front().powers, i);
        if (!zero(shift)) {
            for (auto &term : result.denominator) set_power(term.powers, i, zero_);
            power = take(subtract(power, shift, context()));
        }
        cancel(result);
        return result;
    }

    // Normal poles with r/Dt in Q(t) use the rational Hermite and
    // residue algorithms, including distinct logarithmic residues.
    std::optional<Expression> rational_pullback(const Fraction &r, std::size_t i, const Expression &coordinate) {
        RealPrimitiveWork inner(context(), &work_);
        const auto &t = variables_[i];
        std::optional<PrimitiveParts> parts;
        {
            detail::AssumptionScope scope(context(), t, BindingDomain::Real);
            const auto value = phase_expression(r);
            parts = rational_primitive(inner, value, t);
            if (!parts || !inner.is_zero(parts->remainder) ||
                (!parts->certified && !inner.primitive_certificate(*parts, value, t))) return {};
        }
        const auto replacement = take(rule(t, coordinate, context()));
        for (const auto &condition : inner.conditions())
            work_.append(take(semantics::substitute(condition, replacement, context())));
        return take(substitute(parts->primitive, replacement, context()));
    }

    std::optional<Expression> pullback(const Fraction &source, const std::vector<Polynomial> &delta,
        const std::vector<Fraction> &arguments, std::size_t i) {
        if (delta[i].empty()) return {};
        Fraction r{multiply_polynomials(source.numerator, delta[x_]),
            multiply_polynomials(source.denominator, delta[i])};
        cancel(r);
        const auto univariate = [&](const Polynomial &p) {
            for (const auto &term : p)
                for (std::size_t j = 0; j < variables_.size(); ++j)
                    if (j != i && !zero(term.powers, j)) return false;
            return true;
        };
        if (univariate(r.numerator) && univariate(r.denominator))
            return rational_pullback(r, i, calls_[i]);

        // A change of exponential basis can hide the rational coordinate
        // as a product or quotient. The denominator support gives its
        // primitive lattice direction; verify every term after dividing
        // by the logarithmic derivative of that monomial.
        if (calls_[i].function() != Function::Exp) return {};
        const auto &first = source.denominator.front().powers;
        const auto other = std::find_if(source.denominator.begin(), source.denominator.end(),
            [&](const auto &term) { return compare(first, term.powers, i); });
        if (other == source.denominator.end()) return {};
        auto direction = difference(first, other->powers);
        auto divisor = zero_;
        std::size_t count = 0;
        for (std::size_t j = 0; j <= x_; ++j) {
            if (zero(direction, j)) continue;
            if (j == x_ || calls_[j].function() != Function::Exp) return {};
            divisor = take(numbers::gcd(divisor, power_at(direction, j), context()));
            ++count;
        }
        if (count < 2) return {};
        Polynomial rate;
        for (std::size_t j = 0; j <= i; ++j) {
            if (zero(direction, j)) continue;
            auto k = take(divide(power_at(direction, j), divisor, context()));
            set_power(direction, j, k);
            auto change = copy(delta[j]);
            for (auto &term : change)
                set_power(term.powers, j, take(subtract(power_at(term.powers, j), one_, context())));
            scale(change, k);
            combine(rate, std::move(change));
        }
        if (rate.empty()) return {};
        r = {multiply_polynomials(source.numerator, delta[x_]), multiply_polynomials(source.denominator, rate)};
        cancel(r);
        const auto origin = copy(r.denominator.back().powers);
        auto minimum = zero_;
        for (auto *part : {&r.numerator, &r.denominator}) {
            for (auto &term : *part) {
                const auto offset = difference(term.powers, origin);
                const auto k = take(divide(power_at(offset, i), power_at(direction, i), context()));
                if (!k.number_properties()->integer) return {};
                for (std::size_t j = 0; j <= x_; ++j)
                    if (compare(power_at(offset, j), take(multiply(k, power_at(direction, j), context())))) return {};
                term.powers = identity();
                set_power(term.powers, i, k);
                if (compare(k, minimum) < 0) minimum = k;
            }
        }
        for (auto *part : {&r.numerator, &r.denominator})
            for (auto &term : *part) {
                set_power(term.powers, i, take(subtract(power_at(term.powers, i), minimum, context())));
                if (part == &r.denominator) increment(term.powers, i);
            }
        cancel(r);
        const auto p = phase(direction, identity(), arguments);
        return rational_pullback(r, i, take(apply(Function::Exp, restore(phase_expression(p)), context())));
    }

    // Separate a normal proper fraction from the polynomial part in t.
    // Dividing by the leading coefficient is safe without another chart
    // only when it divides the entire denominator.
    std::optional<Expression> proper_part(Fraction &source, const std::vector<Polynomial> &delta,
        const std::vector<Fraction> &arguments, std::size_t i) {
        const auto highest = [&](const Polynomial &p) {
            auto power = zero_;
            for (const auto &term : p)
                if (compare(power_at(term.powers, i), power) > 0) power = power_at(term.powers, i);
            return power;
        };
        const auto degree = highest(source.denominator);
        auto k = highest(source.numerator);
        if (compare(k, degree) < 0) return {};
        Polynomial lc;
        for (const auto &term : source.denominator) {
            if (compare(power_at(term.powers, i), degree)) continue;
            auto powers = copy(term.powers);
            set_power(powers, i, zero_);
            push_term(lc, {std::move(powers), term.coefficient});
        }
        if (!scalar(lc) && !scalar(quotient(copy(lc), monic_gcd(copy(lc), copy(source.denominator))))) return {};
        const auto divisor = quotient(copy(source.denominator), lc);
        Polynomial polynomial;
        auto remainder = copy(source.numerator);
        while (!remainder.empty() && compare(k, degree) >= 0) {
            Polynomial term;
            const auto shift = take(subtract(k, degree, context()));
            for (const auto &entry : remainder) {
                if (compare(power_at(entry.powers, i), k)) continue;
                auto powers = copy(entry.powers);
                set_power(powers, i, shift);
                push_term(term, {std::move(powers), entry.coefficient});
            }
            combine(remainder, multiply_polynomials(term, divisor), true);
            combine(polynomial, std::move(term));
            k = highest(remainder);
        }
        Fraction proper{std::move(remainder), copy(source.denominator)};
        cancel(proper);
        auto primitive = pullback(proper, delta, arguments, i);
        if (!primitive) {
            auto solution = equation(proper, delta, {}, nullptr, true);
            if (!solution) return {};
            primitive = work_.arithmetic(Kind::Add, restore(phase_expression(solution->first)), solution->second);
        }
        source = {std::move(polynomial), std::move(lc)};
        cancel(source);
        return primitive;
    }

    // A rational map in one previous coordinate, followed by exp or log,
    // has an elementary local inverse (possibly algebraic). Do not transfer
    // a negative decision through an arbitrary differential substitution.
    std::optional<std::size_t> coordinate_axis(const Fraction &p) {
        std::optional<std::size_t> axis;
        for (const auto *part : {&p.numerator, &p.denominator})
            for (const auto &term : *part)
                for (std::size_t j = 0; j <= x_; ++j) {
                    if (zero(term.powers, j)) continue;
                    if (axis && *axis != j) return {};
                    axis = j;
                }
        return axis;
    }

    // Transfer f dx to Laurent modes over Q(t) only after cancelling Dt.
    // Both the phase and the coefficient must descend to the new field.
    std::optional<DifferentialIntegral> coordinate_modes(const Fraction &source,
        const std::vector<Fraction> &arguments, const std::vector<Polynomial> &delta, IntegralGoal goal) {
        if (std::any_of(original_.begin(), original_.end(), [](const auto &call) {
                return call.kind() == Kind::Symbol;
            })) return {};
        for (auto level = x_; level;) {
            const auto i = --level;
            if (delta[i].empty()) continue;
            auto axis = coordinate_axis(arguments[i]);
            if (!axis) continue;
            const auto parent = *axis;
            const auto &p = arguments[i];
            const bool inverse = calls_[i].function() == Function::Ln && scalar(p.denominator) &&
                p.numerator.size() == 1 && !compare(p.numerator.front().coefficient, p.denominator.front().coefficient) &&
                !compare(power_at(p.numerator.front().powers, parent), one_);
            bool needed = inverse && std::any_of(source.denominator.begin(), source.denominator.end(),
                [&](const auto &term) { return !zero(term.powers, i); });
            for (std::size_t j = i + 1; j < x_ && !needed; ++j)
                needed = calls_[j].function() == Function::Exp && coordinate_axis(arguments[j]) == i;
            if (!needed) continue;
            while (axis && *axis != x_) axis = coordinate_axis(arguments[*axis]);
            if (!axis) continue;

            Fraction r{multiply_polynomials(source.numerator, delta[x_]),
                multiply_polynomials(source.denominator, delta[i])};
            cancel(r);
            bool supported = true, has_mode = false;
            for (std::size_t j = 0; j <= x_ && supported; ++j) {
                if (j == i) continue;
                const auto &first = r.denominator.front().powers;
                for (const auto &term : r.denominator)
                    if (compare(first, term.powers, j)) { supported = false; break; }
                if (zero(first, j) && std::all_of(r.numerator.begin(), r.numerator.end(),
                        [&](const auto &term) { return zero(term.powers, j); })) continue;
                has_mode = true;
                if (inverse && j == parent) continue;
                if (j == x_ || j < i || calls_[j].function() != Function::Exp ||
                    coordinate_axis(arguments[j]) != i) supported = false;
            }
            if (!supported || !has_mode) continue;

            const auto transpose = [&](Polynomial &p) {
                for (auto &term : p) { step(); term.powers.swap_axes(i, x_); }
                std::sort(p.begin(), p.end(), [&](const auto &a, const auto &b) {
                    return compare(a.powers, b.powers) > 0;
                });
            };
            transpose(r.numerator);
            transpose(r.denominator);
            storage(x_);
            std::vector<Fraction> phases(x_);
            for (std::size_t j = i + 1; j < x_; ++j) {
                if (calls_[j].function() != Function::Exp || coordinate_axis(arguments[j]) != i) continue;
                phases[j] = {copy(arguments[j].numerator), copy(arguments[j].denominator)};
                transpose(phases[j].numerator);
                transpose(phases[j].denominator);
            }
            if (inverse) {
                auto &phase = phases[parent == x_ ? i : parent];
                phase = {constant(one_), constant(one_)};
                increment(phase.numerator.front().powers, x_);
            }
            auto variables = variables_;
            std::swap(variables[i], variables[x_]);
            const auto &t = variables[x_];
            RealPrimitiveWork inner(context(), &work_);
            std::optional<DifferentialIntegral> result;
            {
                detail::AssumptionScope scope(context(), t, BindingDomain::Real);
                DifferentialField field(inner, variables, calls_);
                result = field.modes(std::move(r), phases, goal);
            }
            if (!result) continue;
            if (auto *proof = std::get_if<ExponentialObstruction>(&*result)) {
                const auto rename = take(rule(t, variables_[x_], context()));
                for (auto *term : {&proof->exponent, &proof->numerator, &proof->denominator,
                    &proof->divisor, &proof->candidate, &proof->residual})
                    *term = take(substitute(*term, rename, context()));
                proof->coordinate = calls_[i];
            } else {
                auto &parts = std::get<PrimitiveParts>(*result);
                const auto replacement = take(rule(t, calls_[i], context()));
                if (!inner.is_zero(parts.remainder)) {
                    Fraction change{copy(delta[i]), copy(delta[x_])};
                    cancel(change);
                    parts.remainder = work_.arithmetic(Kind::Multiply, restore(phase_expression(change)),
                        take(substitute(parts.remainder, replacement, context())));
                }
                for (const auto &condition : inner.conditions())
                    work_.append(take(semantics::substitute(condition, replacement, context())));
                if (inverse) {
                    const auto &argument = parent == x_ ? variables_[x_] : calls_[parent];
                    // On the real logarithm's domain, exp(t) = u and Ei(t) = li(u).
                    const std::vector<Rule> undo{
                        take(rule(take(apply(Function::Exp, t, context())), argument, context())),
                        take(rule(take(apply(Function::Ei, t, context())),
                            take(apply(Function::Li, argument, context())), context()))};
                    parts.primitive = take(substitute(parts.primitive, undo, context()));
                }
                parts.primitive = take(substitute(parts.primitive, replacement, context()));
            }
            return result;
        }
        return {};
    }

    DifferentialIntegral tower(Fraction source, const std::vector<Fraction> &arguments, IntegralGoal goal) {
        std::vector<Polynomial> multipliers(x_);
        auto delta = derivation(arguments, multipliers);
        if (auto result = coordinate_modes(source, arguments, delta, goal)) return std::move(*result);
        auto answer = zero_;
        const auto accumulate = [&](const Expression &coefficient, std::size_t i, const Expression &k) {
            if (work_.is_zero(coefficient)) return;
            auto term = coefficient;
            if (!zero(k)) term = work_.arithmetic(Kind::Multiply, coefficient,
                work_.arithmetic(Kind::Power, calls_[i], k));
            answer = work_.arithmetic(Kind::Add, answer, term);
        };
        for (auto level = x_; level && !source.numerator.empty();) {
            const auto i = --level;
            if (calls_[i].kind() == Kind::Symbol) continue;
            const bool exponential = calls_[i].function() == Function::Exp;
            const auto &first = source.denominator.front().powers;
            if ((!exponential && !zero(first, i)) ||
                std::any_of(source.denominator.begin(), source.denominator.end(), [&](const auto &term) {
                    return compare(first, term.powers, i) != 0;
                })) {
                if (auto primitive = pullback(source, delta, arguments, i)) {
                    accumulate(*primitive, i, zero_);
                    return PrimitiveParts{std::move(answer), zero_, true, PrimitiveForm::Preserve};
                }
                auto proper = proper_part(source, delta, arguments, i);
                if (!proper) break;
                accumulate(*proper, i, zero_);
            }

            auto rate = std::move(delta[i]);
            delta[i].clear();
            if (exponential)
                for (auto &term : rate) set_power(term.powers, i, zero_);
            Fraction lower{{}, constant(one_)};
            while (!source.numerator.empty()) {
                auto k = zero_;
                auto coefficient = leading(source, i, k);
                if (zero(k)) {
                    lower = std::move(coefficient);
                    continue;
                }
                // D(v t^k) = (Dv + k Dp v)t^k for t = exp(p).
                // For a primitive generator solve Dv + a Dt = r_k,
                // retaining the free constant as a t^(k+1)/(k+1).
                if (exponential && !rate.empty() && in_base(arguments[i].numerator) &&
                    in_base(arguments[i].denominator) && in_base(coefficient.numerator) &&
                    in_base(coefficient.denominator)) {
                    Fraction p{copy(arguments[i].numerator), copy(arguments[i].denominator)};
                    scale(p.numerator, k);
                    auto reduction = solve(p, std::move(coefficient));
                    if (!reduction.residual.empty()) throw Unsupported{};
                    accumulate(ratio_expression(reduction.candidate, reduction.divisor), i, k);
                    continue;
                }
                auto slope = exponential ? copy(rate) : Polynomial{};
                if (exponential) scale(slope, k);
                auto solution = equation(coefficient, delta, slope, exponential ? nullptr : &rate);
                if (!solution) {
                    if (slope.empty()) throw Unsupported{};
                    accumulate(phase_polynomial(coefficient, delta, slope), i, k);
                    continue;
                }
                auto &[v, a] = *solution;
                if (!work_.is_zero(a)) {
                    const auto degree = take(add(k, one_, context()));
                    accumulate(take(divide(a, degree, context())), i, degree);
                }
                if (v.numerator.empty()) continue;
                accumulate(restore(phase_expression(v)), i, k);
                if (exponential) continue;
                // The remaining term -k v Dt drops exactly one degree.
                auto correction = multiply_polynomials(v.numerator, rate);
                scale(correction, k);
                const auto degree = take(subtract(k, one_, context()));
                for (auto &term : correction) set_power(term.powers, i, degree);
                auto d = multiply_polynomials(v.denominator, delta[x_]);
                source.numerator = multiply_polynomials(source.numerator, d);
                combine(source.numerator, multiply_polynomials(correction, source.denominator), true);
                source.denominator = multiply_polynomials(source.denominator, d);
                cancel(source);
            }
            source = std::move(lower);
            if (!source.numerator.empty() && !multipliers[i].empty()) {
                for (auto &component : delta)
                    if (!component.empty()) component = quotient(std::move(component), multipliers[i]);
            }
        }
        if (!source.numerator.empty()) {
            if (in_base(source.numerator) && in_base(source.denominator)) {
                accumulate(base_primitive(source.numerator, source.denominator), x_, zero_);
            } else {
                auto solution = equation(source, delta, {}, nullptr, true);
                if (!solution) throw Unsupported{};
                auto &[v, log] = *solution;
                accumulate(restore(phase_expression(v)), x_, zero_);
                accumulate(log, x_, zero_);
            }
        }
        return PrimitiveParts{std::move(answer), zero_, true, PrimitiveForm::Preserve};
    }

    Expression positive_gaussian(const Polynomial &phase, const Expression &coefficient) {
        const auto two = take(integer(2, context()));
        const auto &a = phase.front().coefficient;
        auto b = zero_, c = zero_;
        for (const auto &term : phase) {
            if (zero(term.powers, x_)) c = term.coefficient;
            else if (!compare(power_at(term.powers, x_), one_)) b = term.coefficient;
        }
        const auto shift = take(divide(b, take(multiply(two, a, context())), context()));
        c = take(subtract(c, take(divide(take(multiply(b, shift, context())), two, context())), context()));
        const auto root = work_.function(Function::Sqrt, a);
        const auto argument = work_.arithmetic(Kind::Multiply, root,
            work_.arithmetic(Kind::Add, variables_[x_], shift));
        // For real u, erf(i u) is purely imaginary; Im gives -i erf(i u)
        // without leaving a complex-valued result in the real calculus API.
        const auto erf = take(apply(Function::Erf, take(complex(zero_, argument, context())), context()));
        const auto erfi = take(apply(Function::ImagPart, erf, context()));
        auto scale = work_.arithmetic(Kind::Multiply, coefficient, work_.function(Function::Exp, c));
        scale = work_.arithmetic(Kind::Multiply, scale, work_.function(Function::Sqrt, take(scalar::pi(context()))));
        return work_.arithmetic(Kind::Multiply, erfi, work_.arithmetic(Kind::Divide, scale,
            work_.arithmetic(Kind::Multiply, two, root)));
    }

    // E exp(P)/Q = c exp(b) D Ei(P-b) iff E(P-b) = c P' Q.
    // Leading coefficients fix c; the remaining difference must be b E.
    std::optional<Expression> shifted_ei(const ExponentialReduction &reduction) {
        const auto &p = reduction.phase.numerator, &e = reduction.residual, &q = reduction.denominator;
        if (!scalar(reduction.phase.denominator) || e.empty() || scalar(q) ||
            compare(take(add(power_at(e.front().powers, x_), one_, context())), power_at(q.front().powers, x_))) return {};
        auto change = multiply_polynomials(partial(p, x_), q);
        const auto c = take(divide(e.front().coefficient,
            take(multiply(power_at(p.front().powers, x_), q.front().coefficient, context())), context()));
        scale(change, c);
        auto difference = multiply_polynomials(e, p);
        combine(difference, std::move(change), true);
        auto b = zero_;
        if (!difference.empty()) {
            try { b = ratio(difference, e); }
            catch (const Unsupported &) { return {}; }
        }
        auto argument = copy(p);
        if (!zero(b)) insert(argument, identity(), take(negate(b, context())));
        const auto scale = work_.arithmetic(Kind::Multiply, c, work_.function(Function::Exp, b));
        return work_.arithmetic(Kind::Multiply, scale, work_.function(Function::Ei, expression(argument)));
    }

    std::optional<PrimitiveParts> primitive_parts(const ExponentialReduction &reduction) {
        const auto &phase = reduction.phase.numerator;
        const auto &residual = reduction.residual;
        const auto &denominator = reduction.denominator;
        const bool gaussian = scalar(reduction.phase.denominator) && scalar(denominator) && scalar(residual) &&
            !phase.front().coefficient.number_properties()->signbit &&
            !compare(power_at(phase.front().powers, x_), take(integer(2, context())));
        auto tail = gaussian ? std::optional<Expression>(positive_gaussian(phase,
            take(divide(residual.front().coefficient, denominator.front().coefficient, context())))) :
            shifted_ei(reduction);
        if (!residual.empty() && !tail &&
            (reduction.candidate.empty() || scalar(reduction.divisor))) return {};
        auto primitive = zero_, remainder = zero_;
        if (!reduction.candidate.empty()) {
            const auto t = take(apply(Function::Exp, phase_expression(reduction.phase), context()));
            primitive = fraction(reduction.candidate, reduction.divisor, t);
            if (!tail && !residual.empty()) remainder = fraction(residual, denominator, t);
        }
        if (tail)
            primitive = reduction.candidate.empty() ? std::move(*tail) : work_.arithmetic(Kind::Add, primitive, *tail);
        return PrimitiveParts{std::move(primitive), std::move(remainder), true, PrimitiveForm::Preserve};
    }

    RealPrimitiveWork &work_;
    const std::vector<Expression> &original_;
    std::vector<Expression> calls_;
    std::size_t x_;
    std::vector<Expression> images_;
    std::vector<Rule> restore_;
};

} // namespace

std::optional<DifferentialIntegral> differential_integral(RealPrimitiveWork &work, const Expression &value,
    const Expression &variable, IntegralGoal goal) {
    try {
        std::vector<Expression> calls;
        if (!generators(work, value, variable, calls)) return {};
        if ((goal == IntegralGoal::Primitive || !calls.empty()) &&
            std::none_of(calls.begin(), calls.end(), [](const Expression &call) {
                return call.kind() == Kind::Call;
            })) return {};
        std::vector<Expression> variables;
        take(work.execution().terms(calls.size() + 1));
        variables.reserve(calls.size() + 1);
        for (std::size_t i = 0; i < calls.size(); ++i)
            variables.push_back(take(detail::fresh_variable("generator_" + std::to_string(i) + "_",
                {&value, &variable}, work.execution())));
        variables.push_back(variable);
        RealPrimitiveWork trial(work.context(), &work);
        auto result = [&] {
            detail::AssumptionScope coordinate(work.context(), variable);
            DifferentialField field(trial, variables, calls);
            return field.reduce(value, goal);
        }();
        if (!result) return {};
        for (const auto &condition : trial.conditions()) work.append(condition);
        if (auto *proof = std::get_if<ExponentialObstruction>(&*result)) {
            work.measure_conditions();
            for (const auto *term : {&proof->exponent, &proof->numerator, &proof->denominator,
                &proof->divisor, &proof->candidate, &proof->residual}) work.measure_output(*term);
            if (proof->coordinate) work.measure_output(*proof->coordinate);
            proof->conditions = work.release_conditions();
        }
        return result;
    } catch (const algebra::sparse_detail::Unsupported &) {
        return {};
    } catch (const Unsupported &) {
        return {};
    }
}

} // namespace lmcas::calculus::primitive_detail

namespace lmcas::calculus {
Outcome<std::optional<ElementaryIntegral>> elementary_integral(
    Expression value, Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<ElementaryIntegral>([&]() -> ElementaryIntegral {
        primitive_detail::RealPrimitiveWork work(context);
        work.variable(variable);
        work.input(value);
        const auto publish = [&](primitive_detail::PrimitiveParts parts) {
            work.measure_conditions();
            work.measure_output(parts.primitive);
            const auto kind = work.conditions().empty() ? semantics::ResultKind::Value : semantics::ResultKind::Conditional;
            return semantics::detail::SemanticAccess::result(kind, std::move(parts.primitive), work.release_conditions());
        };
        constexpr auto goal = primitive_detail::IntegralGoal::Elementary;
        if (auto result = primitive_detail::differential_integral(work, value, variable, goal)) {
            if (auto *proof = std::get_if<ExponentialObstruction>(&*result)) return std::move(*proof);
            return publish(std::get<primitive_detail::PrimitiveParts>(std::move(*result)));
        }
        if (auto result = primitive_detail::algebraic_integral(work, value, variable, goal)) {
            if (auto *proof = std::get_if<AlgebraicObstruction>(&*result)) return std::move(*proof);
            return publish(std::get<primitive_detail::PrimitiveParts>(std::move(*result)));
        }
        throw primitive_detail::Unsupported{};
    });
}
} // namespace lmcas::calculus
