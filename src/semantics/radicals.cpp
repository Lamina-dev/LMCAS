#include "reasoning.hpp"
#include <lmcas/algebra.hpp>
#include <lmcas/piecewise.hpp>
#include <lmcas/polynomial.hpp>
#include <lmcas/relations.hpp>

namespace lmcas::semantics::detail {

std::optional<Expression> numeric_sqrt(const Expression &argument, Execution &execution) {
    using lmcas::detail::Number;
    const auto *number = lmcas::detail::number(argument);
    if (!number || !number->is_finite() || number->is_approximate()) return std::nullopt;
    if (number->is_zero() || number_is(argument, 1, execution)) return argument;
    auto &context = execution.context();
    const bool imaginary = number->is_negative();
    std::optional<Number> magnitude;
    if (imaginary) magnitude = take(number->negate(execution));
    const auto &positive = imaginary ? *magnitude : *number;
    auto factors = take(positive.square_factors(execution));
    if (!factors && !imaginary) return std::nullopt;
    auto root = take(lmcas::detail::make_number(
        factors ? std::move((*factors)[1]) : std::move(*magnitude), execution));
    const bool square = number_is(root, 1, execution);
    if (!square) root = take(apply(Function::Sqrt, std::move(root), context));
    if (factors) {
        auto scale = take(lmcas::detail::make_number(std::move((*factors)[0]), execution));
        root = square ? std::move(scale) : take(multiply(std::move(scale), std::move(root), context));
    }
    if (imaginary) root = take(complex(take(integer(0, context)), std::move(root), context));
    return root;
}

std::optional<Expression> product_sqrt(const Expression &argument, Execution &execution) {
    const bool negative = argument.kind() == Kind::Negate;
    const auto product = negative ? take(argument.child(0)) : argument;
    if (product.kind() != Kind::Multiply) return std::nullopt;
    auto &context = execution.context();
    for (std::size_t i = 0; i < 2; ++i) {
        const auto coefficient = take(product.child(i));
        const auto *number = lmcas::detail::number(coefficient);
        if (!number || !number->is_finite() || number->is_approximate() || number->is_zero()) continue;
        if (number_is(coefficient, number->is_negative() ? -1 : 1, execution)) continue;
        auto factors = number->is_negative() ? take(take(number->negate(execution)).square_factors(execution)) :
            take(number->square_factors(execution));
        if (!factors) continue;
        // Extract only a positive scale: the sign belongs inside the principal root.
        auto &residual = (*factors)[1];
        if (negative != number->is_negative()) residual = take(residual.negate(execution));
        auto scale = take(lmcas::detail::make_number(std::move((*factors)[0]), execution));
        auto rest = take(lmcas::detail::make_number(std::move(residual), execution));
        auto radicand = take(product.child(1 - i));
        if (number_is(rest, -1, execution)) radicand = take(negate(std::move(radicand), context));
        else if (!number_is(rest, 1, execution))
            radicand = take(multiply(std::move(rest), std::move(radicand), context));
        return take(multiply(std::move(scale), take(apply(Function::Sqrt, std::move(radicand), context)), context));
    }
    return std::nullopt;
}

namespace {
// Bound the degree before asking for a dense coefficient vector. In particular,
// a huge exponent inside an unrelated radical must stay a symbolic power.
std::optional<algebra::PolynomialCoefficients> polynomial_terms(const Expression &value, unsigned degree,
    std::optional<Expression> &variable, Reasoning &work) {
    const auto bound = [&](const auto &self, const Expression &term) -> unsigned {
        Recursion recursion(work.execution());
        if (!recursion) throw recursion.error();
        take(work.execution().step());
        if (term.kind() == Kind::Number) return 0;
        if (term.kind() == Kind::Symbol) {
            if (!variable) variable = term;
            else if (!work.same(term, *variable)) return degree + 1;
            return 1;
        }
        if (term.kind() == Kind::Negate) return self(self, take(term.child(0)));
        if (term.kind() == Kind::Power && work.number_is(take(term.child(1)), 2))
            return 2 * std::min(degree + 1, self(self, take(term.child(0))));
        if (term.kind() == Kind::Divide && take(term.child(1)).number_properties())
            return self(self, take(term.child(0)));
        if (term.kind() != Kind::Multiply && term.kind() != Kind::Add && term.kind() != Kind::Subtract)
            return degree + 1;
        const auto a = self(self, take(term.child(0)));
        if (a > degree) return degree + 1;
        const auto b = self(self, take(term.child(1)));
        return term.kind() == Kind::Multiply ? a + b : std::max(a, b);
    };
    if (bound(bound, value) != degree || !variable || !work.is(*variable, Property::Real)) return {};
    auto result = take(algebra::coefficients(value, *variable, algebra::CoefficientDomain::Rational, work.context()));
    if (!result || !result->conditions.empty() || result->coefficients.size() != degree + 1) return {};
    return result;
}
} // namespace

std::optional<Expression> Reasoning::real_square_root(const Expression &value) {
    if (value.function() == Function::Exp && !value.precision()) {
        const auto exponent = take(value.child(0));
        if (is(exponent, Property::Real) && is(exponent, Property::Finite))
            return take(apply(Function::Exp, take(divide(exponent, take(integer(2, context())), context())), context()));
    }
    std::optional<Expression> root;
    if (value.kind() == Kind::Power) {
        const auto base = take(value.child(0)), exponent = take(value.child(1));
        const auto properties = exponent.number_properties();
        if (!properties || !properties->finite || !properties->integer ||
            !is(base, Property::Real)) return std::nullopt;
        const auto half = take(divide(exponent, take(integer(2, context())), context()));
        const auto half_properties = half.number_properties();
        if (!half_properties || !half_properties->integer) return std::nullopt;
        root = number_is(half, 1) ? base : take(power(base, half, context()));
    } else if (value.kind() == Kind::Multiply && same(take(value.child(0)), take(value.child(1)))) {
        root = take(value.child(0));
    } else if ((value.kind() == Kind::Add || value.kind() == Kind::Subtract) &&
        lmcas::detail::ExpressionAccess::get(value)->has_symbol && !value.precision()) {
        std::optional<Expression> variable;
        const auto polynomial = polynomial_terms(value, 2, variable, *this);
        if (!polynomial) return {};
        const auto &p = polynomial->coefficients;
        const auto *leading = lmcas::detail::number(p[2]);
        if (leading->is_negative()) return {};
        auto scale = take(leading->exact_square_root(execution_));
        if (!scale) return {};
        const auto m = take(lmcas::detail::make_number(std::move(*scale), execution_));
        auto offset = take(divide(p[1], take(add(m, m, context())), context()));
        if (take(numeric_compare(take(multiply(offset, offset, context())), p[0], context())) != 0) return {};
        auto linear = number_is(m, 1) ? *variable : take(multiply(m, *variable, context()));
        root = number_is(offset, 0) ? std::move(linear) : take(add(std::move(linear), std::move(offset), context()));
    }
    if (!root) return std::nullopt;
    if (is(*root, Property::Nonnegative)) return root;
    if (is(*root, Property::Real)) return take(apply(Function::Abs, *root, context()));
    return std::nullopt;
}

std::optional<Expression> Reasoning::radical_quotient(const Expression &a, const Expression &b,
    bool formal, std::vector<Condition> &conditions) {
    for (const bool numerator : {false, true}) {
        const auto &sum = numerator ? a : b;
        if (numerator && b.number_properties()) continue;
        if (sum.kind() != Kind::Add && sum.kind() != Kind::Subtract) continue;
        const auto left = take(sum.child(0)), right = take(sum.child(1));
        if (left.function() != Function::Sqrt && right.function() != Function::Sqrt) continue;
        const auto square = [&](const Expression &term) -> std::optional<Expression> {
            if (term.function() == Function::Sqrt && is(term, Property::Finite)) return take(term.child(0));
            if (scale_coefficient(term)) return take(multiply(term, term, context()));
            return {};
        };
        const auto u = square(left), v = square(right);
        if (!u || !v) continue;
        const auto norm = normalize_scalar(take(subtract(*u, *v, context())), execution_);
        const auto conjugate = [&] {
            return sum.kind() == Kind::Subtract ? take(add(left, right, context())) :
                take(subtract(left, right, context()));
        };
        if (!numerator) {
            // A nonzero constant norm guarantees that neither factor vanishes.
            const auto *d = scale_coefficient(norm);
            if (!d || d->is_zero() || !is(a, Property::Finite)) continue;
            auto top = number_is(a, 1) ? conjugate() : take(multiply(a, conjugate(), context()));
            return rewrite(take(divide(std::move(top), norm, context())), formal, conditions);
        }
        auto scale = proportional(norm, b);
        if (!scale || scale->is_zero() || !require_finite_nonzero(b, formal, conditions)) continue;
        auto top = take(lmcas::detail::make_number(std::move(*scale), execution_));
        return take(divide(std::move(top), conjugate(), context()));
    }
    return {};
}

std::optional<Expression> Reasoning::absolute_sum(const Expression &value) {
    struct Corner { Expression point, weight; };
    std::vector<Corner> corners;
    std::optional<Expression> variable;
    const auto collect = [&](const auto &self, const Expression &term, bool negative) -> bool {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (term.kind() == Kind::Add || term.kind() == Kind::Subtract || term.kind() == Kind::NaryAdd) {
            for (std::size_t i = 0; i < term.child_count(); ++i)
                if (!self(self, take(term.child(i)), negative != (i && term.kind() == Kind::Subtract))) return false;
            return true;
        }
        const auto modulus = scale_basis(term);
        if (modulus.function() != Function::Abs) return false;
        const auto polynomial = polynomial_terms(take(modulus.child(0)), 1, variable, *this);
        if (!polynomial) return false;
        const auto &p = polynomial->coefficients;
        auto scale = proportional(term, modulus);
        if (!scale) return false;
        auto weight = take(lmcas::detail::make_number(std::move(*scale), execution_));
        if (negative != p[1].number_properties()->signbit) weight = take(negate(weight, context()));
        auto point = take(divide(take(negate(p[0], context())), p[1], context()));
        take(execution_.terms(corners.size() + 1));
        corners.push_back({std::move(point), take(multiply(weight, p[1], context()))});
        return true;
    };
    if (!collect(collect, value, false) || corners.size() < 2) return {};
    std::sort(corners.begin(), corners.end(), [&](const Corner &a, const Corner &b) {
        return take(numeric_compare(a.point, b.point, context())) < 0;
    });
    auto slope = take(integer(0, context())), intercept = slope;
    for (const auto &corner : corners) {
        slope = take(subtract(slope, corner.weight, context()));
        intercept = take(add(intercept, take(multiply(corner.weight, corner.point, context())), context()));
    }
    const auto line = [&] {
        if (number_is(slope, 0)) return intercept;
        auto linear = take(multiply(slope, *variable, context()));
        return normalize_scalar(take(add(std::move(linear), intercept, context())), execution_);
    };
    std::vector<PiecewiseBranch> branches;
    for (std::size_t i = 0; i < corners.size();) {
        const auto &point = corners[i].point;
        auto weight = corners[i++].weight;
        while (i < corners.size() && !take(numeric_compare(point, corners[i].point, context())))
            weight = take(add(weight, corners[i++].weight, context()));
        if (number_is(weight, 0)) continue;
        branches.push_back({line(), take(relations::relation(RelationOp::Less, *variable, point, context()))});
        // Crossing a breakpoint adds 2w(x - point) to the active line.
        auto jump = take(add(weight, weight, context()));
        slope = take(add(slope, jump, context()));
        intercept = take(subtract(intercept, take(multiply(jump, point, context())), context()));
    }
    if (branches.empty()) return line();
    return take(piecewise(std::move(branches), line(), context()));
}

std::optional<Expression> Reasoning::real_radical_form(const Expression &value, std::vector<Condition> &conditions) {
    const auto &node = *lmcas::detail::ExpressionAccess::get(value);
    if (node.has_approximation || node.has_quantity || !node.has_symbol) return {};
    if (node.kind == Kind::Add || node.kind == Kind::Subtract || node.kind == Kind::NaryAdd)
        if (auto pieces = absolute_sum(value)) return pieces;

    const bool quotient = value.kind() == Kind::Divide;
    const bool reciprocal = quotient && scale_coefficient(take(value.child(0))) &&
        !number_is(take(value.child(0)), 0);
    const auto sum = scale_basis(quotient ? take(value.child(reciprocal ? 1 : 0)) : value);
    if (sum.kind() != Kind::Add && sum.kind() != Kind::Subtract) return {};
    const auto a = take(sum.child(0)), b = take(sum.child(1));
    const bool left = a.function() == Function::Sqrt, right = b.function() == Function::Sqrt;
    if (!left && !right) return {};
    if (left && right && sum.kind() != Kind::Add) return {};
    if (!is(left ? take(a.child(0)) : a, Property::Real) ||
        !is(right ? take(b.child(0)) : b, Property::Real)) return {};
    if (quotient && !reciprocal) {
        const auto divisor = take(value.child(1));
        if (!is(divisor, Property::Real)) return {};
        append(conditions, divisor, Property::Nonzero);
    }
    // Principal square roots of reals have nonnegative imaginary parts.
    // In a sum they cannot cancel; a real offset doesn't affect that test.
    if (left && right) {
        const auto x = take(a.child(0)), y = take(b.child(0));
        const auto d = normalize_scalar(take(subtract(x, y, context())), execution_);
        if (const auto *number = scale_coefficient(d))
            append(conditions, number->is_negative() ? x : y, Property::Nonnegative);
        else {
            append(conditions, x, Property::Nonnegative);
            append(conditions, y, Property::Nonnegative);
        }
    } else {
        append(conditions, take((left ? a : b).child(0)), Property::Nonnegative);
    }
    if (reciprocal) {
        append(conditions, take(value.child(1)), Property::Nonzero);
    } else if (quotient) {
        if (auto result = radical_quotient(take(value.child(0)), take(value.child(1)), true, conditions))
            return result;
    }
    return value;
}

Expression Reasoning::canonical_radical(const Expression &value, std::vector<Radical> &basis) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    if (value.function() != Function::Sqrt) return value;
    auto argument = take(value.child(0));
    if (!is(argument, Property::Finite)) return value;
    if (const auto root = real_square_root(argument)) return *root;
    const auto kind = argument.kind();
    if (kind == Kind::Add || kind == Kind::Subtract || kind == Kind::Multiply ||
        kind == Kind::Divide || kind == Kind::Power || kind == Kind::Negate) {
        auto fraction = fraction_form(argument, nullptr);
        if (fraction && fraction->denominator) {
            std::vector<Condition> conditions;
            const auto denominator = rewrite(*fraction->denominator, false, conditions);
            const auto facts = infer(denominator);
            if (conditions.empty() && facts.is(Property::Positive) && facts.is(Property::Finite)) {
                const auto numerator = rewrite(fraction->numerator, false, conditions);
                if (conditions.empty()) {
                    const auto top = canonical_radical(take(apply(Function::Sqrt, numerator, context())), basis);
                    const auto bottom = canonical_radical(take(apply(Function::Sqrt, denominator, context())), basis);
                    return take(divide(top, bottom, context()));
                }
            }
        }
        argument = take(algebra::expand(argument, context())).expression();
        std::vector<Condition> conditions;
        auto normalized = rewrite(argument, false, conditions);
        if (conditions.empty() && !same(argument, normalized))
            argument = take(algebra::expand(normalized, context())).expression();
    }
    if (const auto root = real_square_root(argument)) return *root;
    for (const auto &root : basis) {
        take(execution_.step());
        if (same(argument, root.argument)) return root.expression;
        auto ratio = proportional(argument, root.argument);
        if (!ratio || ratio->is_negative() || ratio->is_zero()) continue;
        auto factor = take(ratio->exact_square_root(execution_));
        if (factor)
            return take(multiply(take(lmcas::detail::make_number(std::move(*factor), execution_)),
                root.expression, context()));
        if (!argument.number_properties()) {
            const auto base = root.expression;
            auto scale = take(apply(Function::Sqrt,
                take(lmcas::detail::make_number(std::move(*ratio), execution_)), context()));
            scale = canonical_radical(scale, basis);
            return take(multiply(scale, base, context()));
        }
    }
    take(execution_.terms(basis.size() + 1));
    basis.push_back({value, std::move(argument)});
    return value;
}

Expression Reasoning::rational_radicals(const Expression &value, std::vector<Radical> &basis) {
    Recursion recursion(execution_);
    if (!recursion) throw recursion.error();
    take(execution_.step());
    if (value.precision() || value.binding_scope()) return value;
    if (value.function() == Function::Sqrt) return canonical_radical(value, basis);
    std::vector<Expression> children;
    bool changed = false;
    for (std::size_t i = 0; i < value.child_count(); ++i) {
        const auto original = take(value.child(i));
        auto child = rational_radicals(original, basis);
        if (!changed && !same(child, original)) {
            changed = true;
            children.reserve(value.child_count());
            for (std::size_t j = 0; j < i; ++j) children.push_back(take(value.child(j)));
        }
        if (changed) children.push_back(std::move(child));
    }
    return changed ? rebuild(value, std::move(children)) : value;
}

std::optional<Expression> Reasoning::algebraic_product(const Expression &product, bool formal,
    std::vector<Condition> &conditions) {
    const auto find = [&](const auto &self, const Expression &factor) -> std::optional<Expression> {
        Recursion recursion(execution_);
        if (!recursion) throw recursion.error();
        take(execution_.step());
        if (factor.precision()) return std::nullopt;
        if (factor.function() == Function::Sign) {
            const auto argument = take(factor.child(0));
            if (is(argument, Property::Real)) {
                const auto partner = [&](const auto &visit, const Expression &node) -> std::optional<Expression> {
                    Recursion recursion(execution_);
                    if (!recursion) throw recursion.error();
                    take(execution_.step());
                    if (node.precision()) return std::nullopt;
                    if (same(node, argument) ||
                        (node.function() == Function::Abs && same(take(node.child(0)), argument))) return node;
                    if (node.kind() == Kind::Multiply || node.kind() == Kind::NaryMultiply)
                        for (std::size_t i = 0; i < node.child_count(); ++i)
                            if (auto found = visit(visit, take(node.child(i)))) return found;
                    return std::nullopt;
                };
                auto second = partner(partner, product);
                if (second) {
                    const bool argument_factor = same(*second, argument);
                    std::optional<Expression> first = factor;
                    auto rest = strip_factors(product, first, second);
                    const auto count = conditions.size();
                    if (!rest || require_finite(*rest, formal, conditions)) {
                        auto combined = argument_factor ? take(apply(Function::Abs, argument, context())) : argument;
                        if (rest) combined = take(multiply(std::move(*rest), std::move(combined), context()));
                        return rewrite(combined, formal, conditions);
                    }
                    conditions.erase(conditions.begin() + count, conditions.end());
                }
            }
        }
        if (factor.kind() == Kind::Power) {
            auto exponent = take(factor.child(1));
            const auto p = exponent.number_properties();
            auto base = take(factor.child(0));
            const auto shape = base.shape();
            if (p && p->finite && !p->integer && shape && shape->kind == ShapeKind::Scalar) {
                bool skipped = false;
                const auto partner = [&](const auto &visit, const Expression &node) -> std::optional<Expression> {
                    Recursion recursion(execution_);
                    if (!recursion) throw recursion.error();
                    take(execution_.step());
                    if (node.precision()) return std::nullopt;
                    if (!skipped && same(node, factor)) { skipped = true; return std::nullopt; }
                    if (same(node, base)) return node;
                    if (node.kind() == Kind::Power) {
                        const auto q = take(node.child(1)).number_properties();
                        if (q && q->finite && same(take(node.child(0)), base)) return node;
                    } else if (node.function() == Function::Sqrt && same(take(node.child(0)), base)) {
                        return node;
                    }
                    if (node.kind() == Kind::Multiply || node.kind() == Kind::NaryMultiply)
                        for (std::size_t i = 0; i < node.child_count(); ++i)
                            if (auto found = visit(visit, take(node.child(i)))) return found;
                    return std::nullopt;
                };
                auto second = partner(partner, product);
                if (second) {
                    auto other = same(*second, base) ? take(integer(1, context())) :
                        second->kind() == Kind::Power ? take(second->child(1)) :
                        take(divide(take(integer(1, context())), take(integer(2, context())), context()));
                    const auto q = other.number_properties();
                    const bool positive = !p->zero && !p->signbit && !q->zero && !q->signbit;
                    const auto count = conditions.size();
                    if (positive ? require_finite(base, formal, conditions) :
                        require_finite_nonzero(base, formal, conditions)) {
                        std::optional<Expression> first = factor;
                        auto rest = strip_factors(product, first, second);
                        if (!rest || require_finite(*rest, formal, conditions)) {
                            auto combined = take(power(std::move(base),
                                take(add(std::move(exponent), std::move(other), context())), context()));
                            if (rest) combined = take(multiply(std::move(*rest), std::move(combined), context()));
                            return rewrite(combined, formal, conditions);
                        }
                    }
                    conditions.erase(conditions.begin() + count, conditions.end());
                }
            }
        }
        if (factor.kind() == Kind::Multiply || factor.kind() == Kind::NaryMultiply)
            for (std::size_t i = 0; i < factor.child_count(); ++i)
                if (auto combined = self(self, take(factor.child(i)))) return combined;
        return std::nullopt;
    };
    return find(find, product);
}

} // namespace lmcas::semantics::detail
