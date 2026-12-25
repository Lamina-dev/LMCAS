#include "expression_internal.hpp"

namespace lmcas::detail {
namespace {
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
template<class T> int order(const T &a, const T &b) { return a < b ? -1 : b < a ? 1 : 0; }
int names(std::string_view a, std::string_view b, Execution &execution) {
    take(execution.step(std::min(a.size(), b.size())));
    return a.compare(b);
}

int compare(const Expression &left, const Expression &right, Execution &execution, ComparedNodes &compared) {
    Recursion recursion(execution);
    if (!recursion) throw recursion.error();
    take(execution.step());
    const auto *a = ExpressionAccess::get(left), *b = ExpressionAccess::get(right);
    if (a == b) return 0;
    if (const int value = order(a->hash, b->hash)) return value;
    if (const int value = order(a->kind, b->kind)) return value;
    if (a->depth > 1 && compared.seen(left, right)) return 0;
    if (const int value = order(a->shape.has_value(), b->shape.has_value())) return value;
    if (a->shape) {
        if (const int value = order(a->shape->kind, b->shape->kind)) return value;
        if (const int value = order(a->shape->rows, b->shape->rows)) return value;
        if (const int value = order(a->shape->cols, b->shape->cols)) return value;
        if (a->shape->dimensions && b->shape->dimensions) {
            take(execution.step(std::min(a->shape->dimensions->size(), b->shape->dimensions->size())));
            if (const int value = order(*a->shape->dimensions, *b->shape->dimensions)) return value;
        }
    }
    if (const auto *number = std::get_if<Number>(&a->payload))
        return take(number->compare_structure(std::get<Number>(b->payload), execution));
    if (a->kind == Kind::Symbol) return names(left.symbol_name(), right.symbol_name(), execution);
    const auto &ac = *compound(*a), &bc = *compound(*b);
    if (const int value = order(ac.precision, bc.precision)) return value;
    if (const int value = order(ac.children.size(), bc.children.size())) return value;
    if (a->kind == Kind::Call) {
        if (const int value = order(ac.metadata.index(), bc.metadata.index())) return value;
        if (const auto *function = std::get_if<Function>(&ac.metadata)) {
            if (const int value = order(*function, std::get<Function>(bc.metadata))) return value;
        } else {
            const auto &af = std::get<SymbolicFunction>(ac.metadata), &bf = std::get<SymbolicFunction>(bc.metadata);
            if (const int value = names(af.name(), bf.name(), execution)) return value;
            if (const int value = order(af.arity(), bf.arity())) return value;
            if (const int value = order(af.result_domain(), bf.result_domain())) return value;
        }
    } else if (is_binding(a->kind)) {
        if (const int value = order(binding_domain(ac.metadata), binding_domain(bc.metadata))) return value;
        if (a->kind == Kind::Limit)
            if (const int value = order(std::get<LimitVariable>(ac.metadata).direction,
                                        std::get<LimitVariable>(bc.metadata).direction)) return value;
        if (const int value = order(left.transform_type(), right.transform_type())) return value;
        if (const int value = order(left.quantifier_type(), right.quantifier_type())) return value;
        if (const int value = compare(*binding_variable(ac.metadata),
                                     *binding_variable(bc.metadata), execution, compared)) return value;
    } else if (a->kind == Kind::Interval) {
        const auto &ar = std::get<IntervalClosure>(ac.metadata), &br = std::get<IntervalClosure>(bc.metadata);
        if (const int value = order(ar.lower_closed, br.lower_closed)) return value;
        if (const int value = order(ar.upper_closed, br.upper_closed)) return value;
    } else if (a->kind == Kind::NumberDomain) {
        if (const int value = order(std::get<NumberDomain>(ac.metadata), std::get<NumberDomain>(bc.metadata))) return value;
    } else if (a->kind == Kind::Relation) {
        if (const int value = order(std::get<RelationOp>(ac.metadata), std::get<RelationOp>(bc.metadata))) return value;
    } else if (a->kind == Kind::Quantity) {
        const auto &aq = *std::get<QuantityMetadata>(ac.metadata), &bq = *std::get<QuantityMetadata>(bc.metadata);
        if (const int value = take(units::compare(aq.unit.dimension(), bq.unit.dimension(), execution.context()))) return value;
        if (const int value = compare(aq.unit.scale_to_base(), bq.unit.scale_to_base(), execution, compared)) return value;
        if (const int value = names(aq.display_unit, bq.display_unit, execution)) return value;
    } else if (a->kind == Kind::AlgebraicRoot) {
        const auto &ar = std::get<AlgebraicRoot>(ac.metadata), &br = std::get<AlgebraicRoot>(bc.metadata);
        if (const int value = order(ar.index(), br.index())) return value;
        if (const int value = order(ar.coefficients().size(), br.coefficients().size())) return value;
        for (std::size_t i = 0; i < ar.coefficients().size(); ++i)
            if (const int value = compare(ar.coefficients()[i], br.coefficients()[i], execution, compared)) return value;
    }
    for (std::size_t i = 0; i < ac.children.size(); ++i)
        if (const int value = compare(ac.children[i], bc.children[i], execution, compared)) return value;
    return 0;
}
} // namespace

Outcome<int> structural_compare(const Expression &left, const Expression &right, Execution &execution) {
    try {
        take(measure(left, execution));
        take(measure(right, execution));
        ComparedNodes compared;
        return compare(left, right, execution, compared);
    } catch (const Failure &failure) { return failure; }
}

Outcome<void> Children::normalize_set(Execution &execution) {
    try {
        if (view()) {
            std::vector<Expression> values(begin(), end());
            storage_.emplace<2>(std::move(values));
        }
        take(execution.step(size()));
        for (const auto &value : *this) take(measure(value, execution));
        if (size() < 2) return {};
        auto *pair = std::get_if<1>(&storage_);
        if (pair) {
            const int order = take(structural_compare((*pair)[0], (*pair)[1], execution));
            if (order > 0) std::swap((*pair)[0], (*pair)[1]);
            if (!order) {
                auto value = std::move((*pair)[0]);
                storage_.emplace<0>(std::move(value));
            }
            return {};
        }
        auto &values = std::get<2>(storage_);
        auto *first = values.data();
        auto *last = first + size();
        const auto compare = [&](const Expression &a, const Expression &b) {
            take(execution.step());
            const auto *left = ExpressionAccess::get(a), *right = ExpressionAccess::get(b);
            if (left == right) return 0;
            if (left->hash != right->hash) return order(left->hash, right->hash);
            return take(structural_compare(a, b, execution));
        };
        const auto less = [&](const Expression &a, const Expression &b) {
            return compare(a, b) < 0;
        };
        if (!std::is_sorted(first, last, less)) std::sort(first, last, less);
        const auto *end = std::unique(first, last, [&](const Expression &a, const Expression &b) {
            return compare(a, b) == 0;
        });
        const auto count = static_cast<std::size_t>(end - first);
        if (count == 1) {
            auto value = std::move(first[0]);
            storage_.emplace<0>(std::move(value));
        } else if (count == 2) {
            auto remaining = std::array<Expression, 2>{std::move(first[0]), std::move(first[1])};
            storage_.emplace<1>(std::move(remaining));
        } else {
            values.erase(values.begin() + static_cast<std::ptrdiff_t>(count), values.end());
        }
        return {};
    } catch (const Failure &failure) { return failure; }
}
} // namespace lmcas::detail
