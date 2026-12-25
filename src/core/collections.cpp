#include <lmcas/collections.hpp>
#include "expression_internal.hpp"

namespace lmcas::collections {
namespace {
using detail::Children;
using detail::Execution;
using detail::Kind;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
template<class T, class F> Outcome<T> checked(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<T> {
        try {
            Execution execution(context);
            take(execution.step());
            return call(execution);
        } catch (const Failure &failure) { return failure; }
    });
}
const Children &members(const Expression &set, Execution &execution) {
    take(detail::measure(set, execution));
    if (set.kind() != Kind::FiniteSet)
        throw Failure{ErrorCode::InvalidArgument, "finite expression set required"};
    return detail::compound(*detail::ExpressionAccess::get(set))->children;
}
enum class Operation { Union, Intersection, Difference, SymmetricDifference };

Expression merge(const Expression &left, const Expression &right, Operation operation, Execution &execution) {
    const auto &a = members(left, execution), &b = members(right, execution);
    std::vector<Expression> output;
    std::size_t emitted = 0;
    bool changed = false;
    const auto append = [&](const Expression &value) {
        take(execution.step());
        if (emitted > std::numeric_limits<std::size_t>::max() - 2)
            throw Failure{ErrorCode::ResourceLimit, "set size overflow"};
        take(execution.nodes(emitted + 2));
        if (!changed && emitted < a.size() && &value == &a[emitted]) { ++emitted; return; }
        if (!changed) {
            output.reserve(emitted + 1);
            for (std::size_t k = 0; k < emitted; ++k) output.push_back(a[k]);
            changed = true;
        }
        output.push_back(value);
        ++emitted;
    };
    std::size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) {
        const int order = take(detail::structural_compare(a[i], b[j], execution));
        if (order < 0) {
            if (operation != Operation::Intersection) append(a[i]);
            ++i;
        } else if (order > 0) {
            if (operation == Operation::Union || operation == Operation::SymmetricDifference) append(b[j]);
            ++j;
        } else {
            if (operation == Operation::Union || operation == Operation::Intersection) append(a[i]);
            ++i; ++j;
        }
    }
    if (operation != Operation::Intersection)
        while (i < a.size()) append(a[i++]);
    if (operation == Operation::Union || operation == Operation::SymmetricDifference)
        while (j < b.size()) append(b[j++]);
    if (!changed) {
        if (emitted == a.size()) return left;
        output.reserve(emitted);
        for (std::size_t k = 0; k < emitted; ++k) output.push_back(a[k]);
    }
    return take(detail::checked_compound(Kind::FiniteSet, std::move(output), 0, 0, 0, execution));
}
} // namespace

Outcome<Expression> finite_set(std::vector<Expression> elements, Context &context) {
    return checked<Expression>(context, [&](Execution &execution) {
        return take(detail::checked_compound(Kind::FiniteSet, std::move(elements), 0, 0, 0, execution));
    });
}
Outcome<bool> contains(Expression set, Expression value, Context &context) {
    return checked<bool>(context, [&](Execution &execution) {
        const auto &values = members(set, execution);
        take(detail::measure(value, execution));
        std::size_t lower = 0, upper = values.size();
        while (lower < upper) {
            const auto middle = lower + (upper - lower) / 2;
            const int order = take(detail::structural_compare(values[middle], value, execution));
            if (!order) return true;
            if (order < 0) lower = middle + 1;
            else upper = middle;
        }
        return false;
    });
}
Outcome<bool> subset(Expression left, Expression right, Context &context) {
    return checked<bool>(context, [&](Execution &execution) {
        const auto &a = members(left, execution), &b = members(right, execution);
        if (a.size() > b.size()) return false;
        std::size_t i = 0, j = 0;
        while (i < a.size() && j < b.size()) {
            const int order = take(detail::structural_compare(a[i], b[j], execution));
            if (order < 0) return false;
            if (!order) ++i;
            ++j;
        }
        return i == a.size();
    });
}
#define LMCAS_SET_OPERATION(NAME, OPERATION) \
Outcome<Expression> NAME(Expression left, Expression right, Context &context) { \
    return checked<Expression>(context, [&](Execution &execution) { \
        return merge(left, right, Operation::OPERATION, execution); \
    }); \
}
LMCAS_SET_OPERATION(unite, Union)
LMCAS_SET_OPERATION(intersect, Intersection)
LMCAS_SET_OPERATION(difference, Difference)
LMCAS_SET_OPERATION(symmetric_difference, SymmetricDifference)
#undef LMCAS_SET_OPERATION
} // namespace lmcas::collections
