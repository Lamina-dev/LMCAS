#include <lmcas/surface_geometry.hpp>
#include <lmcas/rules.hpp>

#include "calculus/differentiation_internal.hpp"
#include "core/expression_internal.hpp"
#include "semantics/scope.hpp"
#include "semantics/internal.hpp"

namespace lmcas::geometry {
namespace {
using Kind = ExpressionKind;
using semantics::Condition;
using semantics::Property;
using semantics::Result;
using semantics::ResultKind;
using semantics::Verdict;
using Entries = std::vector<Expression>;

struct Unresolved {};

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) {
    if (!result) throw result.error();
}

class SurfaceWork {
public:
    explicit SurfaceWork(Context &context) : execution_(context) {}
    Context &context() { return execution_.context(); }
    void step() { take(execution_.step()); }

    void append(const Condition &condition) {
        for (const auto &existing : conditions_) {
            step();
            if (take(semantics::detail::condition_equal(existing, condition, execution_))) return;
        }
        take(execution_.terms(conditions_.size() + 1));
        conditions_.push_back(condition);
    }
    void premise(const Expression &value, Property property, bool truth = true) {
        premise({value, property, truth});
    }
    void premise(const Condition &condition) {
        const auto proof = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::query(condition, context()));
        }();
        for (const auto &premise : proof.conditions()) append(premise);
        if (proof.verdict() == Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "surface geometry premise is false"};
        if (proof.verdict() == Verdict::Undetermined) append(condition);
    }
    void scalar(const Expression &value) {
        take(detail::measure(value, execution_));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Scalar)
            throw Failure{ErrorCode::InvalidArgument, "surface geometry requires scalar values"};
    }
    void surface(const Surface &surface) {
        take(execution_.check());
        if (surface.coordinates.size() != 3)
            throw Failure{ErrorCode::InvalidArgument, "surface requires three coordinates"};
        take(execution_.terms(3));
        for (std::size_t i = 0; i < 3; ++i) {
            const auto &coordinate = surface.coordinates[i];
            take(detail::measure(coordinate, execution_));
            if (coordinate.kind() != Kind::Symbol)
                throw Failure{ErrorCode::InvalidArgument, "surface coordinate must be a symbol"};
            for (std::size_t j = 0; j < i; ++j) {
                step();
                if (coordinate.symbol_name() == surface.coordinates[j].symbol_name())
                    throw Failure{ErrorCode::InvalidArgument, "surface coordinates must be distinct"};
            }
        }
        scalar(surface.value);
    }
    Expression simplified(Expression value) {
        const auto result = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(semantics::simplify(value, context()));
        }();
        for (const auto &condition : result.conditions())
            premise(condition);
        return result.expression();
    }
    Expression stored(Expression value) {
        scalar(value);
        premise(value, Property::Defined);
        premise(value, Property::Finite);
        premise(value, Property::Real);
        auto exact = [&] {
            detail::AssumptionScope scope(context(), conditions_);
            return take(detail::exact_stored_entry(std::move(value), precision_, execution_));
        }();
        if (!exact) throw Unresolved{};
        return simplified(std::move(*exact));
    }
    Entries point(Expression value) {
        take(detail::measure(value, execution_));
        if (!value.shape()) throw Unresolved{};
        if (value.shape()->kind != ShapeKind::Vector || value.shape()->rows != 3)
            throw Failure{ErrorCode::InvalidArgument, "surface point must be a three-component vector"};
        if (value.kind() != Kind::Vector) value = simplified(std::move(value));
        if (value.kind() != Kind::Vector) throw Unresolved{};
        take(execution_.terms(3));
        Entries result;
        result.reserve(3);
        for (std::size_t i = 0; i < 3; ++i) {
            step();
            result.push_back(stored(take(value.child(i))));
        }
        return result;
    }
    Entries gradient(const Surface &surface, const Entries &point) {
        take(execution_.terms(3));
        std::vector<Rule> replacements;
        replacements.reserve(3);
        for (std::size_t i = 0; i < 3; ++i) {
            step();
            replacements.push_back(take(rule(surface.coordinates[i], point[i], context())));
        }
        const auto at = take(substitute(surface.value, replacements, context()));
        premise(at, Property::Defined);
        premise(at, Property::Finite);
        take(execution_.terms(3));
        Entries result;
        result.reserve(3);
        for (const auto &coordinate : surface.coordinates) {
            step();
            const auto derivative = [&] {
                detail::AssumptionScope premises(context(), conditions_);
                // These bind the defining coordinates, not symbols in the supplied point.
                detail::AssumptionScope x(context(), surface.coordinates[0]);
                detail::AssumptionScope y(context(), surface.coordinates[1]);
                detail::AssumptionScope z(context(), surface.coordinates[2]);
                return take(detail::differentiate_with_conditions(surface.value, coordinate, context()));
            }();
            if (derivative.kind() == ResultKind::Unevaluated) throw Unresolved{};
            for (const auto &condition : derivative.conditions()) {
                step();
                premise(take(semantics::substitute(condition, replacements, context())));
            }
            auto component = take(substitute(derivative.expression(), replacements, context()));
            result.push_back(stored(std::move(component)));
        }
        require_direction(result);
        return result;
    }
    Expression arithmetic(Kind kind, Expression left, Expression right) {
        auto result = take(detail::binary(kind, std::move(left), std::move(right), execution_));
        return detail::number(result) ? result : simplified(std::move(result));
    }
    Expression dot(const Entries &left, const Entries &right) {
        detail::AssumptionScope scope(context(), conditions_);
        return take(detail::exact_product_sum(left.data(), 1, right.data(), 1, left.size(), execution_));
    }
    void require_direction(const Entries &entries) {
        for (const auto &entry : entries) {
            step();
            detail::AssumptionScope scope(context(), conditions_);
            if (take(semantics::query(entry, Property::Nonzero, context())).verdict() == Verdict::Proven)
                return;
        }
        premise(dot(entries, entries), Property::Nonzero);
    }
    Entries normalized(Entries entries) {
        std::optional<Expression> scale;
        for (const auto &entry : entries) {
            step();
            const auto *number = detail::number(entry);
            if (!number) {
                scale.reset();
                break;
            }
            if (number->is_zero()) continue;
            auto magnitude = number->is_negative() ? take(negate(entry, context())) : entry;
            if (!scale || take(detail::number(magnitude)->compare(*detail::number(*scale), execution_)) > 0)
                scale = std::move(magnitude);
        }
        // Only a positive exact numeric scale may cancel without changing orientation.
        if (scale && take(detail::number(*scale)->compare(
                take(detail::Number::integer(1, execution_)), execution_)) != 0) {
            for (auto &entry : entries) {
                step();
                if (!detail::number(entry)->is_zero())
                    entry = arithmetic(Kind::Divide, std::move(entry), *scale);
            }
        }
        const auto length = simplified(take(apply(Function::Sqrt, dot(entries, entries), context())));
        for (auto &entry : entries) {
            step();
            entry = arithmetic(Kind::Divide, std::move(entry), length);
        }
        return entries;
    }
    Expression rounded(Expression value) {
        premise(value, Property::Defined);
        return precision_ == 0 ? std::move(value) :
            take(detail::round_result(std::move(value), precision_, execution_));
    }
    void measure(const Expression &value, std::size_t &nodes) {
        take(detail::measure(value, execution_));
        const auto count = detail::ExpressionAccess::get(value)->occurrences;
        if (count > execution_.limits().max_output_nodes - nodes)
            throw Failure{ErrorCode::ResourceLimit, "surface result occurrence budget exhausted"};
        nodes += count;
    }
    void measure_conditions(std::size_t &nodes) {
        for (const auto &condition : conditions_)
            take(semantics::detail::measure_condition(condition, execution_, nodes));
    }
    Result finish(Entries normal) {
        auto result = rounded(take(vector(std::move(normal), context())));
        std::size_t nodes = 0;
        measure(result, nodes);
        measure_conditions(nodes);
        const auto kind = conditions_.empty() ? ResultKind::Value : ResultKind::Conditional;
        return semantics::detail::SemanticAccess::result(kind, std::move(result), std::move(conditions_));
    }
    Plane finish(Entries normal, Expression constant) {
        auto n = rounded(take(vector(std::move(normal), context())));
        auto d = rounded(std::move(constant));
        std::size_t nodes = 0;
        measure(n, nodes);
        measure(d, nodes);
        measure_conditions(nodes);
        return {std::move(n), std::move(d), std::move(conditions_)};
    }
private:
    detail::Execution execution_;
    std::int64_t precision_ = 0;
    std::vector<Condition> conditions_;
};

template<class T, class F>
Outcome<std::optional<T>> run(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<T>> {
        try {
            SurfaceWork work(context);
            return std::optional<T>{call(work)};
        } catch (const Unresolved &) {
            return std::optional<T>{};
        } catch (const Failure &failure) {
            return failure;
        }
    });
}
} // namespace

Outcome<std::optional<Result>> surface_normal(const Surface &surface, Expression point, Context &context) {
    return run<Result>(context, [&](SurfaceWork &work) {
        work.surface(surface);
        const auto entries = work.point(std::move(point));
        return work.finish(work.normalized(work.gradient(surface, entries)));
    });
}

Outcome<std::optional<Plane>> tangent_plane(const Surface &surface, Expression point, Context &context) {
    return run<Plane>(context, [&](SurfaceWork &work) {
        work.surface(surface);
        const auto entries = work.point(std::move(point));
        auto gradient = work.gradient(surface, entries);
        auto constant = work.dot(gradient, entries);
        return work.finish(std::move(gradient), std::move(constant));
    });
}
} // namespace lmcas::geometry
