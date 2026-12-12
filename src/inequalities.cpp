#include <lmcas/inequalities.hpp>
#include <lmcas/sets.hpp>
#include <lmcas/solve.hpp>

#include "rational_projection.hpp"

namespace lmcas::solve {
namespace {
using algebra::polynomial_detail::Coefficients;
using algebra::polynomial_detail::PolynomialWork;
using algebra::polynomial_detail::Unsupported;
using algebra::polynomial_detail::Fraction;
using algebra::polynomial_detail::RationalProjection;
using algebra::polynomial_detail::take;

void check_relation(InequalityRelation relation) {
    switch (relation) {
    case InequalityRelation::Greater:
    case InequalityRelation::GreaterEqual:
    case InequalityRelation::Less:
    case InequalityRelation::LessEqual: return;
    }
    throw Failure{ErrorCode::InvalidArgument, "invalid inequality relation"};
}

bool satisfies(int sign, InequalityRelation relation) {
    switch (relation) {
    case InequalityRelation::Greater: return sign > 0;
    case InequalityRelation::GreaterEqual: return sign >= 0;
    case InequalityRelation::Less: return sign < 0;
    case InequalityRelation::LessEqual: return sign <= 0;
    }
    return false;
}

struct Event {
    Expression value;
    bool flip;
    bool zero;
    bool hole;
};

class RationalWork : public RationalProjection {
public:
    using RationalProjection::RationalProjection;

    Expression solution(Fraction fraction, InequalityRelation relation) {
        std::vector<Event> events;
        bool numerator_hole = false;
        for (auto &hole : holes_) {
            work_.step();
            if (identical(hole, fraction.denominator)) continue;
            if (identical(hole, fraction.numerator)) numerator_hole = true;
            else roots(std::move(hole), false, true, false, events);
        }
        int sign = fraction.numerator.empty() ? 0 :
            (fraction.numerator.back().number_properties()->signbit ==
             fraction.denominator.back().number_properties()->signbit ? 1 : -1);
        roots(std::move(fraction.numerator), true, numerator_hole, true, events);
        roots(std::move(fraction.denominator), false, true, true, events);
        std::sort(events.begin(), events.end(), [&](const Event &left, const Event &right) {
            work_.step();
            return take(numeric_compare(left.value, right.value, work_.context())) < 0;
        });
        std::size_t count = 0;
        for (std::size_t i = 0; i < events.size(); ++i) {
            work_.step();
            if (count && take(numeric_compare(events[count - 1].value, events[i].value, work_.context())) == 0) {
                auto &previous = events[count - 1];
                previous.flip = previous.flip != events[i].flip;
                previous.zero = previous.zero || events[i].zero;
                previous.hole = previous.hole || events[i].hole;
            } else {
                if (count != i) events[count] = std::move(events[i]);
                ++count;
            }
        }
        events.erase(events.begin() + static_cast<std::ptrdiff_t>(count), events.end());

        const auto negative_infinity = take(infinity(InfinitySign::Negative, work_.context()));
        auto upper = take(infinity(InfinitySign::Positive, work_.context()));
        std::vector<Expression> intervals;
        const auto append = [&](Expression lower, Expression upper, bool closed) {
            work_.storage(work_.sum(intervals.size(), 1));
            intervals.push_back(take(sets::interval(std::move(lower), std::move(upper),
                closed, closed, work_.context())));
        };
        for (std::size_t i = events.size(); i != 0; --i) {
            work_.step();
            const auto &event = events[i - 1];
            if (satisfies(sign, relation)) append(event.value, upper, false);
            if (!event.hole && (event.zero || !sign) && satisfies(0, relation))
                append(event.value, event.value, true);
            if (event.flip) sign = -sign;
            upper = event.value;
        }
        if (satisfies(sign, relation)) append(negative_infinity, std::move(upper), false);
        auto result = take(sets::normalize(take(sets::interval_union(std::move(intervals), work_.context())),
            work_.context()));
        if (!result) throw Unsupported{};
        work_.measure_output(*result);
        return std::move(*result);
    }

private:
    void roots(Coefficients coefficients, bool zero, bool hole, bool changes_sign,
               std::vector<Event> &events) {
        if (coefficients.size() < 2) return;
        auto points = work_.roots(std::move(coefficients), RootDomain::Real);
        work_.storage(work_.sum(events.size(), points.size()));
        for (auto &root : points) {
            work_.step();
            const bool flip = changes_sign && algebra::polynomial_detail::changes_sign_at(root);
            events.push_back({std::move(root.value), flip, zero, hole});
        }
    }
};

Expression entire_line(Context &context) {
    auto lower = take(infinity(InfinitySign::Negative, context));
    auto upper = take(infinity(InfinitySign::Positive, context));
    auto interval = take(sets::interval(std::move(lower), std::move(upper), false, false, context));
    return take(sets::interval_union({std::move(interval)}, context));
}
} // namespace

Outcome<std::optional<IntervalCase>> rational_inequality(Expression expression, Expression variable,
    InequalityRelation relation, Context &context) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        RationalWork projection(std::move(variable), context);
        check_relation(relation);
        auto fraction = projection.input(expression);
        return IntervalCase{projection.solution(std::move(fraction), relation), projection.work().conditions()};
    });
}

Outcome<std::optional<IntervalCase>> inequalities(const std::vector<Inequality> &conditions,
    Expression variable, Context &context) {
    return algebra::polynomial_detail::recognized<IntervalCase>([&] {
        PolynomialWork work(variable, algebra::CoefficientDomain::Rational, context);
        detail::Execution execution(context);
        work.storage(conditions.size());
        for (const auto &condition : conditions) {
            work.step();
            check_relation(condition.relation);
            take(detail::measure(condition.expression, execution));
        }
        auto result = entire_line(context);
        bool unsupported = false;
        for (const auto &condition : conditions) {
            work.step();
            auto solved = take(rational_inequality(condition.expression, variable, condition.relation, context));
            if (!solved) { unsupported = true; continue; }
            for (auto &premise : solved->conditions) work.append(std::move(premise));
            auto intersection = take(sets::intersect(result, std::move(solved->intervals), context));
            if (!intersection) { unsupported = true; continue; }
            result = std::move(*intersection);
        }
        if (unsupported) throw Unsupported{};
        work.measure_output(result);
        return IntervalCase{std::move(result), work.conditions()};
    });
}

} // namespace lmcas::solve
