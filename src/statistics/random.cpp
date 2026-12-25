#include <lmcas/random.hpp>

#include "core/expression_internal.hpp"
#include <lmmc/numeric_random.h>
#include <lmmc/decimal_integer.h>
#include <array>

namespace lmcas::random {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;
using Native = std::unique_ptr<lmmc_numeric_rng_t, decltype(&lmmc_numeric_rng_delete)>;
using Array = std::unique_ptr<lmmc_numeric_array_t, decltype(&lmmc_numeric_array_delete)>;

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }
Native cloned(const lmmc_numeric_rng_t *source, detail::NumericCall &call) {
    auto result = lmmc_numeric_rng_clone_q(source, &call.context);
    Native owned(result.rng, lmmc_numeric_rng_delete);
    call.check(result.code, result.status);
    return owned;
}
using Real = NumberNumericAccess::Real;
Real lower(Expression value, std::int64_t precision, Execution &execution) {
    return NumberNumericAccess::lower(std::move(value), precision, execution,
        "sampling requires finite real parameters");
}
Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}
std::size_t parameter_count(Distribution kind) {
    switch (kind) {
    case Distribution::Uniform: case Distribution::Normal: case Distribution::Gamma:
    case Distribution::Beta: case Distribution::F: return 2;
    case Distribution::Exponential: case Distribution::ChiSquared: case Distribution::StudentT:
    case Distribution::Poisson: case Distribution::Binomial: return 1;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown sampling distribution"};
}
lmmc_numeric_result_t continuous(Distribution kind, lmmc_numeric_rng_t *rng,
    lmmc_numeric_real_view_t first, lmmc_numeric_real_view_t second, const lmmc_numeric_context_t *context) {
    switch (kind) {
    case Distribution::Uniform: return lmmc_numeric_rng_uniform_q(rng, first, second, context);
    case Distribution::Normal: return lmmc_numeric_rng_normal_q(rng, first, second, context);
    case Distribution::Exponential: return lmmc_numeric_rng_exponential_q(rng, first, context);
    case Distribution::Gamma: return lmmc_numeric_rng_gamma_q(rng, first, second, context);
    case Distribution::Beta: return lmmc_numeric_rng_beta_q(rng, first, second, context);
    case Distribution::ChiSquared: return lmmc_numeric_rng_chi_squared_q(rng, first, context);
    case Distribution::StudentT: return lmmc_numeric_rng_student_t_q(rng, first, context);
    case Distribution::F: return lmmc_numeric_rng_f_q(rng, first, second, context);
    default: throw Failure{ErrorCode::InternalInvariant, "invalid continuous sampling dispatch"};
    }
}
std::size_t vector_size(const Expression &values, Execution &execution) {
    take(detail::measure(values, execution));
    if (values.kind() != ExpressionKind::Vector)
        throw Failure{ErrorCode::InvalidArgument, "random selection requires an explicit vector"};
    return values.child_count();
}
}

void Generator::Delete::operator()(lmmc_numeric_rng *value) const noexcept { lmmc_numeric_rng_delete(value); }
Generator::~Generator() = default;
Generator::Generator(Generator &&) noexcept = default;
Generator &Generator::operator=(Generator &&) noexcept = default;

Outcome<Generator> Generator::create(std::uint64_t seed, Context &context) {
    return detail::guarded([&]() -> Outcome<Generator> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            auto result = lmmc_numeric_rng_create_q(seed, &call.context);
            Native owned(result.rng, lmmc_numeric_rng_delete);
            call.check(result.code, result.status);
            return Generator(owned.release());
        } catch (const Failure &error) { return error; }
    });
}
Outcome<Generator> Generator::clone(Context &context) const {
    return detail::guarded([&]() -> Outcome<Generator> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            auto result = cloned(state_.get(), call);
            return Generator(result.release());
        } catch (const Failure &error) { return error; }
    });
}
Outcome<void> Generator::seed(std::uint64_t value, Context &context) {
    return detail::guarded([&]() -> Outcome<void> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto result = lmmc_numeric_rng_seed_q(state_.get(), value, &call.context);
            call.check(result.code, result.status);
            return {};
        } catch (const Failure &error) { return error; }
    });
}
Outcome<void> Generator::jump(Context &context) {
    return detail::guarded([&]() -> Outcome<void> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto result = lmmc_numeric_rng_jump_q(state_.get(), &call.context);
            call.check(result.code, result.status);
            return {};
        } catch (const Failure &error) { return error; }
    });
}
Outcome<void> Generator::long_jump(Context &context) {
    return detail::guarded([&]() -> Outcome<void> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto result = lmmc_numeric_rng_long_jump_q(state_.get(), &call.context);
            call.check(result.code, result.status);
            return {};
        } catch (const Failure &error) { return error; }
    });
}
Outcome<std::uint64_t> Generator::next(Context &context) {
    return detail::guarded([&]() -> Outcome<std::uint64_t> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            std::uint64_t value = 0;
            const auto result = lmmc_numeric_rng_next_u64_q(state_.get(), &value, &call.context);
            call.check(result.code, result.status);
            return value;
        } catch (const Failure &error) { return error; }
    });
}
Outcome<std::int64_t> Generator::integer(std::int64_t lower, std::int64_t upper, Context &context) {
    return detail::guarded([&]() -> Outcome<std::int64_t> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            std::int64_t value = 0;
            const auto result = lmmc_numeric_rng_integer_q(state_.get(), lower, upper, &value, &call.context);
            call.check(result.code, result.status);
            return value;
        } catch (const Failure &error) { return error; }
    });
}
Outcome<Expression> Generator::sample(const Request &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            const auto count = parameter_count(request.distribution);
            if (request.parameters.size() != count)
                throw Failure{ErrorCode::InvalidArgument, "incorrect sampling parameter count"};
            std::array<Real, 2> parameters;
            for (std::size_t i = 0; i < count; ++i) parameters[i] = lower(request.parameters[i], precision, execution);
            auto candidate = cloned(state_.get(), call);
            const bool discrete = request.distribution == Distribution::Poisson || request.distribution == Distribution::Binomial;
            auto output = [&]() -> Expression {
                if (discrete) {
                    std::size_t value = 0;
                    const auto result = request.distribution == Distribution::Poisson ?
                        lmmc_numeric_rng_poisson_q(candidate.get(), parameters[0].view(), &value, &call.context) :
                        lmmc_numeric_rng_binomial_q(candidate.get(), request.trials, parameters[0].view(), &value, &call.context);
                    call.check(result.code, result.status);
                    return take(detail::make_number(detail::Number::unsigned_integer(value, execution), execution));
                }
                auto result = continuous(request.distribution, candidate.get(), parameters[0].view(), parameters[1].view(), &call.context);
                NumberNumericAccess::Decimal owned(result.value);
                call.check(result.code, result.status);
                return imported(owned.get(), precision, execution);
            }();
            take(execution.check());
            state_.reset(candidate.release());
            return output;
        } catch (const Failure &error) { return error; }
    });
}
Outcome<Expression> Generator::uniform_vector(std::size_t count, Expression lo, Expression hi,
    std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(precision, execution);
            take(execution.nodes(count));
            auto first = lower(std::move(lo), precision, execution), second = lower(std::move(hi), precision, execution);
            auto candidate = cloned(state_.get(), call);
            auto result = lmmc_numeric_rng_uniform_array_q(candidate.get(), first.view(), second.view(), count, &call.context);
            Array owned(result.array, lmmc_numeric_array_delete);
            call.check(result.code, result.status);
            std::vector<Expression> values;
            values.reserve(count);
            for (std::size_t i = 0; i < count; ++i)
                values.push_back(imported(lmmc_numeric_array_get(owned.get(), i), precision, execution));
            auto output = take(vector(std::move(values), context));
            take(execution.check());
            state_.reset(candidate.release());
            return output;
        } catch (const Failure &error) { return error; }
    });
}
Outcome<Expression> Generator::shuffled(Expression values, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto count = vector_size(values, execution);
            auto candidate = cloned(state_.get(), call);
            auto result = lmmc_numeric_rng_permutation_q(candidate.get(), count, &call.context);
            Array owned(result.array, lmmc_numeric_array_delete);
            call.check(result.code, result.status);
            std::vector<Expression> elements;
            elements.reserve(count);
            for (std::size_t i = 0; i < count; ++i) {
                take(execution.step());
                std::uint64_t index = 0;
                std::uint32_t status = 0;
                if (!lmmc_decimal_get_u64_q(&index, lmmc_numeric_array_get(owned.get(), i), &status) || index >= count)
                    throw Failure{ErrorCode::InternalInvariant, "invalid permutation index"};
                elements.push_back(take(values.child(static_cast<std::size_t>(index))));
            }
            auto output = take(vector(std::move(elements), context));
            take(execution.check());
            state_.reset(candidate.release());
            return output;
        } catch (const Failure &error) { return error; }
    });
}
Outcome<Expression> Generator::choice(Expression values, Context &context) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try {
            Execution execution(context);
            detail::NumericCall call(1, execution);
            const auto count = vector_size(values, execution);
            if (!count) throw Failure{ErrorCode::InvalidArgument, "choice requires a nonempty vector"};
            auto candidate = cloned(state_.get(), call);
            std::int64_t index = 0;
            const auto result = lmmc_numeric_rng_integer_q(candidate.get(), 0, static_cast<std::int64_t>(count - 1), &index, &call.context);
            call.check(result.code, result.status);
            auto output = take(values.child(static_cast<std::size_t>(index)));
            take(execution.check());
            state_.reset(candidate.release());
            return output;
        } catch (const Failure &error) { return error; }
    });
}
} // namespace lmcas::random
