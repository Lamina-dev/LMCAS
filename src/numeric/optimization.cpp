#include <lmcas/numeric_optimization.hpp>

#include "core/expression_internal.hpp"

#include <lmmc/numeric_optimize.h>
#include <type_traits>

namespace lmcas::optimization {
namespace {
using detail::Execution;
using detail::NumberNumericAccess;

template<class T>
T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}

void take(Outcome<void> result) {
    if (!result) throw result.error();
}

lmmc_numeric_optimize_method_t method(Method value) {
    switch (value) {
    case Method::Newton: return LMMC_NUMERIC_OPTIMIZE_NEWTON;
    case Method::Broyden: return LMMC_NUMERIC_OPTIMIZE_BROYDEN;
    case Method::LBFGS: return LMMC_NUMERIC_OPTIMIZE_LBFGS;
    case Method::LevenbergMarquardt: return LMMC_NUMERIC_OPTIMIZE_LEVENBERG_MARQUARDT;
    case Method::GradientDescent: return LMMC_NUMERIC_OPTIMIZE_GRADIENT_DESCENT;
    }
    throw Failure{ErrorCode::InvalidArgument, "unknown optimization method"};
}

Stop stop(lmmc_numeric_optimize_stop_t value) {
    switch (value) {
    case LMMC_NUMERIC_OPTIMIZE_CONVERGED: return Stop::Converged;
    case LMMC_NUMERIC_OPTIMIZE_ITERATION_LIMIT: return Stop::IterationLimit;
    case LMMC_NUMERIC_OPTIMIZE_LINE_SEARCH_FAILED: return Stop::LineSearchFailed;
    case LMMC_NUMERIC_OPTIMIZE_SINGULAR_JACOBIAN: return Stop::SingularJacobian;
    case LMMC_NUMERIC_OPTIMIZE_ROUNDOFF_LIMIT: return Stop::RoundoffLimit;
    case LMMC_NUMERIC_OPTIMIZE_STAGNATION: return Stop::Stagnation;
    case LMMC_NUMERIC_OPTIMIZE_NUMERICAL_FAILURE: return Stop::NumericalFailure;
    case LMMC_NUMERIC_OPTIMIZE_EXECUTION_FAILURE: break;
    }
    throw Failure{ErrorCode::InternalInvariant, "invalid optimization stop reason"};
}

Expression real(Expression value, std::int64_t precision, Execution &execution) {
    take(detail::measure(value, execution));
    if (!detail::number(value)) value = take(detail::round_result(std::move(value), precision, execution));
    const auto *scalar = take(detail::numeric_real(value, execution));
    if (!scalar || !detail::number(*scalar) || !detail::number(*scalar)->is_finite())
        throw Failure{ErrorCode::Domain, "optimization input must be a finite real numeric value"};
    return *scalar;
}

Expression imported(const lmmc_decimal_t *value, std::int64_t precision, Execution &execution) {
    return take(detail::make_number(NumberNumericAccess::import(value, precision, execution), execution));
}

struct Callbacks {
    const Problem &request;
    std::int64_t precision;
    Execution &execution;
    std::optional<Failure> failure;
    std::vector<Expression> initial_residual;

    static lmmc_numeric_code_t residual_size(const lmmc_decimal_t *const *state,
        std::size_t dimension, std::size_t *count, void *user,
        const lmmc_numeric_context_t *context) noexcept {
        const auto code = invoke<&Problem::function>(state, dimension, nullptr, 0, user, context);
        *count = static_cast<Callbacks *>(user)->initial_residual.size();
        return code;
    }

    template<auto member>
    static lmmc_numeric_code_t invoke(const lmmc_decimal_t *const *state,
        std::size_t dimension, lmmc_decimal_t *const *output, std::size_t count,
        void *user, const lmmc_numeric_context_t *) noexcept {
        auto &self = *static_cast<Callbacks *>(user);
        try {
            take(self.execution.check());
            if (dimension != self.request.initial_state.size())
                throw Failure{ErrorCode::InternalInvariant, "optimization callback dimension changed"};
            const auto &callback = self.request.*member;
            const auto evaluate = [&] {
                if constexpr (std::is_same_v<std::decay_t<decltype(callback)>, VectorCallback>) {
                    if constexpr (member == &Problem::function) {
                        if (!self.initial_residual.empty()) return std::move(self.initial_residual);
                    }
                }
                take(self.execution.nodes(dimension));
                std::vector<Expression> frame;
                frame.reserve(dimension);
                for (std::size_t i = 0; i < dimension; ++i)
                    frame.push_back(imported(state[i], self.precision, self.execution));
                return take(callback(frame, self.execution.context()));
            };
            auto values = evaluate();
            take(self.execution.check());
            take(self.execution.nodes(count));
            auto assign = [&](std::size_t i, Expression value) {
                value = real(std::move(value), self.precision, self.execution);
                take(NumberNumericAccess::assign(output[i], *detail::number(value), self.precision, self.execution));
            };
            if constexpr (std::is_same_v<std::decay_t<decltype(callback)>, ScalarCallback>) {
                if (count != 1) throw Failure{ErrorCode::InternalInvariant, "invalid scalar output size"};
                assign(0, std::move(values));
            } else {
                if (!output) {
                    if (values.empty())
                        throw Failure{ErrorCode::InvalidArgument, "empty least-squares residual", 0, 0,
                                      FailureReason::DimensionMismatch};
                    self.initial_residual = std::move(values);
                    return LMMC_NUMERIC_OK;
                }
                if (values.size() != count)
                    throw Failure{ErrorCode::InvalidArgument, "optimization callback output dimension mismatch",
                                  0, 0, FailureReason::DimensionMismatch};
                for (std::size_t i = 0; i < count; ++i) assign(i, std::move(values[i]));
            }
            return LMMC_NUMERIC_OK;
        } catch (const Failure &error) {
            self.failure = error;
        } catch (const std::bad_alloc &) {
            self.failure = Failure{ErrorCode::AllocationFailure, "optimization callback allocation failed"};
        } catch (const std::length_error &) {
            self.failure = Failure{ErrorCode::ResourceLimit, "optimization callback storage limit exceeded"};
        } catch (...) {
            self.failure = Failure{ErrorCode::InternalInvariant, "optimization callback threw an exception"};
        }
        return LMMC_NUMERIC_INTERRUPTED;
    }
};

} // namespace

Outcome<Solution> solve(const Problem &request, std::int64_t precision, Context &context) {
    return detail::guarded([&]() -> Outcome<Solution> {
        try {
            Execution execution(context);
            take(execution.check());
            detail::NumericCall call(precision, execution);
            const auto selected = method(request.method);
            const bool minimize = request.method == Method::LBFGS || request.method == Method::GradientDescent;
            const bool lm = request.method == Method::LevenbergMarquardt;
            const bool jacobian = request.method == Method::Newton || lm;
            const auto &controls = request.controls;
            const auto dimension = request.initial_state.size();
            if (!dimension || (minimize ? !request.objective || !request.gradient : !request.function))
                return Failure{ErrorCode::InvalidArgument, "optimization requires an initial state and callbacks"};
            const auto &lower_bounds = controls.lower_bounds;
            const auto &upper_bounds = controls.upper_bounds;
            if ((!lower_bounds.empty() && (!lm || lower_bounds.size() != dimension)) ||
                (!upper_bounds.empty() && (!lm || upper_bounds.size() != dimension)))
                return Failure{ErrorCode::InvalidArgument, "LM bounds must match the initial state", 0, 0,
                               FailureReason::DimensionMismatch};
            const auto limit = std::numeric_limits<std::size_t>::max();
            if (dimension > (limit - 3) / 3 || (!lm && !minimize && dimension > limit / dimension))
                return Failure{ErrorCode::ResourceLimit, "optimization dimensions exceed storage limits"};
            const auto inputs = dimension + 3 + lower_bounds.size() + upper_bounds.size();
            take(execution.nodes(inputs));
            std::vector<NumberNumericAccess::Decimal> owned;
            owned.reserve(inputs);
            auto lower = [&](const Expression &input) {
                auto value = real(input, precision, execution);
                owned.push_back(take(NumberNumericAccess::materialize(*detail::number(value), precision, execution)));
                return owned.back().get();
            };
            const auto lower_vector = [&](const std::vector<Expression> &values) {
                std::vector<const lmmc_decimal_t *> result;
                result.reserve(values.size());
                for (const auto &value : values) result.push_back(lower(value));
                return result;
            };
            const auto initial = lower_vector(request.initial_state);
            const auto lower_limits = lower_vector(lower_bounds);
            const auto upper_limits = lower_vector(upper_bounds);
            lmmc_numeric_optimize_request_t input{};
            input.method = selected;
            input.dimension = dimension;
            input.initial_state = initial.data();
            if (!lower_limits.empty()) input.lower_bounds = lower_limits.data();
            if (!upper_limits.empty()) input.upper_bounds = upper_limits.data();
            if (lm) input.residual_size = Callbacks::residual_size;
            input.options.absolute_tolerance = lower(controls.absolute_tolerance);
            input.options.relative_tolerance = lower(controls.relative_tolerance);
            input.options.maximum_iterations = controls.maximum_iterations;
            input.options.maximum_trials = controls.maximum_trials;
            input.options.lbfgs_memory = controls.lbfgs_memory;
            if (lm && controls.initial_damping)
                input.options.initial_damping = lower(*controls.initial_damping);
            Callbacks callbacks{request, precision, execution, std::nullopt, {}};
            input.function = minimize ? nullptr : Callbacks::invoke<&Problem::function>;
            input.jacobian = jacobian && request.jacobian ? Callbacks::invoke<&Problem::jacobian> : nullptr;
            input.objective = minimize ? Callbacks::invoke<&Problem::objective> : nullptr;
            input.gradient = minimize ? Callbacks::invoke<&Problem::gradient> : nullptr;
            input.user = &callbacks;
            const auto result = lmmc_numeric_optimize_q(&input, &call.context);
            std::unique_ptr<lmmc_numeric_optimize_solution_t, decltype(&lmmc_numeric_optimize_solution_delete)>
                storage(result.solution, lmmc_numeric_optimize_solution_delete);
            execution.status(result.status);
            if (callbacks.failure) {
                auto failure = *callbacks.failure;
                failure.numeric_status |= result.status;
                return failure;
            }
            if (result.code != LMMC_NUMERIC_NONCONVERGENCE) call.check(result.code, result.status);
            if (!storage || result.dimension != dimension)
                return Failure{ErrorCode::InternalInvariant, "invalid optimization solution"};
            take(execution.nodes(dimension + 3));
            std::vector<Expression> state;
            state.reserve(dimension);
            for (std::size_t i = 0; i < dimension; ++i)
                state.push_back(imported(lmmc_numeric_optimize_value(storage.get(), i), precision, execution));
            auto diagnostic = [&](const lmmc_decimal_t *value) -> std::optional<Expression> {
                if (!value) return std::nullopt;
                return imported(value, precision, execution);
            };
            return Solution{stop(result.stop), std::move(state),
                diagnostic(lmmc_numeric_optimize_residual(storage.get())),
                diagnostic(lmmc_numeric_optimize_gradient_norm(storage.get())),
                diagnostic(lmmc_numeric_optimize_objective(storage.get())),
                result.iterations, result.function_evaluations, result.jacobian_evaluations,
                result.objective_evaluations, result.gradient_evaluations, result.status,
                result.residual_count, result.step_rank, result.rejected_trials};
        } catch (const Failure &error) {
            return error;
        }
    });
}

namespace {
using detail::Number;
using detail::number;
using Row = std::vector<Expression>;

void coefficient(const Expression &value, Execution &execution) {
    const auto *scalar = number(value);
    if (!scalar || scalar->is_approximate() || !scalar->is_finite())
        throw Failure{ErrorCode::InvalidArgument, "linear optimization requires exact rationals"};
    take(scalar->check_exact(execution));
}

struct Simplex {
    Execution &execution;
    const std::size_t n;
    const Expression zero, one, minus;
    std::vector<Row> rows;
    Row objective;

    Simplex(Execution &execution, std::size_t dimension)
        : execution(execution), n(dimension), zero(take(integer(0, execution.context()))),
          one(take(integer(1, execution.context()))), minus(take(integer(-1, execution.context()))) {}

    Expression scalar(Outcome<Number> value) const {
        return take(detail::make_number(std::move(value), execution));
    }

    int compare(const Expression &a, const Expression &b) const {
        return take(number(a)->compare(*number(b), execution));
    }

    Expression neg(const Expression &a) const {
        return number(a)->is_zero() ? zero : scalar(number(a)->negate(execution));
    }

    Expression quotient(const Expression &a, const Expression &b) const {
        if (number(a)->is_zero() || number(b)->is_exact_one()) return a;
        return scalar(Number::divide(*number(a), *number(b), execution));
    }

    Expression sub(const Expression &a, const Expression &b) const {
        if (number(b)->is_zero()) return a;
        return scalar(Number::subtract(*number(a), *number(b), execution));
    }

    // Unrestricted x_j = y_j - t, with y,t nonnegative. The last two
    // columns are the phase-I artificial variable and the constant.
    void shift(Row &row) const {
        for (std::size_t j = 0; j < n; ++j) row[n] = sub(row[n], row[j]);
    }

    void constrain(Row row, bool integral) {
        if (integral) {
            // Make the normal primitive before rounding the right hand side.
            Expression scale = one;
            for (std::size_t j = 0; j < n; ++j) {
                if (number(row[j])->is_integer()) continue;
                auto parts = take(number(row[j])->rational_parts(execution));
                scale = scalar(Number::integer_lcm(*number(scale), parts[1], execution));
            }
            Expression divisor = zero;
            for (std::size_t j = 0; j < n; ++j) {
                if (number(row[j])->is_zero()) continue;
                if (!number(scale)->is_exact_one())
                    row[j] = scalar(Number::multiply(*number(row[j]), *number(scale), execution));
                if (!number(divisor)->is_exact_one())
                    divisor = scalar(Number::integer_gcd(*number(divisor), *number(row[j]), execution));
            }
            if (!number(scale)->is_exact_one())
                row.back() = scalar(Number::multiply(*number(row.back()), *number(scale), execution));
            if (!number(divisor)->is_zero() && !number(divisor)->is_exact_one())
                for (auto &entry : row) entry = quotient(entry, divisor);
            if (!number(row.back())->is_integer())
                row.back() = scalar(number(row.back())->integer_image(Function::Floor, execution));
        }
        shift(row);
        row[n + 1] = minus;
        rows.push_back(std::move(row));
    }

    struct Cut {
        std::size_t axis;
        Expression bound;
        bool lower;
    };

    void storage(std::size_t count) const {
        if (count > std::numeric_limits<std::size_t>::max() / (n + 3))
            throw Failure{ErrorCode::ResourceLimit, "simplex tableau size overflow"};
        take(execution.nodes(count * (n + 3)));
    }

    std::optional<LinearOptimum> relax(const std::vector<Cut> &cuts, bool keep_rows = true) {
        const auto m = rows.size() + cuts.size();
        storage(m + 2);
        std::vector<Row> d;
        if (!keep_rows) d = std::move(rows);
        d.reserve(m + 2);
        if (keep_rows) d.insert(d.end(), rows.begin(), rows.end());
        for (const auto &cut : cuts) {
            auto &row = d.emplace_back(n + 3, zero);
            row[cut.axis] = cut.lower ? minus : one;
            row[n] = cut.lower ? one : minus;
            row[n + 1] = minus;
            row.back() = cut.lower ? neg(cut.bound) : cut.bound;
        }
        d.push_back(objective);
        d.emplace_back(n + 3, zero)[n + 1] = one;
        const auto artificial = n + 1 + m;
        std::vector<std::size_t> basic(m), free(n + 2);
        for (std::size_t i = 0; i < m; ++i) basic[i] = n + 1 + i;
        for (std::size_t j = 0; j <= n; ++j) free[j] = j;
        free[n + 1] = artificial;

        // Each row denotes basic_i = rhs_i - sum(d_ij * free_j).
        auto pivot = [&](std::size_t r, std::size_t s) {
            auto &row = d[r];
            const auto p = row[s];
            row[s] = one;
            for (auto &entry : row) entry = quotient(entry, p);
            for (std::size_t i = 0; i < d.size(); ++i) {
                if (i == r || number(d[i][s])->is_zero()) continue;
                take(execution.step(row.size()));
                const auto factor = d[i][s];
                d[i][s] = zero;
                for (std::size_t j = 0; j < row.size(); ++j) {
                    if (number(row[j])->is_zero()) continue;
                    const auto product = take(Number::multiply(*number(factor), *number(row[j]), execution));
                    d[i][j] = scalar(Number::subtract(*number(d[i][j]), product, execution));
                }
            }
            std::swap(basic[r], free[s]);
        };
        auto optimize = [&](std::size_t cost) {
            for (;;) {
                take(execution.step(m + free.size()));
                // Bland's order applies to variable labels, not tableau positions.
                auto s = free.size();
                for (std::size_t j = 0; j < free.size(); ++j)
                    if (free[j] != artificial && !number(d[cost][j])->is_zero() && number(d[cost][j])->is_negative() &&
                        (s == free.size() || free[j] < free[s])) s = j;
                if (s == free.size()) return true;
                auto r = m;
                auto ratio = zero;
                for (std::size_t i = 0; i < m; ++i) {
                    if (number(d[i][s])->is_zero() || number(d[i][s])->is_negative()) continue;
                    auto next = quotient(d[i].back(), d[i][s]);
                    const int order = r == m ? -1 : compare(next, ratio);
                    if (order < 0 || (!order && basic[i] < basic[r])) {
                        r = i;
                        ratio = std::move(next);
                    }
                }
                if (r == m) return false;
                pivot(r, s);
            }
        };

        std::size_t start = m;
        for (std::size_t i = 0; i < m; ++i)
            if (!number(d[i].back())->is_zero() && number(d[i].back())->is_negative() &&
                (start == m || compare(d[i].back(), d[start].back()) < 0)) start = i;
        if (start != m) {
            pivot(start, n + 1);
            if (!optimize(m + 1) || !number(d.back().back())->is_zero()) return std::nullopt;
            for (std::size_t i = 0; i < m; ++i) {
                if (basic[i] != artificial) continue;
                for (std::size_t j = 0; j < free.size(); ++j) {
                    if (number(d[i][j])->is_zero()) continue;
                    pivot(i, j);
                    break;
                }
                break;
            }
        }
        d.pop_back();
        const bool finite = optimize(m);
        Row point(n, zero);
        auto offset = zero;
        for (std::size_t i = 0; i < m; ++i) {
            if (basic[i] < n) point[basic[i]] = d[i].back();
            if (basic[i] == n) offset = d[i].back();
        }
        for (auto &x : point) x = sub(x, offset);
        return LinearOptimum{finite ? d[m].back() : take(infinity(InfinitySign::Positive, execution.context())),
                             std::move(point)};
    }

    Expression lattice_bound() const {
        // In each orthant, Cramer's rule and Hadamard bound the vertices
        // and integral ray generators by H^min(m,n), H the largest augmented
        // row 1-norm. Subtract whole multiples of at most n rays from a
        // lattice witness without worsening a bounded objective.
        auto height = one;
        for (const auto &row : rows) {
            auto sum = number(row.back())->is_negative() ? neg(row.back()) : row.back();
            for (std::size_t j = 0; j < n; ++j) {
                if (number(row[j])->is_zero()) continue;
                auto value = number(row[j])->is_negative() ? neg(row[j]) : row[j];
                sum = scalar(Number::add(*number(sum), *number(value), execution));
            }
            if (compare(sum, height) > 0) height = std::move(sum);
        }
        auto exponent = take(Number::unsigned_integer(std::min(n, rows.size()), execution));
        auto determinant = take(Number::exact_integer_power(*number(height), exponent, execution));
        auto count = take(Number::unsigned_integer(n + 1, execution));
        return scalar(Number::multiply(determinant, count, execution));
    }

    std::optional<LinearOptimum> solve(bool integral) {
        std::vector<Cut> path;
        auto node = relax(path, integral);
        if (!integral || !node) return node;
        const bool unbounded = !number(node->value)->is_finite();
        std::optional<LinearOptimum> best;
        std::size_t root = 0;
        for (;;) {
            if (node && (!best || compare(node->value, best->value) > 0)) {
                std::size_t j = 0;
                while (j < n && number(node->point[j])->is_integer()) ++j;
                if (j == n) {
                    // A rational improving ray scales to an integral ray,
                    // but only an integer feasible point proves ILP unbounded.
                    if (unbounded) {
                        node->value = take(infinity(InfinitySign::Positive, execution.context()));
                        return node;
                    }
                    best = std::move(node);
                } else {
                    if (!root) {
                        const auto limit = lattice_bound(), lower = neg(limit);
                        storage(rows.size() + 2 * n + 2);
                        for (std::size_t k = 0; k < n; ++k) {
                            path.push_back({k, lower, true});
                            path.push_back({k, limit, false});
                        }
                        root = path.size();
                        if (unbounded) std::fill(objective.begin(), objective.end(), zero);
                    } else {
                        auto floor = scalar(number(node->point[j])->integer_image(Function::Floor, execution));
                        path.push_back({j, std::move(floor), false});
                    }
                    node = relax(path);
                    continue;
                }
            }
            while (path.size() > root && path.back().lower) path.pop_back();
            if (path.size() == root) return best;
            auto &cut = path.back();
            cut.lower = true;
            cut.bound = scalar(Number::add(*number(cut.bound), *number(one), execution));
            node = relax(path);
        }
    }
};
} // namespace

Outcome<std::optional<LinearOptimum>> maximize_linear(
    const std::vector<Expression> &c, const std::vector<Expression> &a,
    const std::vector<Expression> &b, NumberDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<LinearOptimum>> {
        try {
            Execution execution(context);
            take(execution.step());
            if (domain != NumberDomain::Reals && domain != NumberDomain::Integers)
                return Failure{ErrorCode::InvalidArgument, "expected real or integer optimization domain"};
            if (c.empty() || a.size() % c.size() || a.size() / c.size() != b.size())
                return Failure{ErrorCode::InvalidArgument, "incompatible linear optimization dimensions",
                               0, 0, FailureReason::DimensionMismatch};
            const bool integral = domain == NumberDomain::Integers;
            Simplex simplex(execution, c.size());
            simplex.storage(b.size() + 2);
            for (const auto &value : c) coefficient(value, execution);
            for (const auto &value : a) coefficient(value, execution);
            for (const auto &value : b) coefficient(value, execution);
            simplex.objective.assign(c.size() + 3, simplex.zero);
            for (std::size_t j = 0; j < c.size(); ++j) simplex.objective[j] = simplex.neg(c[j]);
            simplex.shift(simplex.objective);
            simplex.rows.reserve(b.size() + (integral ? 0 : 2));
            for (std::size_t i = 0; i < b.size(); ++i) {
                Row row(c.size() + 3, simplex.zero);
                std::copy_n(a.begin() + i * c.size(), c.size(), row.begin());
                row.back() = b[i];
                simplex.constrain(std::move(row), integral);
            }
            return simplex.solve(integral);
        } catch (const Failure &error) {
            return error;
        }
    });
}

Outcome<std::optional<LinearMaximum>> maximize_linear(
    const std::array<Expression, 2> &objective, const std::vector<HalfPlane> &constraints,
    NumberDomain domain, Context &context) {
    return detail::guarded([&]() -> Outcome<std::optional<LinearMaximum>> {
        try {
            Execution execution(context);
            take(execution.step());
            if (domain != NumberDomain::Reals && domain != NumberDomain::Integers)
                return Failure{ErrorCode::InvalidArgument, "expected real or integer optimization domain"};
            coefficient(objective[0], execution);
            coefficient(objective[1], execution);
            for (const auto &row : constraints) {
                coefficient(row.x, execution);
                coefficient(row.y, execution);
                coefficient(row.bound, execution);
            }
            using Point = std::array<Expression, 2>;
            const auto zero = take(integer(0, context));
            auto compare = [&](const Expression &a, const Expression &b) {
                return take(detail::number(a)->compare(*detail::number(b), execution));
            };
            auto dot = [&](const Expression &a, const Expression &b, const Point &p) {
                if (detail::number(p[0])->is_zero() || detail::number(a)->is_zero())
                    return take(multiply(b, p[1], context));
                if (detail::number(p[1])->is_zero() || detail::number(b)->is_zero())
                    return take(multiply(a, p[0], context));
                return take(add(take(multiply(a, p[0], context)), take(multiply(b, p[1], context)), context));
            };
            // Intersect p + t*d with every half-plane. A nonempty open-ended
            // slice certifies an unbounded region, even if the objective is flat.
            auto slice = [&](const Point &p, const Point &d) -> std::optional<Point> {
                std::optional<Expression> lower, upper;
                for (const auto &row : constraints) {
                    const auto slope = dot(row.x, row.y, d);
                    const auto value = dot(row.x, row.y, p);
                    const int sign = compare(slope, zero);
                    if (!sign) {
                        if (compare(value, row.bound) > 0) return std::nullopt;
                        continue;
                    }
                    auto cut = take(divide(take(subtract(row.bound, value, context)), slope, context));
                    auto &limit = sign > 0 ? upper : lower;
                    if (!limit || compare(cut, *limit) * sign < 0) limit = std::move(cut);
                    if (lower && upper && compare(*lower, *upper) > 0) return std::nullopt;
                }
                if (!lower || !upper)
                    throw Failure{ErrorCode::Domain, "linear optimization requires a bounded region"};
                return Point{std::move(*lower), std::move(*upper)};
            };

            std::optional<LinearMaximum> best;
            auto consider = [&](const Point &point) {
                auto value = dot(objective[0], objective[1], point);
                if (!best) best = LinearMaximum{std::move(value), {}};
                else {
                    const int order = compare(value, best->value);
                    if (order < 0) return;
                    if (order > 0) {
                        best->value = std::move(value);
                        best->points.clear();
                    } else if (domain == NumberDomain::Reals) {
                        for (const auto &other : best->points)
                            if (!compare(other[0], point[0]) && !compare(other[1], point[1])) return;
                    }
                }
                take(execution.terms(best->points.size() + 1));
                take(execution.nodes(3 + 2 * best->points.size()));
                best->points.push_back(point);
            };
            bool has_boundary = false;
            std::optional<Point> low, high;
            for (const auto &row : constraints) {
                const bool vertical = detail::number(row.y)->is_zero();
                if (vertical && detail::number(row.x)->is_zero()) {
                    if (compare(row.bound, zero) < 0) return std::optional<LinearMaximum>{};
                    continue;
                }
                has_boundary = true;
                const Point p = vertical ? Point{take(divide(row.bound, row.x, context)), zero}
                                         : Point{zero, take(divide(row.bound, row.y, context))};
                const Point d{row.y, take(negate(row.x, context))};
                auto segment = slice(p, d);
                if (!segment) continue;
                for (const auto &t : *segment) {
                    const Point vertex{take(add(p[0], take(multiply(t, d[0], context)), context)),
                                       take(add(p[1], take(multiply(t, d[1], context)), context))};
                    if (domain == NumberDomain::Reals) consider(vertex);
                    else if (!low) low = high = vertex;
                    else {
                        for (std::size_t i = 0; i < 2; ++i) {
                            if (compare(vertex[i], (*low)[i]) < 0) (*low)[i] = vertex[i];
                            if (compare(vertex[i], (*high)[i]) > 0) (*high)[i] = vertex[i];
                        }
                    }
                }
            }
            if (!has_boundary)
                return Failure{ErrorCode::Domain, "linear optimization requires a bounded region"};
            if (!low) return best;

            auto round = [&](const Expression &value, Function mode) {
                return take(detail::make_number(detail::number(value)->integer_image(mode, execution), execution));
            };
            const auto one = take(integer(1, context));
            if (!number(objective[0])->is_zero() || !number(objective[1])->is_zero()) {
                Row a, b;
                a.reserve(2 * constraints.size());
                b.reserve(constraints.size());
                for (const auto &row : constraints) {
                    a.push_back(row.x);
                    a.push_back(row.y);
                    b.push_back(row.bound);
                }
                const auto optimum = take(maximize_linear({objective[0], objective[1]}, a, b, domain, context));
                if (!optimum) return best;
                // All other maximizers are integral translates along the
                // primitive lattice direction perpendicular to the objective.
                Point origin{optimum->point[0], optimum->point[1]}, direction{zero, one};
                if (!number(objective[1])->is_zero()) {
                    auto slope = take(divide(objective[0], objective[1], context));
                    auto parts = take(number(slope)->rational_parts(execution));
                    direction[0] = take(detail::make_number(std::move(parts[1]), execution));
                    direction[1] = take(detail::make_number(parts[0].negate(execution), execution));
                }
                const auto interval = slice(origin, direction);
                auto t = round((*interval)[0], Function::Ceil);
                const auto last = round((*interval)[1], Function::Floor);
                for (;;) {
                    take(execution.step());
                    consider({take(add(origin[0], take(multiply(t, direction[0], context)), context)),
                              take(add(origin[1], take(multiply(t, direction[1], context)), context))});
                    if (!compare(t, last)) break;
                    t = take(add(t, one, context));
                }
                return best;
            }

            // Every feasible point maximizes a constant objective.
            for (std::size_t i = 0; i < 2; ++i) {
                (*low)[i] = round((*low)[i], Function::Ceil);
                (*high)[i] = round((*high)[i], Function::Floor);
                if (compare((*low)[i], (*high)[i]) > 0) return best;
            }
            const auto width = take(subtract((*high)[0], (*low)[0], context));
            const auto height = take(subtract((*high)[1], (*low)[1], context));
            const std::size_t axis = compare(width, height) <= 0 ? 0 : 1;
            const auto other = 1 - axis;
            Point p{zero, zero}, d{zero, zero};
            d[other] = one;
            p[axis] = (*low)[axis];
            for (;;) {
                take(execution.step());
                if (auto interval = slice(p, d)) {
                    auto first = round((*interval)[0], Function::Ceil);
                    auto last = round((*interval)[1], Function::Floor);
                    if (compare(first, last) <= 0) {
                        p[other] = first;
                        consider(p);
                        while (compare(p[other], last) < 0) {
                            p[other] = take(add(p[other], one, context));
                            consider(p);
                        }
                        p[other] = zero;
                    }
                }
                if (!compare(p[axis], (*high)[axis])) break;
                p[axis] = take(add(p[axis], one, context));
            }
            return best;
        } catch (const Failure &error) {
            return error;
        }
    });
}

} // namespace lmcas::optimization
