#include <lmcas/tensor.hpp>
#include <lmcas/semantics.hpp>
#include "core/expression_internal.hpp"

namespace lmcas::detail {
Outcome<std::size_t> tensor_size(const std::vector<std::size_t> &dimensions) noexcept {
    if (dimensions.empty()) return Failure{ErrorCode::InvalidArgument, "tensor requires at least one dimension"};
    std::size_t size = 1;
    bool empty = false;
    for (auto dimension : dimensions) {
        // Permutations can place every nonzero extent in the same stride.
        if (!dimension) { empty = true; continue; }
        if (dimension > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()) ||
            size > std::numeric_limits<std::size_t>::max() / dimension)
            return Failure{ErrorCode::InvalidArgument, "invalid tensor dimensions"};
        size *= dimension;
    }
    return empty ? 0 : size;
}
} // namespace lmcas::detail

namespace lmcas::tensor {
namespace {
using detail::Execution;
using detail::Kind;
struct Unresolved {};
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
void take(Outcome<void> result) { if (!result) throw result.error(); }

std::size_t count(const std::vector<std::size_t> &dimensions, Execution &execution) {
    take(execution.step(dimensions.size()));
    take(execution.terms(dimensions.size()));
    const auto size = take(detail::tensor_size(dimensions));
    take(execution.terms(size));
    if (size == std::numeric_limits<std::size_t>::max())
        throw Failure{ErrorCode::ResourceLimit, "tensor size overflow"};
    take(execution.nodes(size + 1));
    return size;
}
std::vector<std::size_t> strides(const std::vector<std::size_t> &dimensions) {
    std::vector<std::size_t> result(dimensions.size());
    std::size_t stride = 1;
    for (std::size_t i = dimensions.size(); i-- > 0;) {
        result[i] = stride;
        stride *= dimensions[i];
    }
    return result;
}
bool contiguous(const detail::ChildView &source) {
    if (!source.count) return true;
    std::size_t stride = 1;
    for (std::size_t i = source.strides.size(); i-- > 0;) {
        if ((*source.dimensions)[i] != 1 && source.strides[i] != stride) return false;
        stride *= (*source.dimensions)[i];
    }
    return true;
}
detail::ChildView layout(Expression value) {
    const auto &children = detail::compound(*detail::ExpressionAccess::get(value))->children;
    if (const auto *view = children.view()) return *view;
    auto dimensions = value.shape()->dimensions;
    return {std::move(value), dimensions, strides(*dimensions), 0, children.size()};
}
Expression view(detail::ChildView layout, Execution &execution, Kind kind = Kind::Tensor) {
    take(execution.step(layout.dimensions->size()));
    layout.index_axes.clear();
    if (!contiguous(layout)) {
        take(execution.step(layout.dimensions->size()));
        const auto active = std::count_if(layout.dimensions->begin(), layout.dimensions->end(),
            [](std::size_t dimension) { return dimension != 1; });
        layout.index_axes.reserve(static_cast<std::size_t>(active));
        take(execution.step(layout.dimensions->size()));
        for (std::size_t axis = 0; axis < layout.dimensions->size(); ++axis)
            if ((*layout.dimensions)[axis] != 1) layout.index_axes.push_back(axis);
    }
    auto dimensions = layout.dimensions;
    return take(detail::make_compound(kind,
        detail::Children(std::make_shared<const detail::ChildView>(std::move(layout))), 0, 0, 0, execution,
        kind == Kind::Tensor ? detail::CompoundMetadata(dimensions) : detail::CompoundMetadata(Function::Sin)));
}
const std::vector<std::size_t> &shape(Expression &value, Execution &execution) {
    take(execution.step());
    take(detail::measure(value, execution));
    if (value.kind() == Kind::Matrix) {
        const auto matrix = *value.shape();
        auto dimensions = std::make_shared<const std::vector<std::size_t>>(
            std::initializer_list<std::size_t>{matrix.rows, matrix.cols});
        const auto size = count(*dimensions, execution);
        value = view({std::move(value), std::move(dimensions), {matrix.cols, 1}, 0, size}, execution);
    }
    if (value.kind() != Kind::Tensor)
        throw Failure{ErrorCode::InvalidArgument, "operation requires an explicit tensor"};
    const auto &dimensions = *value.shape()->dimensions;
    take(execution.terms(dimensions.size()));
    return dimensions;
}
Expression output(std::vector<Expression> entries, std::vector<std::size_t> dimensions, Execution &execution) {
    if (count(dimensions, execution) != entries.size())
        throw Failure{ErrorCode::InvalidArgument, "tensor dimensions do not match elements"};
    return take(detail::make_compound(Kind::Tensor, std::move(entries), 0, 0, 0, execution,
        std::make_shared<const std::vector<std::size_t>>(std::move(dimensions))));
}
template<class F> Outcome<Expression> structural(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<Expression> {
        try { Execution execution(context); take(execution.step()); return call(execution); }
        catch (const Failure &failure) { return failure; }
    });
}
class Work {
public:
    explicit Work(Context &context) : execution(context) { take(execution.step()); }
    Expression exact(Expression entry) {
        take(detail::measure(entry, execution));
        const auto admitted = take(semantics::query(entry, semantics::Property::Real, execution.context())).verdict();
        if (admitted == semantics::Verdict::Disproven)
            throw Failure{ErrorCode::Domain, "tensor arithmetic requires finite real entries"};
        if (admitted == semantics::Verdict::Undetermined) throw Unresolved{};
        auto result = take(detail::exact_stored_entry(std::move(entry), precision, execution));
        if (!result) throw Unresolved{};
        return std::move(*result);
    }
    std::vector<Expression> entries(const Expression &value) {
        take(execution.terms(value.child_count()));
        std::vector<Expression> result;
        result.reserve(value.child_count());
        for (std::size_t i = 0; i < value.child_count(); ++i) result.push_back(exact(take(value.child(i))));
        return result;
    }
    Expression simplified(Expression result) {
        auto simplified = take(semantics::simplify(result, execution.context()));
        if (simplified.kind() == semantics::ResultKind::Value) return simplified.expression();
        return result;
    }
    Expression arithmetic(Kind kind, Expression a, Expression b) {
        if (kind == Kind::Divide) {
            const auto nonzero = take(semantics::query(b, semantics::Property::Nonzero, execution.context())).verdict();
            if (nonzero == semantics::Verdict::Disproven)
                throw Failure{ErrorCode::Domain, "tensor division by zero"};
            if (nonzero == semantics::Verdict::Undetermined) throw Unresolved{};
        }
        auto result = take(detail::binary(kind, std::move(a), std::move(b), execution));
        if (!detail::number(result)) result = simplified(std::move(result));
        return kind == Kind::Power ? exact(std::move(result)) : std::move(result);
    }
    Expression finish(Expression result) {
        return precision ? take(detail::round_result(std::move(result), precision, execution)) : std::move(result);
    }
    Expression finish(std::vector<Expression> entries, std::vector<std::size_t> dimensions) {
        for (auto &entry : entries) entry = finish(std::move(entry));
        return output(std::move(entries), std::move(dimensions), execution);
    }
    Execution execution;
    std::int64_t precision = 0;
};
template<class F> Outcome<std::optional<Expression>> arithmetic(Context &context, F &&call) {
    return detail::guarded([&]() -> Outcome<std::optional<Expression>> {
        try { Work work(context); return std::optional<Expression>{call(work)}; }
        catch (const Unresolved &) { return std::optional<Expression>{}; }
        catch (const Failure &failure) { return failure; }
    });
}
std::size_t offset(std::size_t index, const std::vector<std::size_t> &dimensions,
                   const std::vector<std::size_t> &strides) {
    std::size_t result = 0;
    for (std::size_t i = dimensions.size(); i-- > 0;) {
        result += (index % dimensions[i]) * strides[i];
        index /= dimensions[i];
    }
    return result;
}
Expression empty_reduction(Reduction operation, Work &work) {
    if (operation == Reduction::Minimum || operation == Reduction::Maximum)
        throw Failure{ErrorCode::Domain, "empty tensor has no extremum"};
    return take(integer(0, work.execution.context()));
}
template<class Index>
Expression reduce_fiber(const Expression &value, Reduction operation, std::size_t terms,
                        Index index, std::vector<Expression> &scratch, Work &work) {
    const auto entry = [&](std::size_t i) { return work.exact(take(value.child(index(i)))); };
    if (operation == Reduction::Norm) {
        scratch.clear();
        scratch.reserve(terms);
        for (std::size_t i = 0; i < terms; ++i) scratch.push_back(entry(i));
        auto square = take(detail::exact_product_sum(scratch.data(), 1, scratch.data(), 1, terms, work.execution));
        return work.simplified(take(apply(Function::Sqrt, std::move(square), work.execution.context())));
    }
    auto result = entry(0);
    for (std::size_t i = 1; i < terms; ++i) {
        take(work.execution.step());
        auto next = entry(i);
        if (operation == Reduction::Sum) {
            result = work.arithmetic(Kind::Add, std::move(result), std::move(next));
            continue;
        }
        auto order = numeric_compare(next, result, work.execution.context());
        if (!order) {
            if (order.error().code == ErrorCode::InvalidArgument) throw Unresolved{};
            throw order.error();
        }
        if (operation == Reduction::Minimum ? order.value() < 0 : order.value() > 0)
            result = std::move(next);
    }
    return result;
}
Expression reduce_all(Expression value, Reduction operation, Work &work) {
    shape(value, work.execution);
    take(work.execution.terms(value.child_count()));
    if (!value.child_count()) return empty_reduction(operation, work);
    std::vector<Expression> scratch;
    return work.finish(reduce_fiber(value, operation, value.child_count(),
        [](std::size_t i) { return i; }, scratch, work));
}
Expression reduce_axes(Expression value, Reduction operation, const std::size_t *axes,
                       std::size_t n, bool keepdims, Work &work) {
    if (operation < Reduction::Sum || operation > Reduction::Norm)
        throw Failure{ErrorCode::InvalidArgument, "invalid tensor reduction"};
    if (!n && value && value.kind() == Kind::Matrix) {
        take(detail::measure(value, work.execution));
        return value;
    }
    const auto &input = shape(value, work.execution);
    if (!n) return value;
    take(work.execution.step(n));
    std::vector<bool> reduced(input.size(), false);
    for (std::size_t i = 0; i < n; ++i) {
        if (axes[i] >= input.size()) throw Failure{ErrorCode::InvalidArgument, "tensor reduction axis out of range"};
        if (reduced[axes[i]]) throw Failure{ErrorCode::InvalidArgument, "duplicate tensor reduction axis"};
        reduced[axes[i]] = true;
    }
    if (n == input.size()) {
        auto result = reduce_all(std::move(value), operation, work);
        if (!keepdims) return result;
        return output({std::move(result)}, std::vector<std::size_t>(n, 1), work.execution);
    }
    take(work.execution.terms(value.child_count()));
    take(work.execution.step(input.size()));
    const auto steps = strides(input);
    std::vector<std::size_t> dimensions, outer, fiber, inner;
    dimensions.reserve(keepdims ? input.size() : input.size() - n);
    outer.reserve(dimensions.capacity());
    fiber.reserve(n);
    inner.reserve(n);
    for (std::size_t i = 0; i < input.size(); ++i) {
        if (reduced[i]) {
            fiber.push_back(input[i]);
            inner.push_back(steps[i]);
            if (!keepdims) continue;
        }
        dimensions.push_back(reduced[i] ? 1 : input[i]);
        outer.push_back(steps[i]);
    }
    const auto size = count(dimensions, work.execution);
    const auto terms = size ? value.child_count() / size : 0;
    std::vector<Expression> entries, scratch;
    if (size && !terms) {
        take(work.execution.step(size));
        entries.assign(size, empty_reduction(operation, work));
    } else entries.reserve(size);
    for (std::size_t i = 0; i < size && terms; ++i) {
        take(work.execution.step(dimensions.size() + 1));
        const auto start = offset(i, dimensions, outer);
        entries.push_back(reduce_fiber(value, operation, terms, [&](std::size_t j) {
            if (n == 1) return start + j * inner[0];
            take(work.execution.step(n));
            return start + offset(j, fiber, inner);
        }, scratch, work));
    }
    if (!keepdims && dimensions.size() == 2) {
        for (auto &entry : entries) entry = work.finish(std::move(entry));
        return take(matrix(dimensions[0], dimensions[1], std::move(entries), work.execution.context()));
    }
    return work.finish(std::move(entries), std::move(dimensions));
}
} // namespace

Outcome<Expression> from_flat(std::vector<Expression> entries, std::vector<std::size_t> dimensions, Context &context) {
    return structural(context, [&](Execution &execution) { return output(std::move(entries), std::move(dimensions), execution); });
}
Outcome<Expression> from_flat(Expression entries, std::vector<std::size_t> dimensions, Context &context) {
    return structural(context, [&](Execution &execution) {
        take(detail::measure(entries, execution));
        if (entries.kind() != Kind::Vector || count(dimensions, execution) != entries.child_count())
            throw Failure{ErrorCode::InvalidArgument, "tensor requires a flat vector matching its dimensions"};
        const auto *source = detail::compound(*detail::ExpressionAccess::get(entries))->children.view();
        if (source) {
            take(execution.step(source->dimensions->size()));
            if (!contiguous(*source)) {
                take(execution.step(entries.child_count()));
                const auto &children = detail::compound(*detail::ExpressionAccess::get(entries))->children;
                return output(std::vector<Expression>(children.begin(), children.end()), std::move(dimensions), execution);
            }
            auto owned = std::make_shared<const std::vector<std::size_t>>(std::move(dimensions));
            auto steps = strides(*owned);
            return view({source->owner, std::move(owned), std::move(steps), source->offset, source->count}, execution);
        }
        auto owned = std::make_shared<const std::vector<std::size_t>>(std::move(dimensions));
        auto steps = strides(*owned);
        const auto size = entries.child_count();
        return view({std::move(entries), std::move(owned), std::move(steps), 0, size}, execution);
    });
}
Outcome<Expression> elements(Expression value, Context &context) {
    return structural(context, [&](Execution &execution) {
        shape(value, execution);
        return view(layout(std::move(value)), execution, Kind::Vector);
    });
}
Outcome<Expression> element_at(Expression value, const std::vector<std::size_t> &indices, Context &context) {
    return structural(context, [&](Execution &execution) {
        const auto &dimensions = shape(value, execution);
        if (indices.size() != dimensions.size()) throw Failure{ErrorCode::InvalidArgument, "tensor index rank mismatch"};
        take(execution.step(indices.size()));
        std::size_t index = 0;
        for (std::size_t i = 0; i < indices.size(); ++i) {
            if (indices[i] >= dimensions[i]) throw Failure{ErrorCode::InvalidArgument, "tensor index out of range"};
            index = index * dimensions[i] + indices[i];
        }
        return take(value.child(index));
    });
}
Outcome<Expression> reshape(Expression value, std::vector<std::size_t> dimensions, Context &context) {
    return structural(context, [&](Execution &execution) {
        shape(value, execution);
        if (count(dimensions, execution) != value.child_count())
            throw Failure{ErrorCode::InvalidArgument, "tensor reshape size mismatch"};
        auto source = layout(std::move(value));
        take(execution.step(source.strides.size()));
        if (!contiguous(source))
            throw Failure{ErrorCode::InvalidArgument, "tensor reshape requires contiguous storage"};
        source.strides = strides(dimensions);
        source.dimensions = std::make_shared<const std::vector<std::size_t>>(std::move(dimensions));
        return view(std::move(source), execution);
    });
}
Outcome<Expression> permute(Expression value, const std::vector<std::size_t> &axes, Context &context) {
    return structural(context, [&](Execution &execution) {
        const auto &dimensions = shape(value, execution);
        if (axes.size() != dimensions.size()) throw Failure{ErrorCode::InvalidArgument, "tensor permutation rank mismatch"};
        take(execution.step(axes.size()));
        std::vector<bool> seen(axes.size(), false);
        std::vector<std::size_t> result(axes.size()), steps(axes.size());
        auto source = layout(std::move(value));
        for (std::size_t i = 0; i < axes.size(); ++i) {
            if (axes[i] >= axes.size() || seen[axes[i]]) throw Failure{ErrorCode::InvalidArgument, "invalid tensor permutation"};
            seen[axes[i]] = true;
            result[i] = (*source.dimensions)[axes[i]];
            steps[i] = source.strides[axes[i]];
        }
        take(execution.terms(source.count));
        std::vector<Expression> entries;
        entries.reserve(source.count);
        for (std::size_t i = 0; i < source.count; ++i) {
            take(execution.step(result.size() + 1));
            entries.push_back(take(source.owner.child(source.offset + offset(i, result, steps))));
        }
        return output(std::move(entries), std::move(result), execution);
    });
}
Outcome<Expression> slice(Expression value, const std::vector<std::size_t> &begin,
                          const std::vector<std::size_t> &end, Context &context) {
    return structural(context, [&](Execution &execution) {
        const auto &dimensions = shape(value, execution);
        if (begin.size() != dimensions.size() || end.size() != dimensions.size())
            throw Failure{ErrorCode::InvalidArgument, "tensor slice rank mismatch"};
        take(execution.step(begin.size()));
        auto source = layout(std::move(value));
        std::vector<std::size_t> result(begin.size());
        for (std::size_t i = 0; i < begin.size(); ++i) {
            if (begin[i] > end[i] || end[i] > (*source.dimensions)[i])
                throw Failure{ErrorCode::InvalidArgument, "invalid tensor slice range"};
            source.offset += begin[i] * source.strides[i];
            result[i] = end[i] - begin[i];
        }
        source.count = count(result, execution);
        source.dimensions = std::make_shared<const std::vector<std::size_t>>(std::move(result));
        return view(std::move(source), execution);
    });
}

Outcome<std::optional<Expression>> contract(Expression left, Expression right,
    const std::vector<std::size_t> &left_axes, const std::vector<std::size_t> &right_axes, Context &context) {
    return arithmetic(context, [&](Work &work) {
        const auto &a = shape(left, work.execution), &b = shape(right, work.execution);
        if (left_axes.size() != right_axes.size() || left_axes.size() > a.size() || right_axes.size() > b.size())
            throw Failure{ErrorCode::InvalidArgument, "tensor contraction axis count mismatch"};
        auto as = strides(a), bs = strides(b);
        std::vector<bool> used_a(a.size(), false), used_b(b.size(), false);
        std::vector<std::size_t> contracted, ca, cb, dimensions, fa, fb;
        take(work.execution.step(a.size() + b.size()));
        for (std::size_t i = 0; i < left_axes.size(); ++i) {
            const auto x = left_axes[i], y = right_axes[i];
            if (x >= a.size() || y >= b.size() || used_a[x] || used_b[y] || a[x] != b[y])
                throw Failure{ErrorCode::InvalidArgument, "invalid tensor contraction axes"};
            used_a[x] = used_b[y] = true;
            contracted.push_back(a[x]); ca.push_back(as[x]); cb.push_back(bs[y]);
        }
        for (std::size_t i = 0; i < a.size(); ++i) if (!used_a[i]) {
            dimensions.push_back(a[i]); fa.push_back(as[i]); fb.push_back(0);
        }
        for (std::size_t i = 0; i < b.size(); ++i) if (!used_b[i]) {
            dimensions.push_back(b[i]); fa.push_back(0); fb.push_back(bs[i]);
        }
        if (dimensions.empty()) { dimensions.push_back(1); fa.push_back(0); fb.push_back(0); }
        const auto size = count(dimensions, work.execution);
        const auto terms = contracted.empty() ? 1 : count(contracted, work.execution);
        if (!size) return output({}, std::move(dimensions), work.execution);
        if (!terms) return output(std::vector<Expression>(size, take(integer(0, context))),
            std::move(dimensions), work.execution);
        auto av = work.entries(left), bv = work.entries(right);
        std::vector<Expression> output, x, y;
        output.reserve(size);
        if (contracted.size() > 1) { x.reserve(terms); y.reserve(terms); }
        for (std::size_t i = 0; i < size; ++i) {
            take(work.execution.step());
            const auto ai = offset(i, dimensions, fa), bi = offset(i, dimensions, fb);
            if (contracted.size() <= 1) {
                output.push_back(take(detail::exact_product_sum(av.data() + ai, ca.empty() ? 0 : ca[0],
                    bv.data() + bi, cb.empty() ? 0 : cb[0], terms, work.execution)));
                continue;
            }
            x.clear(); y.clear();
            for (std::size_t j = 0; j < terms; ++j) {
                take(work.execution.step(contracted.size() + 1));
                x.push_back(av[ai + offset(j, contracted, ca)]);
                y.push_back(bv[bi + offset(j, contracted, cb)]);
            }
            output.push_back(take(detail::exact_product_sum(x.data(), 1, y.data(), 1, terms, work.execution)));
        }
        return work.finish(std::move(output), std::move(dimensions));
    });
}
Outcome<std::optional<Expression>> mode_product(Expression value, Expression matrix, std::size_t axis, Context &context) {
    return arithmetic(context, [&](Work &work) {
        auto dimensions = shape(value, work.execution);
        take(detail::measure(matrix, work.execution));
        if (axis >= dimensions.size() || matrix.kind() != Kind::Matrix || matrix.shape()->cols != dimensions[axis])
            throw Failure{ErrorCode::InvalidArgument, "incompatible tensor mode product"};
        const auto terms = dimensions[axis];
        auto input_strides = strides(dimensions);
        dimensions[axis] = matrix.shape()->rows;
        const auto size = count(dimensions, work.execution);
        if (!size) return output({}, std::move(dimensions), work.execution);
        if (!terms) return output(std::vector<Expression>(size, take(integer(0, context))),
            std::move(dimensions), work.execution);
        auto values = work.entries(value), coefficients = work.entries(matrix);
        const auto mode_stride = input_strides[axis];
        input_strides[axis] = 0;
        const auto result_strides = strides(dimensions);
        std::vector<Expression> output;
        output.reserve(size);
        for (std::size_t i = 0; i < size; ++i) {
            take(work.execution.step(dimensions.size() + 1));
            const auto base = offset(i, dimensions, input_strides);
            const auto row = (i / result_strides[axis]) % dimensions[axis];
            output.push_back(take(detail::exact_product_sum(values.data() + base, mode_stride,
                coefficients.data() + row * terms, 1, terms, work.execution)));
        }
        return work.finish(std::move(output), std::move(dimensions));
    });
}
Outcome<std::optional<Expression>> elementwise(Expression left, Expression right, Elementwise operation, Context &context) {
    return arithmetic(context, [&](Work &work) {
        Kind kind;
        switch (operation) {
        case Elementwise::Add: kind = Kind::Add; break;
        case Elementwise::Subtract: kind = Kind::Subtract; break;
        case Elementwise::Multiply: kind = Kind::Multiply; break;
        case Elementwise::Divide: kind = Kind::Divide; break;
        case Elementwise::Power: kind = Kind::Power; break;
        default: throw Failure{ErrorCode::InvalidArgument, "invalid tensor elementwise operation"};
        }
        if (left && right && (left.shape() == Shape{} || right.shape() == Shape{})) {
            const bool scalar_left = left.shape() == Shape{};
            auto &array = scalar_left ? right : left;
            auto scalar = work.exact(scalar_left ? std::move(left) : std::move(right));
            if (array.shape() == Shape{})
                return work.finish(work.arithmetic(kind, std::move(scalar), work.exact(std::move(array))));
            auto dimensions = shape(array, work.execution);
            auto entries = work.entries(array);
            for (auto &entry : entries)
                entry = scalar_left ? work.arithmetic(kind, scalar, std::move(entry)) :
                                      work.arithmetic(kind, std::move(entry), scalar);
            return work.finish(std::move(entries), std::move(dimensions));
        }
        const auto &a = shape(left, work.execution), &b = shape(right, work.execution);
        if (a == b) {
            auto x = work.entries(left), y = work.entries(right);
            for (std::size_t i = 0; i < x.size(); ++i)
                x[i] = work.arithmetic(kind, std::move(x[i]), std::move(y[i]));
            return work.finish(std::move(x), a);
        }
        const auto rank = std::max(a.size(), b.size());
        take(work.execution.step(rank));
        std::vector<std::size_t> dimensions(rank), as(rank), bs(rank);
        std::size_t sa = 1, sb = 1;
        for (std::size_t k = 0; k < rank; ++k) {
            const auto i = rank - 1 - k;
            const auto x = k < a.size() ? a[a.size() - 1 - k] : 1;
            const auto y = k < b.size() ? b[b.size() - 1 - k] : 1;
            if (x != y && x != 1 && y != 1)
                throw Failure{ErrorCode::InvalidArgument, "tensor elementwise shape mismatch"};
            dimensions[i] = x == 1 ? y : x;
            if (x != 1) as[i] = sa;
            if (y != 1) bs[i] = sb;
            sa *= x;
            sb *= y;
        }
        const auto size = count(dimensions, work.execution);
        if (!size) return output({}, std::move(dimensions), work.execution);
        auto x = work.entries(left), y = work.entries(right);
        std::vector<Expression> entries;
        entries.reserve(size);
        for (std::size_t i = 0; i < size; ++i) {
            take(work.execution.step(rank + 1));
            entries.push_back(work.arithmetic(kind, x[offset(i, dimensions, as)], y[offset(i, dimensions, bs)]));
        }
        return work.finish(std::move(entries), std::move(dimensions));
    });
}
Outcome<std::optional<Expression>> scale(Expression value, Expression factor, Context &context) {
    return arithmetic(context, [&](Work &work) {
        auto dimensions = shape(value, work.execution);
        auto values = work.entries(value);
        factor = work.exact(std::move(factor));
        for (auto &entry : values) entry = work.arithmetic(Kind::Multiply, std::move(entry), factor);
        return work.finish(std::move(values), std::move(dimensions));
    });
}
Outcome<std::optional<Expression>> norm(Expression value, Context &context) {
    return arithmetic(context, [&](Work &work) { return reduce_all(std::move(value), Reduction::Norm, work); });
}
Outcome<std::optional<Expression>> sum(Expression value, Context &context) {
    return arithmetic(context, [&](Work &work) { return reduce_all(std::move(value), Reduction::Sum, work); });
}
Outcome<std::optional<Expression>> minimum(Expression value, Context &context) {
    return arithmetic(context, [&](Work &work) { return reduce_all(std::move(value), Reduction::Minimum, work); });
}
Outcome<std::optional<Expression>> maximum(Expression value, Context &context) {
    return arithmetic(context, [&](Work &work) { return reduce_all(std::move(value), Reduction::Maximum, work); });
}
Outcome<std::optional<Expression>> reduce(Expression value, Reduction operation,
    const std::vector<std::size_t> &axes, bool keepdims, Context &context) {
    return arithmetic(context, [&](Work &work) {
        return reduce_axes(std::move(value), operation, axes.data(), axes.size(), keepdims, work);
    });
}
Outcome<std::optional<Expression>> sum_axis(Expression value, std::size_t axis, Context &context) {
    return arithmetic(context, [&](Work &work) {
        return reduce_axes(std::move(value), Reduction::Sum, &axis, 1, false, work);
    });
}
Outcome<std::optional<Expression>> sum_axis(Expression value, const std::vector<std::size_t> &axes,
    bool keepdims, Context &context) {
    return reduce(std::move(value), Reduction::Sum, axes, keepdims, context);
}
} // namespace lmcas::tensor
