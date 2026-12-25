#include "root_isolation.hpp"
#include "polynomial_resultant.hpp"

#include <lmcas/factorization.hpp>

#include <algorithm>
#include <array>

namespace lmcas::algebra::root_detail {
namespace {
using polynomial_detail::PolynomialWork;
using polynomial_detail::take;
using RingPolynomial = std::vector<Polynomial>;
using Edge = std::pair<Polynomial, Polynomial>;

class ComplexIsolation {
public:
    explicit ComplexIsolation(Context &context)
        : variable_(take(symbol("_root_coordinate", context))),
          work_(variable_, CoefficientDomain::Rational, context),
          two_(take(integer(2, context))) {}

    std::vector<RootInterval> isolate(const Polynomial &input) {
        auto polynomial = work_.square_free(work_.explicit_coefficients(work_.copy(input)));
        if (polynomial.empty())
            throw Failure{ErrorCode::Domain, "zero polynomial has infinitely many roots"};
        if (polynomial.size() == 1) return {};
        const auto degree = polynomial.size() - 1;
        std::vector<RootInterval> result;
        work_.storage(degree);
        result.reserve(degree);
        // Factor once. Complete factors already carry irreducibility certificates;
        // an incomplete factorization's cofactor is still isolated in full.
        if (degree > 2) {
            auto factored = take(factor_polynomial(work_.output(polynomial), variable_, context()));
            if (factored) {
                work_.storage(work_.sum(factored->factorization.factors.size(), 1));
                std::vector<Polynomial> factors;
                for (const auto &factor : factored->factorization.factors) {
                    work_.step();
                    auto values = work_.input(factor.expression);
                    if (values.size() > 1) factors.push_back(std::move(values));
                }
                auto remaining = work_.input(factored->remaining_cofactor);
                if (remaining.size() > 1) factors.push_back(std::move(remaining));
                if (factors.size() > 1) {
                    std::size_t total_degree = 0;
                    for (const auto &factor : factors) {
                        work_.step();
                        total_degree = work_.sum(total_degree, factor.size() - 1);
                    }
                    if (total_degree != degree)
                        throw Failure{ErrorCode::InternalInvariant, "root factors changed polynomial degree"};
                    for (const auto &factor : factors) component(factor, result);
                } else component(polynomial, result);
            } else component(polynomial, result);
        } else component(polynomial, result);
        if (result.size() != degree)
            throw Failure{ErrorCode::InternalInvariant, "isolated root count differs from polynomial degree"};
        std::sort(result.begin(), result.end(), [&](const RootInterval &a, const RootInterval &b) {
            work_.step();
            const auto *real_a = std::get_if<RealRootInterval>(&a);
            const auto *real_b = std::get_if<RealRootInterval>(&b);
            if (real_a || real_b) {
                if (!real_a) return false;
                if (!real_b) return true;
                return compare_real_roots(*real_a, *real_b, context()) < 0;
            }
            const auto &left = std::get<ComplexRootInterval>(a);
            const auto &right = std::get<ComplexRootInterval>(b);
            const auto order = compare_real_roots(left.real, right.real, context());
            return order ? order < 0 : compare_real_roots(left.imaginary, right.imaginary, context()) < 0;
        });
        return result;
    }

private:
    struct Axis {
        RealRootInterval root;
        Expression lower;
        Expression upper;
    };

    Context &context() { return work_.context(); }
    bool equal(const Expression &a, const Expression &b) {
        return take(numeric_compare(a, b, context())) == 0;
    }
    void trim(RingPolynomial &values) {
        while (!values.empty() && values.back().empty()) {
            work_.step();
            values.pop_back();
        }
    }
    Polynomial projection(const Polynomial &polynomial, bool real_coordinate) {
        work_.storage(work_.product(polynomial.size(), 2));
        RingPolynomial real(polynomial.size()), imaginary(polynomial.size());
        for (std::size_t n = 0; n < polynomial.size(); ++n) {
            work_.step();
            if (work_.is_zero(polynomial[n])) continue;
            auto binomial = work_.one();
            for (std::size_t k = 0; k <= n; ++k) {
                work_.step();
                // Nonreal roots have y != 0, so eliminate using Re(P) and Im(P)/y.
                // This removes the real-root factor from both coordinate resultants.
                const bool imaginary_term = (k & 1U) != 0;
                auto &part = imaginary_term ? imaginary : real;
                const auto y_degree = k - (imaginary_term ? 1 : 0);
                const auto outer = real_coordinate ? y_degree : n - k;
                const auto inner = real_coordinate ? n - k : y_degree;
                if (part[outer].size() <= inner) {
                    work_.storage(work_.sum(inner, 1));
                    part[outer].resize(inner + 1, work_.zero());
                }
                auto coefficient = take(multiply(polynomial[n], binomial, context()));
                if (k % 4 >= 2) coefficient = take(negate(coefficient, context()));
                part[outer][inner] = std::move(coefficient);
                if (k < n)
                    binomial = take(divide(take(multiply(binomial,
                        take(numbers::from_unsigned(n - k, context())), context())),
                        take(numbers::from_unsigned(k + 1, context())), context()));
            }
        }
        for (auto &coefficient : real) work_.trim(coefficient);
        for (auto &coefficient : imaginary) work_.trim(coefficient);
        trim(real);
        trim(imaginary);
        auto result = polynomial_detail::ring_resultant(real, imaginary, work_);
        if (result.size() < 2)
            throw Failure{ErrorCode::InternalInvariant, "coordinate resultant has no roots"};
        return work_.square_free(std::move(result));
    }
    Edge edge_image(const Polynomial &polynomial, const Expression &real_start,
                    const Expression &imaginary_start, const Expression &real_delta,
                    const Expression &imaginary_delta) {
        work_.storage(4);
        Polynomial real_line{real_start, real_delta}, imaginary_line{imaginary_start, imaginary_delta};
        work_.trim(real_line);
        work_.trim(imaginary_line);
        Polynomial real, imaginary;
        for (std::size_t i = polynomial.size(); i-- > 0;) {
            work_.step();
            auto next_real = work_.combined(work_.convolution(real, real_line),
                work_.convolution(imaginary, imaginary_line), true);
            auto next_imaginary = work_.combined(work_.convolution(real, imaginary_line),
                work_.convolution(imaginary, real_line));
            if (next_real.empty()) next_real = work_.blank(1);
            next_real.front() = take(add(next_real.front(), polynomial[i], context()));
            work_.trim(next_real);
            real = std::move(next_real);
            imaginary = std::move(next_imaginary);
        }
        return {std::move(real), std::move(imaginary)};
    }
    bool clear(const Edge &edge) {
        const auto &real = edge.first;
        const auto &imaginary = edge.second;
        for (const auto &point : {work_.zero(), work_.one()}) {
            work_.step();
            if (work_.is_zero(work_.evaluated(real, point)) &&
                work_.is_zero(work_.evaluated(imaginary, point))) return false;
        }
        auto common = work_.gcd(work_.copy(real), work_.copy(imaginary), CoefficientDomain::Rational);
        return common.size() <= 1 || real_root_count(common, work_.zero(), work_.one(), context()) == 0;
    }
    std::optional<std::size_t> rectangle_count(const Polynomial &polynomial, const Axis &x, const Axis &y) {
        const auto width = take(subtract(x.upper, x.lower, context()));
        const auto height = take(subtract(y.upper, y.lower, context()));
        std::array<Edge, 4> edges{
            edge_image(polynomial, x.lower, y.lower, width, work_.zero()),
            edge_image(polynomial, x.upper, y.lower, work_.zero(), height),
            edge_image(polynomial, x.upper, y.upper, take(negate(width, context())), work_.zero()),
            edge_image(polynomial, x.lower, y.upper, work_.zero(), take(negate(height, context())))};
        for (const auto &edge : edges) if (!clear(edge)) return std::nullopt;
        // Each of four nonzero vertex images forbids at most one shear.
        for (std::int64_t candidate = 0; candidate < 5; ++candidate) {
            work_.step();
            const auto shear = take(integer(candidate, context()));
            std::array<Polynomial, 4> denominators;
            bool valid = true;
            for (std::size_t i = 0; i < edges.size(); ++i) {
                work_.step();
                auto scaled = work_.copy(edges[i].first);
                for (auto &coefficient : scaled) {
                    work_.step();
                    coefficient = take(multiply(coefficient, shear, context()));
                }
                work_.trim(scaled);
                denominators[i] = work_.combined(std::move(scaled), edges[i].second);
                if (work_.is_zero(work_.evaluated(denominators[i], work_.zero())) ||
                    work_.is_zero(work_.evaluated(denominators[i], work_.one()))) {
                    valid = false;
                    break;
                }
            }
            if (!valid) continue;
            std::size_t positive = 0, negative = 0;
            for (std::size_t i = 0; i < edges.size(); ++i) {
                work_.step();
                const auto chain = signed_remainders(std::move(denominators[i]), work_.copy(edges[i].first), context());
                positive = work_.sum(positive, sign_variations(chain, work_.zero(), context()));
                negative = work_.sum(negative, sign_variations(chain, work_.one(), context()));
            }
            if (positive < negative || (positive - negative) % 2 ||
                (positive - negative) / 2 > polynomial.size() - 1)
                throw Failure{ErrorCode::InternalInvariant, "invalid rectangle winding count"};
            return (positive - negative) / 2;
        }
        throw Failure{ErrorCode::InternalInvariant, "no admissible rectangle shear"};
    }
    Axis bounds(RealRootInterval root, Expression radius) {
        const auto &polynomial = defining_polynomial(root);
        for (;;) {
            work_.step();
            if (equal(root.lower, root.upper)) {
                auto lower = take(subtract(root.lower, radius, context()));
                auto upper = take(add(root.upper, radius, context()));
                if (!work_.is_zero(work_.evaluated(polynomial, lower)) &&
                    !work_.is_zero(work_.evaluated(polynomial, upper)) &&
                    real_root_count(polynomial, lower, upper, context()) == 1)
                    return {std::move(root), std::move(lower), std::move(upper)};
                radius = take(divide(radius, two_, context()));
            } else if (!work_.is_zero(work_.evaluated(polynomial, root.lower)) &&
                       !work_.is_zero(work_.evaluated(polynomial, root.upper))) {
                auto lower = root.lower, upper = root.upper;
                return {std::move(root), std::move(lower), std::move(upper)};
            } else refine_real_root(root, context());
        }
    }
    void narrow(Axis &axis) {
        const auto radius = take(divide(take(subtract(axis.upper, axis.lower, context())),
            take(integer(4, context())), context()));
        refine_real_root(axis.root, context());
        axis = bounds(std::move(axis.root), radius);
    }
    bool zero_coordinate(const RealRootInterval &root) {
        const auto &polynomial = defining_polynomial(root);
        if (!work_.is_zero(work_.evaluated(polynomial, work_.zero()))) return false;
        const auto lower = take(numeric_compare(root.lower, work_.zero(), context()));
        const auto upper = take(numeric_compare(root.upper, work_.zero(), context()));
        // Zero must be the isolated root, not a different root at an open endpoint.
        return (lower == 0 && upper == 0) || (lower < 0 && upper > 0);
    }
    void component(const Polynomial &polynomial, std::vector<RootInterval> &result) {
        const auto start = result.size();
        auto real = isolate_real_roots(polynomial, context());
        for (auto &root : real) {
            work_.step();
            result.emplace_back(std::move(root));
        }
        const auto degree = polynomial.size() - 1;
        if (real.size() == degree) return;
        auto real_projection = projection(polynomial, true);
        auto imaginary_projection = projection(polynomial, false);
        auto real_coordinates = isolate_real_roots(real_projection, context());
        auto imaginary_coordinates = isolate_real_roots(imaginary_projection, context());
        work_.storage(work_.sum(real_coordinates.size(), imaginary_coordinates.size()));
        std::vector<Axis> xs, ys;
        xs.reserve(real_coordinates.size());
        ys.reserve(imaginary_coordinates.size());
        for (auto &root : real_coordinates) xs.push_back(bounds(std::move(root), work_.one()));
        for (auto &root : imaginary_coordinates) {
            work_.step();
            if (!zero_coordinate(root)) ys.push_back(bounds(std::move(root), work_.one()));
        }
        for (auto &x : xs)
            for (auto &y : ys) {
                work_.step();
                auto count = rectangle_count(polynomial, x, y);
                while (!count) {
                    work_.step();
                    narrow(x);
                    narrow(y);
                    count = rectangle_count(polynomial, x, y);
                }
                if (*count > 1)
                    throw Failure{ErrorCode::InternalInvariant, "coordinate rectangle contains multiple roots"};
                if (*count) {
                    work_.storage(work_.sum(result.size(), 1));
                    result.emplace_back(ComplexRootInterval{x.root, y.root});
                }
            }
        if (result.size() - start != degree)
            throw Failure{ErrorCode::InternalInvariant, "coordinate projections missed polynomial roots"};
    }

    Expression variable_;
    PolynomialWork work_;
    Expression two_;
};
} // namespace

std::vector<RootInterval> isolate_roots(const Polynomial &polynomial, Context &context) {
    return ComplexIsolation(context).isolate(polynomial);
}

} // namespace lmcas::algebra::root_detail
