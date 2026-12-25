#include <lmcas/complex_analysis.hpp>
#include <lmcas/multivariate.hpp>
#include <lmcas/series.hpp>

#include "algebra/algebraic_root.hpp"
#include "equations/parametric_roots.hpp"
#include "internal.hpp"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <map>
#include <numeric>

namespace lmcas::analysis {
namespace {
using namespace series_detail;
using algebra::CoefficientDomain;
using algebra::polynomial_detail::PolynomialWork;
using Degree = std::int64_t;
// Each row is the polynomial in the dependent variable multiplying t^i.
using Rows = std::map<Degree, Coefficients>;
struct Vertex { Degree i, j; };

Degree degree(std::size_t n) {
    if (n > static_cast<std::size_t>(std::numeric_limits<Degree>::max()))
        throw Failure{ErrorCode::ResourceLimit, "Puiseux exponent overflow"};
    return static_cast<Degree>(n);
}

Degree product(Degree a, Degree b) {
    if (a && std::abs(b) > std::numeric_limits<Degree>::max() / std::abs(a))
        throw Failure{ErrorCode::ResourceLimit, "Puiseux exponent overflow"};
    return a * b;
}

Degree sum(Degree a, Degree b) {
    constexpr auto max = std::numeric_limits<Degree>::max();
    if ((b > 0 && a > max - b) || (b < 0 && a < -max - b))
        throw Failure{ErrorCode::ResourceLimit, "Puiseux exponent overflow"};
    return a + b;
}

class PlaneCurve : public Work {
public:
    using Work::Work;

    void point(const Expression &x, const Expression &y, const Expression &coordinate) {
        input(coordinate);
        if (depends(coordinate, x) || depends(coordinate, y))
            throw Failure{ErrorCode::InvalidArgument, "curve center must be independent of the coordinates"};
        if (auto number = coordinate.number_properties(); number && !number->finite)
            throw Failure{ErrorCode::InvalidArgument, "curve center must be finite"};
        PolynomialWork(x, CoefficientDomain::Symbolic, context()).exact_tree(coordinate);
        require(coordinate, Property::Finite);
    }

    Rows polynomial(Expression equation, const Expression &x, const Expression &y,
                    const Expression &x0, const Expression &y0) {
        if (equation && equation.relation_op() == RelationOp::Equal)
            equation = take(subtract(take(equation.child(0)), take(equation.child(1)), context()));
        input(equation);
        PolynomialWork outer(y, CoefficientDomain::Symbolic, context());
        PolynomialWork inner(x, CoefficientDomain::Symbolic, context());
        if (!is_zero(y0))
            equation = take(substitute(equation, take(rule(y, take(add(y, y0, context())), context())), context()));
        const auto columns = outer.input(equation);
        premises(outer.premises());
        std::optional<Rule> shift;
        if (!is_zero(x0)) shift = take(rule(x, take(add(x, x0, context())), context()));
        Rows rows;
        for (std::size_t j = 0; j < columns.size(); ++j) {
            step();
            if (is_zero(columns[j])) continue;
            const auto column = inner.input(shift ? take(substitute(columns[j], *shift, context())) : columns[j]);
            for (std::size_t i = 0; i < column.size(); ++i)
                if (!is_zero(column[i])) put(rows, degree(i), j, column[i]);
        }
        premises(inner.premises());
        return rows;
    }

    void premises(const std::vector<Condition> &values) {
        for (const auto &condition : values)
            require(condition.subject, condition.property, condition.truth);
    }
    void put(Rows &rows, Degree i, std::size_t j, const Expression &value) {
        auto &row = rows[i];
        if (row.size() <= j) {
            storage(j + 1 - row.size());
            row.resize(j + 1, zero);
        }
        row[j] = value;
    }
};

class Puiseux : public PlaneCurve {
public:
    Puiseux(Expression dependent, Expression distance, std::size_t order, Context &context)
        : PlaneCurve(context), dependent_(std::move(dependent)), distance_(std::move(distance)), order_(degree(order)) {}

    std::vector<SeriesExpansion> expand(const Expression &equation, const Expression &x, const Expression &center) {
        point(x, dependent_, center);
        auto rows = polynomial(equation, x, dependent_, center, zero);
        if (rows.empty()) throw Unsupported{};
        std::size_t count = 0;
        for (const auto &entry : rows) count = std::max(count, entry.second.size() - 1);
        if (!count) {
            for (const auto &[i, row] : rows)
                if (query(row.front(), Property::Nonzero) == Verdict::Proven && conditions.empty()) return {};
            throw Unsupported{};
        }
        storage(count);
        branches_.reserve(count);
        split(rows, count, zero, 0, 1);
        return std::move(branches_);
    }

private:
    Expression scale(Degree numerator, Degree denominator) {
        if (!numerator) return one;
        if (numerator == denominator) return distance_;
        auto exponent = take(rational(take(integer(numerator, context())), take(integer(denominator, context())), context()));
        return take(power(distance_, std::move(exponent), context()));
    }
    void emit(const Expression &prefix, Degree tail, Degree denominator, std::size_t count) {
        auto remainder = scale(tail, denominator);
        for (std::size_t k = 0; k < count; ++k) {
            output(prefix);
            output(remainder);
            finish();
            branches_.push_back({prefix, remainder, conditions});
        }
    }

    // Lower hull in (degree in y, valuation in t). After a root of
    // multiplicity m only j <= m can lie on the next negative-slope edges.
    std::vector<Vertex> polygon(const Rows &rows, std::size_t m) {
        storage(m + 1);
        std::vector<Degree> valuations(m + 1, -1);
        for (const auto &[i, row] : rows) {
            for (std::size_t j = 0; j < row.size() && j <= m; ++j) {
                step();
                if (valuations[j] < 0 && !is_zero(row[j])) valuations[j] = i;
            }
        }
        std::vector<Vertex> hull;
        for (std::size_t j = 0; j <= m; ++j) {
            if (valuations[j] < 0) continue;
            const Vertex c{valuations[j], degree(j)};
            while (hull.size() >= 2) {
                const auto a = hull[hull.size() - 2], b = hull.back();
                if (product(b.i - a.i, c.j - b.j) < product(c.i - b.i, b.j - a.j)) break;
                hull.pop_back();
            }
            hull.push_back(c);
        }
        if (hull.empty() || hull.back().j != degree(m)) throw Unsupported{};
        // A vanishing constant can move a sheet through zero. Translation
        // still works there unless the lift also scales by that root.
        for (const auto &vertex : hull)
            if (vertex.j) require(rows.at(vertex.i)[vertex.j], Property::Nonzero);
        return hull;
    }

    // A square-free specialization certifies generic separability. The
    // derivative at each sheet still guards the requested specialization.
    bool separable(const Expression &value, const std::vector<Expression> &parameters, std::size_t size) {
        std::vector<Rule> sample;
        for (const auto &parameter : parameters)
            if (!same(parameter, dependent_)) sample.push_back(take(rule(parameter, one, context())));
        if (sample.empty()) return false;
        const auto instance = take(substitute(value, sample, context()));
        auto image = algebra::coefficients(instance, dependent_, CoefficientDomain::Rational, context());
        if (!image && image.error().code == ErrorCode::Domain) return false;
        auto specialized = take(std::move(image));
        if (!specialized || specialized->coefficients.size() != size) return false;
        PolynomialWork exact(dependent_, CoefficientDomain::Rational, context());
        auto derivative = exact.differentiated(specialized->coefficients);
        return exact.gcd(std::move(specialized->coefficients), std::move(derivative),
                         CoefficientDomain::Rational).size() == 1;
    }

    void sheets(const Coefficients &monic, std::size_t multiplicity,
                std::vector<solve::PolynomialRoot> &result) {
        const auto n = monic.size() - 1;
        for (std::size_t index = 0; index < n; ++index) {
            storage(n + 1);
            Coefficients arguments;
            arguments.reserve(n + 1);
            arguments.push_back(take(numbers::from_unsigned(index, context())));
            arguments.insert(arguments.end(), monic.begin(), monic.end() - 1);
            auto root = take(apply(Function::RootOf, std::move(arguments), context()));
            result.push_back({std::move(root), multiplicity});
        }
    }

    std::vector<solve::PolynomialRoot> units(std::size_t n) {
        auto points = take(nth_roots(one, n, context()));
        premises(points.conditions);
        std::vector<solve::PolynomialRoot> result;
        result.reserve(n);
        // Polynomial order is real roots first, then conjugate pairs by
        // increasing real part. The polar exponent is not the root index.
        if (n % 2 == 0) result.push_back({std::move(points.values[n / 2]), 1});
        result.push_back({std::move(points.values[0]), 1});
        for (std::size_t k = (n - 1) / 2; k; --k) {
            step();
            result.push_back({std::move(points.values[n - k]), 1});
            result.push_back({std::move(points.values[k]), 1});
        }
        return result;
    }

    std::vector<solve::PolynomialRoot> roots(const Coefficients &polynomial, const std::optional<Expression> &binomial) {
        const auto n = polynomial.size() - 1;
        if (std::all_of(polynomial.begin(), polynomial.end(), [](const Expression &value) {
                return value.kind() == Kind::Number && !value.precision();
            })) {
            PolynomialWork exact(dependent_, CoefficientDomain::Rational, context());
            return exact.roots(polynomial, solve::RootDomain::Complex);
        }
        std::vector<solve::PolynomialRoot> result;
        if (binomial) {
            auto points = [&] {
                detail::AssumptionScope scope(context(), conditions);
                return take(nth_roots(*binomial, n, context()));
            }();
            premises(points.conditions);
            for (auto &point : points.values) result.push_back({std::move(point), 1});
        } else if (n > 3) {
            PolynomialWork field(dependent_, CoefficientDomain::Symbolic, context());
            const auto value = field.output(polynomial);
            auto variables = take(free_variables(value, context()));
            if (separable(value, variables, polynomial.size())) {
                auto monic = field.monic(polynomial, CoefficientDomain::Symbolic);
                premises(field.premises());
                sheets(monic, 1, result);
                return result;
            }
            const auto component = [&](Coefficients factor, std::size_t multiplicity) {
                if (factor.size() < 2) return;
                premises(field.premises());
                if (factor.size() > 4) {
                    sheets(factor, multiplicity, result);
                } else {
                    for (auto &root : roots(factor, std::nullopt)) {
                        root.multiplicity *= multiplicity;
                        result.push_back(std::move(root));
                    }
                }
            };
            // Use a primitive PRS for polynomial parameters. Over a more
            // general coefficient field, retain the pivots of Yun's algorithm.
            const auto main = std::find_if(variables.begin(), variables.end(),
                [&](const auto &v) { return same(v, dependent_); });
            if (main == variables.end()) throw Unsupported{};
            std::iter_swap(variables.begin(), main);
            auto factors = take(algebra::multivariate_square_free_decompose(value, dependent_, variables, context()));
            if (factors) {
                for (std::size_t j = 0; j < factors->components.size(); ++j) {
                    auto factor = field.input(factors->components[j]);
                    if (factor.size() > 1)
                        component(field.monic(std::move(factor), CoefficientDomain::Symbolic), j + 1);
                }
            } else {
                field.square_free_factors(polynomial, [&](Coefficients factor, std::size_t multiplicity) {
                    component(std::move(factor), multiplicity);
                });
            }
            premises(field.premises());
        } else {
            auto cases = take(solve::parametric_detail::radical_roots(polynomial, conditions, context()));
            // The generic stratum excludes collisions. When the discriminant
            // vanishes identically the radical solver returns fewer roots.
            auto &branch = *std::max_element(cases.rbegin(), cases.rend(), [](const auto &a, const auto &b) {
                return a.roots.size() < b.roots.size();
            });
            premises(branch.conditions);
            for (auto &point : branch.roots) result.push_back({std::move(point), 1});
            if (result.size() == 1) result.front().multiplicity = n;
            else if (result.size() < n) result.back().multiplicity = 2;
        }
        return result;
    }

    // The Taylor coefficients live in K[z]/(P). In particular a row
    // divisible by P vanishes at every conjugate, even before specialization.
    Coefficients translate_extension(const Coefficients &row, const Expression &root, const Coefficients &modulus,
                                     std::size_t start, std::size_t count) {
        PolynomialWork field(dependent_, CoefficientDomain::Symbolic, context());
        auto values = field.blank(count);
        Coefficients derivative;
        for (std::size_t j = 0; j < count; ++j) {
            step();
            if (j) {
                derivative = field.differentiated(j == 1 ? row : derivative);
                if (j > 1) derivative = field.scale_divide(std::move(derivative),
                    take(numbers::from_unsigned(j, context())), CoefficientDomain::Symbolic);
            }
            if (j < start) continue;
            const auto &coefficient = j ? derivative : row;
            if (coefficient.size() < modulus.size()) values[j] = field.output(coefficient, root);
            else {
                auto remainder = field.division(coefficient, modulus, false, CoefficientDomain::Symbolic).remainder;
                values[j] = field.output(remainder, root);
            }
        }
        premises(field.premises());
        return values;
    }

    // Translate the normalized edge root to zero. The characteristic
    // polynomial certifies the first m vanishing coefficients at t = 0,
    // including when the root is an opaque algebraic number.
    Rows translate(const Rows &rows, const solve::PolynomialRoot &root, const std::optional<Expression> &binomial,
                   std::size_t edge_degree, Degree through) {
        Rows shifted;
        const auto *exact = detail::algebraic(root.value);
        Coefficients sheet;
        if (!binomial && root.value.function() == Function::RootOf) {
            storage(root.value.child_count());
            sheet.reserve(root.value.child_count());
            for (std::size_t j = 1; j < root.value.child_count(); ++j) sheet.push_back(take(root.value.child(j)));
            sheet.push_back(one);
        }
        const auto &modulus = exact ? exact->coefficients() : sheet;
        for (const auto &[i, row] : rows) {
            if (root.multiplicity == 1 && i > through) break;
            const auto start = i ? 0 : root.multiplicity;
            if (!binomial && !modulus.empty()) {
                // On simple sheets z = O(t), so i+j bounds the order from
                // below. Keep the slope even if only the constant was requested.
                auto count = row.size();
                if (root.multiplicity == 1)
                    count = std::min(count, 1 + std::max(start, static_cast<std::size_t>(through - i)));
                auto values = translate_extension(row, root.value, modulus, start, count);
                if (!i && !exact) require(values[start], Property::Nonzero);
                shifted.emplace(i, std::move(values));
                continue;
            }
            storage(row.size());
            auto &values = shifted.emplace(i, row).first->second;
            if (binomial) {
                // Normalize y = c(1+z) and reduce c^d by its edge equation.
                // This keeps rational recurrences rational on conjugate sheets.
                for (std::size_t j = 1; j < values.size(); ++j) {
                    if (is_zero(values[j])) continue;
                    const auto power_of = [&](const Expression &value, std::size_t k) {
                        return k == 1 ? value : arithmetic(Kind::Power, value, take(numbers::from_unsigned(k, context())));
                    };
                    if (j >= edge_degree) values[j] = coefficient_product(Kind::Multiply, values[j],
                        power_of(*binomial, j / edge_degree));
                    if (j % edge_degree) values[j] = coefficient_product(Kind::Multiply, values[j],
                        power_of(root.value, j % edge_degree));
                }
            }
            for (std::size_t k = values.size() - 1; k; --k) {
                for (std::size_t j = std::max(k, start + 1); j < values.size(); ++j) {
                    step();
                    if (!is_zero(values[j])) values[j - 1] = arithmetic(Kind::Add, values[j - 1],
                        binomial ? values[j] : coefficient_product(Kind::Multiply, root.value, values[j]));
                }
            }
            std::fill_n(values.begin(), start, zero);
        }
        return shifted;
    }

    // z(0)=0 and F_z(0,0) != 0. Every coefficient of z^j (j >= 2)
    // uses only previously solved coefficients of z.
    Expression lift(const Rows &rows, Expression prefix, Degree offset, Degree denominator, Degree through) {
        std::size_t width = 0;
        for (const auto &[i, row] : rows) width = std::max(width, row.size());
        const auto length = static_cast<std::size_t>(sum(through, 1));
        width = std::min(width, length);
        storage(width);
        std::vector<Coefficients> powers(width);
        for (std::size_t j = 1; j < width; ++j) {
            storage(length);
            powers[j].assign(length, zero);
        }
        const auto &derivative = rows.begin()->second[1];
        auto &z = powers[1];
        for (std::size_t k = 1; k < length; ++k) {
            for (std::size_t j = 2; j <= k && j < width; ++j) {
                auto &value = powers[j][k];
                for (std::size_t a = 1; a <= k - j + 1; ++a) {
                    step();
                    if (!is_zero(z[a]) && !is_zero(powers[j - 1][k - a]))
                        value = arithmetic(Kind::Add, value, coefficient_product(Kind::Multiply, z[a], powers[j - 1][k - a]));
                }
            }
            auto residual = zero;
            for (const auto &[i, row] : rows) {
                if (i > degree(k)) break;
                const auto index = k - static_cast<std::size_t>(i);
                if (!index) {
                    residual = arithmetic(Kind::Add, residual, row[0]);
                    break;
                }
                for (std::size_t j = i ? 1 : 2; j < row.size() && j <= index; ++j) {
                    step();
                    if (!is_zero(row[j]) && !is_zero(powers[j][index]))
                        residual = arithmetic(Kind::Add, residual, coefficient_product(Kind::Multiply, row[j], powers[j][index]));
                }
            }
            if (is_zero(residual)) continue;
            auto monomial = scale(sum(offset, degree(k)), denominator);
            auto numerator = negative(residual);
            if (k + 1 == length && !derivative.number_properties()) {
                // The last coefficient is not needed in the recurrence. Keep
                // its divisor in the same form as the simple-root premise.
                auto term = coefficient_product(Kind::Multiply, numerator, monomial);
                return take(add(prefix, take(divide(std::move(term), derivative, context())), context()));
            }
            z[k] = coefficient_product(Kind::Divide, std::move(numerator), derivative);
            prefix = arithmetic(Kind::Add, prefix, coefficient_product(Kind::Multiply, z[k], monomial));
        }
        return prefix;
    }

    void split(const Rows &rows, std::size_t m, const Expression &prefix, Degree offset, Degree denominator) {
        detail::Recursion recursion(execution);
        if (!recursion) throw recursion.error();
        const auto hull = polygon(rows, m);
        if (hull.front().j) emit(prefix, sum(product(order_, denominator), 1), denominator, hull.front().j);
        const auto common_conditions = conditions.size();
        for (std::size_t edge = 1; edge < hull.size(); ++edge) {
            conditions.erase(conditions.begin() + common_conditions, conditions.end());
            const auto a = hull[edge - 1], b = hull[edge];
            const auto width = b.j - a.j;
            const auto common = std::gcd(a.i - b.i, width);
            const auto p = (a.i - b.i) / common, q = width / common;
            const auto ramification = product(denominator, q);
            const auto exponent = sum(product(offset, q), p);
            const auto cut = product(order_, ramification);
            if (exponent > cut) {
                emit(prefix, exponent, ramification, width);
                continue;
            }
            // t = s^q, y = s^p*u. Remove the common s-weight of the face.
            Rows normalized;
            const auto through = sum(cut, -exponent);
            bool invariant = true;
            for (const auto &[i, row] : rows) {
                for (std::size_t j = 0; j < row.size(); ++j) {
                    step();
                    if (is_zero(row[j])) continue;
                    const auto weight = sum(product(i - a.i, q), product(degree(j) - a.j, p));
                    put(normalized, weight, j, row[j]);
                    if (weight <= through && degree(j) % width) invariant = false;
                }
            }
            const auto &face = normalized.at(0);
            Coefficients characteristic(face.begin() + a.j, face.end());
            std::optional<Expression> binomial;
            if (width > 1 && std::all_of(characteristic.begin() + 1, characteristic.end() - 1,
                    [&](const Expression &value) { return is_zero(value); })) {
                if (!a.j) require(characteristic.front(), Property::Nonzero);
                binomial = coefficient_product(Kind::Divide, negative(characteristic.front()), characteristic.back());
            }
            const auto monomial = scale(exponent, ramification);
            // If every surviving power is a multiple of the face width,
            // y = c(1+z) has the same equation for every choice of c.
            const bool shared = binomial && invariant;
            auto points = shared && same(*binomial, one) ? units(width) : roots(characteristic, binomial);
            const auto edge_conditions = conditions.size();
            std::optional<Expression> amplitude;
            for (const auto &root : points) {
                conditions.erase(conditions.begin() + edge_conditions, conditions.end());
                const bool multiple = root.multiplicity > 1;
                Rows shifted;
                if (!amplitude && (root.value.function() == Function::RootOf ||
                        ((through || multiple) && normalized.size() > 1))) {
                    shifted = translate(normalized, root, binomial, width, through);
                    if (binomial && shifted.size() > 1) {
                        auto unit = lift(shifted, one, 0, ramification, through);
                        amplitude = same(unit, one) ? monomial : take(multiply(monomial, std::move(unit), context()));
                    }
                }
                auto term = amplitude.value_or(monomial);
                if (!shared) amplitude.reset();
                if (!same(root.value, one)) term = same(term, one) ? root.value :
                    take(multiply(root.value, std::move(term), context()));
                auto next = same(prefix, zero) ? std::move(term) : take(add(prefix, std::move(term), context()));
                if (!binomial && shifted.size() > 1) {
                    if (multiple) {
                        split(shifted, root.multiplicity, next, exponent, ramification);
                        continue;
                    }
                    next = lift(shifted, std::move(next), exponent, ramification, through);
                }
                emit(next, sum(cut, 1), ramification, root.multiplicity);
            }
        }
    }

    Expression dependent_, distance_;
    Degree order_;
    std::vector<SeriesExpansion> branches_;
};

class Intersection : public PlaneCurve {
    // Local degree order: (i+j,j) represents x^i y^j.
    using Term = std::pair<Degree, Degree>;
    using Form = std::map<Term, Expression>;
public:
    using PlaneCurve::PlaneCurve;

    Expression length(const Rows &first, const Rows &second) {
        const auto f = form(first), g = form(second);
        for (const auto *p : {&f, &g}) {
            if (!p->empty() && !p->begin()->first.first) {
                require(p->begin()->second, Property::Nonzero);
                return zero;
            }
        }
        if (f.empty() || g.empty()) return infinite();
        const auto bound = product(f.rbegin()->first.first, g.rbegin()->first.first);
        Degree dimension = 0;
        // Sparse Macaulay rows, reduced modulo successive powers of (x,y).
        // A cancelled leading form re-enters at its first surviving degree.
        for (Degree k = 0;; k = sum(k, 1)) {
            step();
            std::map<Degree, Form> pivots;
            const auto reduce = [&](Form row) {
                while (!row.empty() && row.begin()->first.first == k) {
                    step();
                    const auto j = row.begin()->first.second;
                    const auto pivot = pivots.find(j);
                    if (pivot == pivots.end()) {
                        require(row.begin()->second, Property::Nonzero);
                        storage(pivots.size() + 1);
                        pivots.emplace(j, std::move(row));
                        return;
                    }
                    eliminate(row, pivot->second);
                }
                if (!row.empty()) {
                    storage(pending_.size() + 1);
                    const auto order = row.begin()->first.first;
                    pending_.emplace(order, std::move(row));
                }
            };
            while (!pending_.empty() && pending_.begin()->first == k) {
                auto row = pending_.extract(pending_.begin());
                reduce(std::move(row.mapped()));
            }
            for (const auto *p : {&f, &g}) {
                const auto shift = k - p->begin()->first.first;
                for (Degree j = 0; j <= shift; ++j) {
                    storage(p->size());
                    Form row;
                    for (const auto &[term, coefficient] : *p)
                        row.emplace_hint(row.end(), Term{sum(term.first, shift), sum(term.second, j)}, coefficient);
                    reduce(std::move(row));
                }
            }
            // Nakayama: a zero Hilbert layer terminates the local quotient.
            const auto layer = sum(k, 1) - degree(pivots.size());
            if (!layer) return take(integer(dimension, context()));
            // Bézout bounds every isolated intersection, even if the two
            // equations share factors which are units at this point.
            if (layer > bound - dimension) return infinite();
            dimension += layer;
        }
    }

private:
    Form form(const Rows &rows) {
        Form result;
        for (const auto &[i, row] : rows) {
            for (std::size_t j = 0; j < row.size(); ++j) {
                step();
                if (is_zero(row[j])) continue;
                storage(result.size() + 1);
                result.emplace(Term{sum(i, degree(j)), degree(j)}, row[j]);
            }
        }
        return result;
    }

    void eliminate(Form &row, const Form &pivot) {
        auto ratio = coefficient_product(Kind::Divide, row.begin()->second, pivot.begin()->second);
        row.erase(row.begin());
        for (auto it = std::next(pivot.begin()); it != pivot.end(); ++it) {
            step();
            auto multiple = coefficient_product(Kind::Multiply, ratio, it->second);
            auto entry = row.find(it->first);
            if (entry == row.end()) {
                storage(row.size() + 1);
                row.emplace(it->first, negative(std::move(multiple)));
            } else {
                auto difference = arithmetic(Kind::Subtract, entry->second, std::move(multiple));
                if (!difference.number_properties()) {
                    detail::AssumptionScope scope(context(), conditions);
                    auto reduced = take(algebra::cancel(difference, context()));
                    premises(reduced.conditions());
                    difference = reduced.expression();
                }
                if (is_zero(difference)) row.erase(entry);
                else entry->second = std::move(difference);
            }
        }
    }
    std::multimap<Degree, Form> pending_;
};
} // namespace

Outcome<std::optional<std::vector<SeriesExpansion>>> puiseux(
    Expression equation, Expression variable, Expression dependent, Expression center,
    std::size_t order, Context &context) {
    return recognized<std::vector<SeriesExpansion>>([&] {
        Work work(context);
        work.variable(variable);
        work.variable(dependent);
        if (work.same(variable, dependent))
            throw Failure{ErrorCode::InvalidArgument, "Puiseux series requires distinct variables"};
        detail::AssumptionScope x_scope(context, variable, BindingDomain::Complex);
        detail::AssumptionScope y_scope(context, dependent, BindingDomain::Complex);
        auto distance = work.arithmetic(Kind::Subtract, variable, center);
        Puiseux branches(dependent, std::move(distance), order, context);
        return branches.expand(equation, variable, center);
    });
}

Outcome<std::optional<algebra::PolynomialValue>> intersection_multiplicity(
    Expression first, Expression second, Expression x, Expression y,
    Expression x0, Expression y0, Context &context) {
    return recognized<algebra::PolynomialValue>([&] {
        Intersection work(context);
        work.variable(x);
        work.variable(y);
        if (work.same(x, y))
            throw Failure{ErrorCode::InvalidArgument, "intersection requires distinct coordinates"};
        detail::AssumptionScope x_scope(context, x, BindingDomain::Complex);
        detail::AssumptionScope y_scope(context, y, BindingDomain::Complex);
        work.point(x, y, x0);
        work.point(x, y, y0);
        const auto f = work.polynomial(std::move(first), x, y, x0, y0);
        const auto g = work.polynomial(std::move(second), x, y, x0, y0);
        auto value = work.length(f, g);
        work.output(value);
        work.finish();
        return algebra::PolynomialValue{std::move(value), std::move(work.conditions)};
    });
}
} // namespace lmcas::analysis
