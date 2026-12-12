#include "cli_matrix_operations.hpp"
#include "cli_common.hpp"

#include <lmcas/linear_algebra.hpp>

namespace lmcas_cli {
namespace {
using namespace lmcas;
namespace la = lmcas::linear_algebra;
template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
bool set(std::optional<std::string_view> &field, std::string_view value) {
    if (field) return false;
    field = value;
    return true;
}
std::string_view required(const std::optional<std::string_view> &value, const char *name) {
    if (!value) throw Failure{ErrorCode::InvalidArgument, name};
    return *value;
}
bool boolean(const std::optional<std::string_view> &value, const char *name) {
    const auto text = required(value, name);
    if (text == "true") return true;
    if (text == "false") return false;
    throw Failure{ErrorCode::InvalidArgument, "matrix flag requires true or false"};
}
la::Elementwise operation(std::string_view value) {
    if (value == "add") return la::Elementwise::Add;
    if (value == "subtract") return la::Elementwise::Subtract;
    if (value == "multiply") return la::Elementwise::Multiply;
    if (value == "divide") return la::Elementwise::Divide;
    if (value == "power") return la::Elementwise::Power;
    throw Failure{ErrorCode::InvalidArgument, "unknown elementwise operation"};
}
}

bool matrix_operation(std::string_view mode) noexcept {
    return mode == "rank" || mode == "eigenvectors" || mode == "jordan" ||
        mode == "adjoint" || mode == "identity" || mode == "diagonal" ||
        mode == "matrix_power" || mode == "elementwise" || mode == "solve_triangular" ||
        mode == "least_squares" || mode == "lu_solve" || mode == "qr_solve" || mode == "cholesky_solve";
}
bool matrix_option(MatrixOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--right" && (mode == "elementwise" || mode == "solve_triangular" ||
        mode == "least_squares" || mode == "lu_solve" || mode == "qr_solve" || mode == "cholesky_solve"))
        return set(options.right, value);
    if (mode == "matrix_power" && option == "--exponent") return set(options.exponent, value);
    if (mode == "elementwise" && option == "--operation") return set(options.operation, value);
    if (mode == "solve_triangular") {
        if (option == "--upper") return set(options.upper, value);
        if (option == "--unit") return set(options.unit, value);
    }
    if (mode == "lu_solve") {
        if (option == "--lower") return set(options.lower, value);
        if (option == "--permutation") return set(options.permutation, value);
    }
    if (mode == "qr_solve" && option == "--orthogonal") return set(options.orthogonal, value);
    return false;
}

Outcome<std::string> matrix_command(std::string_view mode, const Expression &input,
    const MatrixOptions &options, std::int64_t precision, Context &context) try {
    const auto argument = [&](const std::optional<std::string_view> &value, const char *name) {
        return take(parse(required(value, name), context));
    };
    std::optional<Expression> result;
    if (mode == "rank") {
        auto cases = take(la::rank_cases(input, context));
        if (cases) {
            const auto rank = [&](std::size_t n) {
                return display_value(take(numbers::from_unsigned(n, context)), context, precision);
            };
            if (cases->size() == 1 && cases->front().conditions.empty()) return rank(cases->front().rank);
            std::string output = "rank_cases(";
            for (const auto &item : *cases) {
                if (&item != &cases->front()) output += ',';
                output += conditional(rank(item.rank), item.conditions, context);
            }
            return output + ')';
        }
    } else if (mode == "eigenvectors") {
        auto spaces = take(la::eigenspaces(input, context));
        if (spaces) {
            std::string output = "eigenspaces(";
            for (auto &space : *spaces) {
                if (&space != &spaces->front()) output += ',';
                output += conditional("eigenspace(value=" + display_value(std::move(space.eigenvalue), context, precision) +
                    ",multiplicity=" + std::to_string(space.algebraic_multiplicity) +
                    ",basis=" + display_value(std::move(space.basis), context, precision) + ')', space.conditions, context);
            }
            return output + ')';
        }
    } else if (mode == "jordan") {
        auto decomposition = take(la::jordan(input, context));
        if (decomposition)
            return "jordan(basis=" + display_value(std::move(decomposition->basis), context, precision) +
                ",form=" + display_value(std::move(decomposition->form), context, precision) + ')';
    } else if (mode == "identity") result = take(la::identity(integer_argument<std::size_t>(input, context), context));
    else if (mode == "diagonal") result = take(la::diagonal(input, context));
    else if (mode == "adjoint") result = take(la::adjoint(input, context));
    else if (mode == "matrix_power") result = take(la::integer_power(input,
        integer_argument<std::int64_t>(argument(options.exponent, "--exponent"), context), context));
    else {
        auto right = argument(options.right, "--right");
        if (mode == "elementwise") result = take(la::elementwise(input, std::move(right),
            operation(required(options.operation, "--operation")), context));
        else if (mode == "solve_triangular") result = take(la::solve_triangular(input, std::move(right),
            boolean(options.upper, "--upper"), boolean(options.unit, "--unit"), context));
        else if (mode == "least_squares") result = take(la::least_squares(input, std::move(right), context));
        else if (mode == "lu_solve") result = take(la::lu_solve({argument(options.permutation, "--permutation"),
            argument(options.lower, "--lower"), input}, std::move(right), context));
        else if (mode == "qr_solve") result = take(la::qr_solve({argument(options.orthogonal, "--orthogonal"),
            input}, std::move(right), context));
        else result = take(la::cholesky_solve(input, std::move(right), context));
    }
    if (result) return display_value(std::move(*result), context, precision);
    return display_pending(mode, input, {
        {"right", &options.right}, {"exponent", &options.exponent}, {"operation", &options.operation},
        {"upper", &options.upper}, {"unit", &options.unit}, {"lower", &options.lower},
        {"permutation", &options.permutation}, {"orthogonal", &options.orthogonal}}, context, precision);
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
