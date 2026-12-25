#include "cli_sparse.hpp"
#include "cli_common.hpp"

#include <lmcas/sparse_iterative.hpp>

namespace lmcas_cli {
namespace {
using namespace lmcas;
namespace sp = lmcas::sparse;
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
bool iterative(std::string_view mode) { return mode == "sparse_iterative" || mode == "sparse_operator"; }
sp::IterativeMethod method(std::string_view value) {
    if (value == "cg") return sp::IterativeMethod::CG;
    if (value == "bicgstab") return sp::IterativeMethod::BiCGStab;
    if (value == "gmres") return sp::IterativeMethod::GMRES;
    if (value == "minres") return sp::IterativeMethod::MINRES;
    if (value == "lsqr") return sp::IterativeMethod::LSQR;
    if (value == "lsmr") return sp::IterativeMethod::LSMR;
    throw Failure{ErrorCode::InvalidArgument, "unknown iterative method"};
}
sp::Preconditioner preconditioner(std::string_view value) {
    if (value == "none") return sp::Preconditioner::None;
    if (value == "jacobi") return sp::Preconditioner::Jacobi;
    if (value == "ilu0") return sp::Preconditioner::ILU0;
    if (value == "ilut") return sp::Preconditioner::ILUT;
    throw Failure{ErrorCode::InvalidArgument, "unknown iterative preconditioner"};
}
std::string displayed(const sp::Matrix &matrix, Context &context, std::int64_t precision) {
    auto entries = take(sp::triplets(matrix, context));
    std::string output = "sparse(rows=" + std::to_string(matrix.rows()) + ",columns=" +
        std::to_string(matrix.columns()) + ",triplets=matrix(" + std::to_string(entries.size()) + ",3";
    for (const auto &entry : entries) {
        output += "," + std::to_string(entry.row) + "," + std::to_string(entry.column) + ",";
        output += display_value(entry.value, context, precision);
    }
    return output + "))";
}
struct OperatorState { sp::Matrix forward, transpose; };
template<bool transposed>
Outcome<Expression> action(const Expression &input, Context &context, void *user) {
    const auto &state = *static_cast<OperatorState *>(user);
    auto result = sp::multiply(transposed ? state.transpose : state.forward, input, context);
    if (!result) return result.error();
    if (!result.value()) return Failure{ErrorCode::Domain, "iterative operator requires finite real coefficients"};
    return std::move(*result.value());
}
}

bool sparse_operation(std::string_view mode) noexcept {
    return mode == "sparse_from_dense" || mode == "sparse_from_triplets" || mode == "sparse_to_dense" ||
        mode == "sparse_diagonal" || mode == "sparse_element" || mode == "sparse_transpose" ||
        mode == "sparse_add" || mode == "sparse_subtract" || mode == "sparse_product" ||
        mode == "sparse_multiply" || mode == "sparse_scale" || mode == "sparse_norm" ||
        mode == "sparse_stored_count" || mode == "sparse_nonzero_count" || mode == "sparse_lu" || mode == "sparse_qr" ||
        mode == "sparse_rank" || mode == "sparse_svd" || mode == "sparse_diagnostics" ||
        mode == "sparse_solve" || mode == "sparse_same_structure" || mode == "sparse_hash" || iterative(mode);
}
bool sparse_option(SparseOptions &options, std::string_view mode,
    std::string_view option, std::string_view value) {
    if (option == "--rows" && mode != "sparse_from_dense") return set(options.rows, value);
    if (option == "--columns" && mode != "sparse_from_dense") return set(options.columns, value);
    if (option == "--epsilon" && mode != "sparse_from_triplets") return set(options.epsilon, value);
    if (option == "--right" && (mode == "sparse_add" || mode == "sparse_subtract" ||
        mode == "sparse_product" || mode == "sparse_multiply" || mode == "sparse_solve" ||
        mode == "sparse_same_structure" || iterative(mode))) return set(options.right, value);
    if (option == "--method" && (mode == "sparse_solve" || iterative(mode))) return set(options.method, value);
    if (mode == "sparse_element") {
        if (option == "--row") return set(options.row, value);
        if (option == "--column") return set(options.column, value);
    }
    if (option == "--scalar" && mode == "sparse_scale") return set(options.scalar, value);
    if (option == "--maximum-sweeps" && (mode == "sparse_svd" || mode == "sparse_diagnostics"))
        return set(options.maximum_sweeps, value);
    if (option == "--tolerance" && mode == "sparse_diagnostics") return set(options.tolerance, value);
    if (iterative(mode)) {
        if (option == "--absolute-tolerance") return set(options.absolute_tolerance, value);
        if (option == "--relative-tolerance") return set(options.relative_tolerance, value);
        if (option == "--maximum-iterations") return set(options.maximum_iterations, value);
        if (option == "--restart") return set(options.restart, value);
        if (option == "--preconditioner") return set(options.preconditioner, value);
        if (option == "--drop-tolerance") return set(options.drop_tolerance, value);
        if (option == "--maximum-fill") return set(options.maximum_fill, value);
        if (option == "--initial") return set(options.initial, value);
    }
    return false;
}

Outcome<std::string> sparse_command(std::string_view mode, const Expression &input,
    const SparseOptions &options, std::int64_t precision, Context &context) try {
    const auto argument = [&](const std::optional<std::string_view> &value, const char *name) {
        return take(parse(required(value, name), context));
    };
    const auto integer = [&](const std::optional<std::string_view> &value, const char *name) {
        return integer_argument<std::size_t>(argument(value, name), context);
    };
    const auto pending = [&] {
        return display_pending(mode, input, {
            {"rows", &options.rows}, {"columns", &options.columns}, {"epsilon", &options.epsilon},
            {"right", &options.right}, {"row", &options.row}, {"column", &options.column},
            {"scalar", &options.scalar}, {"method", &options.method},
            {"maximum_sweeps", &options.maximum_sweeps}, {"tolerance", &options.tolerance},
            {"absolute_tolerance", &options.absolute_tolerance}, {"relative_tolerance", &options.relative_tolerance},
            {"maximum_iterations", &options.maximum_iterations}, {"restart", &options.restart},
            {"preconditioner", &options.preconditioner}, {"drop_tolerance", &options.drop_tolerance},
            {"maximum_fill", &options.maximum_fill}, {"initial", &options.initial}}, context, precision);
    };
    auto epsilon = take(parse(options.epsilon.value_or("0"), context));
    std::optional<sp::Matrix> matrix;
    if (mode == "sparse_from_triplets" || options.rows || options.columns) {
        const auto rows = integer(options.rows, "--rows"), columns = integer(options.columns, "--columns");
        if (options.epsilon) return Failure{ErrorCode::InvalidArgument, "triplet construction preserves explicit entries; epsilon applies to dense input"};
        if (input.kind() != ExpressionKind::Matrix || !input.shape() || input.shape()->cols != 3)
            return Failure{ErrorCode::InvalidArgument, "sparse triplets require a three-column matrix"};
        std::vector<sp::Triplet> entries;
        entries.reserve(input.shape()->rows);
        for (std::size_t i = 0; i < input.shape()->rows; ++i)
            entries.push_back({integer_argument<std::size_t>(take(input.child(3 * i)), context),
                integer_argument<std::size_t>(take(input.child(3 * i + 1)), context), take(input.child(3 * i + 2))});
        matrix = take(sp::from_triplets(rows, columns, std::move(entries), context));
    } else matrix = take(sp::from_dense(input, epsilon, context));
    if (!matrix) return pending();
    if (mode == "sparse_from_dense" || mode == "sparse_from_triplets") return displayed(*matrix, context, precision);
    if (mode == "sparse_hash") return std::to_string(sp::structural_hash(*matrix));
    if (mode == "sparse_stored_count") return std::to_string(matrix->stored_entries());
    if (mode == "sparse_nonzero_count" || mode == "sparse_rank") {
        const auto count = take(mode == "sparse_rank" ? sp::rank(*matrix, context) : sp::nonzero_count(*matrix, context));
        return count ? std::to_string(*count) : pending();
    }
    if (mode == "sparse_svd" || mode == "sparse_diagnostics") {
        const auto sweeps = integer(options.maximum_sweeps, "--maximum-sweeps");
        if (mode == "sparse_svd") {
            const auto result = take(sp::svd(*matrix, sweeps, precision, context));
            return "svd(left=" + displayed(result.left, context, precision) +
                ",singular_values=" + display_value(result.singular_values, context, precision) +
                ",right_transpose=" + displayed(result.right_transpose, context, precision) +
                ",sweeps=" + std::to_string(result.iterations) + ")";
        }
        const auto result = take(sp::diagnostics(*matrix, argument(options.tolerance, "--tolerance"),
            sweeps, precision, context));
        return "diagnostics(rank=" + std::to_string(result.effective_rank) +
            ",cutoff=" + display_value(result.cutoff, context, precision) +
            ",condition=" + display_value(result.condition_number, context, precision) + ")";
    }
    if (mode == "sparse_lu") {
        auto factor = take(sp::lu(*matrix, context));
        if (!factor) return pending();
        return "lu(permutation=" + displayed(factor->permutation, context, precision) +
            ",lower=" + displayed(factor->lower, context, precision) +
            ",upper=" + displayed(factor->upper, context, precision) + ")";
    }
    if (mode == "sparse_qr") {
        auto factor = take(sp::qr(*matrix, context));
        if (!factor) return pending();
        return "qr(orthogonal=" + displayed(factor->orthogonal, context, precision) +
            ",upper=" + displayed(factor->upper, context, precision) + ")";
    }
    std::optional<Expression> result;
    std::optional<sp::Matrix> sparse_result;
    if (mode == "sparse_to_dense") result = take(sp::to_dense(*matrix, context));
    else if (mode == "sparse_diagonal") result = take(sp::diagonal(*matrix, context));
    else if (mode == "sparse_element") result = take(sp::element_at(*matrix,
        integer(options.row, "--row"), integer(options.column, "--column"), context));
    else if (mode == "sparse_transpose") sparse_result = take(sp::transpose(*matrix, context));
    else if (mode == "sparse_norm") result = take(sp::norm(*matrix, context));
    else if (mode == "sparse_scale") sparse_result = take(sp::scale(*matrix, argument(options.scalar, "--scalar"), context));
    else {
        auto right = argument(options.right, "--right");
        if (mode == "sparse_multiply") result = take(sp::multiply(*matrix, std::move(right), context));
        else if (mode == "sparse_solve") {
            const auto algorithm = required(options.method, "--method");
            sp::DirectMethod direct;
            if (algorithm == "lu") direct = sp::DirectMethod::LU;
            else if (algorithm == "cholesky") direct = sp::DirectMethod::Cholesky;
            else if (algorithm == "qr") direct = sp::DirectMethod::QR;
            else return Failure{ErrorCode::InvalidArgument, "sparse direct method requires lu, cholesky or qr"};
            result = take(sp::solve(*matrix, std::move(right), direct, context));
        } else if (iterative(mode)) {
            auto settings = take(sp::default_options(matrix->columns(), context));
            if (options.absolute_tolerance) settings.absolute_tolerance = argument(options.absolute_tolerance, "--absolute-tolerance");
            if (options.relative_tolerance) settings.relative_tolerance = argument(options.relative_tolerance, "--relative-tolerance");
            if (options.maximum_iterations) settings.maximum_iterations = integer(options.maximum_iterations, "--maximum-iterations");
            if (options.restart) settings.restart = integer(options.restart, "--restart");
            if (options.preconditioner) settings.preconditioner = preconditioner(*options.preconditioner);
            if (options.drop_tolerance) settings.drop_tolerance = argument(options.drop_tolerance, "--drop-tolerance");
            if (options.maximum_fill) settings.maximum_fill = integer(options.maximum_fill, "--maximum-fill");
            sp::IterativeProblem problem{method(required(options.method, "--method")), std::move(right), std::move(settings)};
            if (options.initial) problem.initial_guess = argument(options.initial, "--initial");
            const auto solved = [&]() -> Outcome<sp::IterativeResult> {
                if (mode == "sparse_iterative") return sp::iterative_solve(*matrix, problem, precision, context);
                OperatorState state{*matrix, take(sp::transpose(*matrix, context))};
                const sp::LinearOperator operation{matrix->rows(), matrix->columns(), action<false>, action<true>, &state};
                return sp::iterative_solve(operation, problem, precision, context);
            };
            auto answer = take(solved());
            auto output = "iterative(solution=" + display_value(answer.solution, context, precision) +
                ",converged=" + (answer.converged ? "true" : "false") +
                ",iterations=" + std::to_string(answer.iterations) +
                ",initial_residual=" + display_value(answer.initial_residual_norm, context, precision) +
                ",final_residual=" + display_value(answer.final_residual_norm, context, precision) +
                ",termination=" + sp::termination_name(answer.termination) +
                ",solution_norm=" + display_value(answer.solution_norm, context, precision);
            if (answer.normal_residual_norm)
                output += ",normal_residual=" + display_value(*answer.normal_residual_norm, context, precision);
            if (answer.operator_norm_estimate)
                output += ",operator_norm_estimate=" + display_value(*answer.operator_norm_estimate, context, precision);
            if (answer.condition_estimate)
                output += ",condition_estimate=" + display_value(*answer.condition_estimate, context, precision);
            return output + ",status=" + std::to_string(answer.numeric_status) + ")";
        } else {
            auto other = take(sp::from_dense(std::move(right), epsilon, context));
            if (!other) return pending();
            if (mode == "sparse_same_structure") return std::string(sp::same_structure(*matrix, *other) ? "true" : "false");
            if (mode == "sparse_add") sparse_result = take(sp::add(*matrix, *other, context));
            else if (mode == "sparse_subtract") sparse_result = take(sp::subtract(*matrix, *other, context));
            else sparse_result = take(sp::multiply(*matrix, *other, context));
        }
    }
    if (result) return display_value(std::move(*result), context, precision);
    if (sparse_result) return displayed(*sparse_result, context, precision);
    return pending();
} catch (const Failure &error) { return error; }
} // namespace lmcas_cli
