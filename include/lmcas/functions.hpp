#pragma once

#include <lmcas/expression.hpp>

namespace lmcas {

namespace detail { struct SymbolicFunctionData; struct SymbolicFunctionAccess; }

/* A declaration shares its immutable name and fixed arity across calls.
 * Read-only queries require a live handle, as for Expression. */
class SymbolicFunction {
public:
    SymbolicFunction(const SymbolicFunction &) noexcept = default;
    SymbolicFunction(SymbolicFunction &&) noexcept = default;
    SymbolicFunction &operator=(const SymbolicFunction &) noexcept = default;
    SymbolicFunction &operator=(SymbolicFunction &&) noexcept = default;
    ~SymbolicFunction() = default;
    explicit operator bool() const noexcept { return static_cast<bool>(data_); }
    LMCAS_KERNEL_API std::string_view name() const noexcept;
    LMCAS_KERNEL_API std::size_t arity() const noexcept;
    LMCAS_KERNEL_API SymbolDomain result_domain() const noexcept;

private:
    explicit SymbolicFunction(std::shared_ptr<const detail::SymbolicFunctionData> data) noexcept
        : data_(std::move(data)) {}
    friend struct detail::SymbolicFunctionAccess;
    std::shared_ptr<const detail::SymbolicFunctionData> data_;
};

LMCAS_KERNEL_API Outcome<SymbolicFunction> symbolic_function(std::string_view name,
                                                            std::size_t arity, Context &context);
/* General-value declarations accept arbitrary argument shapes and do not assert
 * a scalar result. They also represent unresolved predicates and set-valued calls. */
LMCAS_KERNEL_API Outcome<SymbolicFunction> symbolic_function(std::string_view name,
    std::size_t arity, SymbolDomain result_domain, Context &context);
LMCAS_KERNEL_API bool same_structure(const SymbolicFunction &left, const SymbolicFunction &right) noexcept;
LMCAS_KERNEL_API std::uint64_t structural_hash(const SymbolicFunction &function) noexcept;
/* Complex declarations accept scalar mathematical values, including propositions;
 * Value declarations accept arbitrary mathematical argument shapes. */
LMCAS_KERNEL_API Outcome<Expression> apply(const SymbolicFunction &function,
                                           std::vector<Expression> arguments, Context &context);

enum class Function {
    Sin, Cos, Exp, Ln, Log10, Sqrt, Abs, Asin, Acos, Atan,
    Tan, Cot, Sec, Csc, Sinh, Cosh, Tanh, Asinh, Acosh, Atanh, Expm1, Log1p,
    RealPart, ImagPart, Conjugate, Arg,
    Erf, Erfc, Ei, Si, Ci, Li, Gamma, LogGamma, Digamma, Beta,
    LambertW, LambertWMinusOne, Atan2, Max, Min, Sign, Floor, Ceil, Round, Log, Remainder,
    Zeta, EllipticE, EllipticK,
};

struct FunctionInfo {
    Function function;
    std::string_view name;
    std::size_t minimum_arity;
    std::optional<std::size_t> maximum_arity = minimum_arity;
};

/* Shared facts identify calls. Numeric, differentiation and integration
 * strategies remain owned by their corresponding mathematical modules. */
LMCAS_KERNEL_API const FunctionInfo *function_info(Function function) noexcept;
LMCAS_KERNEL_API std::optional<Function> find_function(std::string_view name) noexcept;
LMCAS_KERNEL_API Outcome<Expression> apply(Function function, std::vector<Expression> arguments,
                                           Context &context);
LMCAS_KERNEL_API Outcome<Expression> apply(Function function, Expression argument, Context &context);

} // namespace lmcas
