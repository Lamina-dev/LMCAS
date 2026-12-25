#pragma once

#include <string>
#include <string_view>
#include <lmcas/expression.hpp>

namespace lmcas {

/* Arithmetic grammar (ASCII whitespace is ignored):
 * sum := product { ('+' | '-') product }
 * product := unary { ('*' | '/') unary }
 * unary := ('+' | '-') unary | power
 * power := atom [ '^' unary ]
 * atom := decimal | identifier | '(' sum ')' | constructor | registered_call
 * Decimal tokens include a decimal point and/or an e/E signed exponent.
 * Constructors: complex(a,b), rational(a,b), vector(a,...), finite_set(a,...),
 * matrix(rows,cols,a,...), approximate(a,positive_integer),
 * integral(variable,lower,upper,body), derivative("real"|"complex",variable,point,body).
 * primitive("real"|"complex",variable,point,body) stores a local primitive.
 * algebraic_root(variable,index,polynomial) binds its dummy variable.
 * interval(lower,upper,lower_closed,upper_closed) uses flags 0 or 1.
 * interval_union(interval,...) flattens structural interval unions.
 * number_domain("Z"|"Q"|"R"|"C"|"Expr") constructs a domain set.
 * Identifiers match [A-Za-z_][A-Za-z_0-9]*. Bare pi, e, phi and I denote
 * mathematical constants; i is an ordinary symbol. Use symbol("pi") to
 * name a variable explicitly. A binder shadows constants only in its body.
 * log(x) is ln(x); log(x,base) uses the public change-of-base convention.
 * Registered calls also accept re, im, conj, Si, Ci, Ei, E1, lgamma and
 * lambert_w_negative_one. pow, exp2, log2 and evalf(value,precision[,mode])
 * use the math interface; evalf defaults to "final", not "step".
 * Undeclared calls return UnknownName; invalid arities return InvalidArgument.
 * Display is presentation only; use encode/decode for persistence. */
LMCAS_KERNEL_API Outcome<Expression> parse(std::string_view text, Context &context);
LMCAS_KERNEL_API Outcome<std::string> display(const Expression &value, Context &context);

/* WithPrecision marks each stored approximation with its decimal working precision. */
enum class DisplayStyle { Plain, WithPrecision };
LMCAS_KERNEL_API Outcome<std::string> display(const Expression &value, Context &context, DisplayStyle style);

/* LMCAS-GRAPH/1; identifies a schema, not a product release.
 * frame := canonical_unsigned_decimal ':' bytes_of_that_length
 * document := identifier frame(node_count) frame(record)... frame(root_id)
 * Records are postorder DAG nodes; child IDs must precede their parent.
 * record := frame(tag) metadata
 * N/S metadata := frame(opaque_number_payload / symbol_name)
 * M metadata := frame(rows) frame(cols) children
 * A metadata := frame(positive_precision) children
 * F metadata := frame(registered_function_name) children
 * I metadata := frame(variable_name) children(body,lower,upper)
 * D/O metadata := frame(variable_name) frame("real"|"complex") children(body,point)
 * B metadata := frame(root_index) frame(coefficient_count) frame(number_payload)... children(empty)
 * L metadata := frame(lower_closed) frame(upper_closed) children(lower,upper)
 * G metadata := frame("Z"|"Q"|"R"|"C"|"Expr") children(empty)
 * C, V, E, W, +, -, *, /, ^, ~ metadata := children
 * children := frame(child_count) frame(child_id)...
 * Tags C,V,M,A,~,F denote complex, vector, matrix, approximate, negate, call.
 * D/O denote derivative/local primitive; only their body binds the variable.
 * B denotes an exact algebraic root with monic square-free rational coefficients.
 * E denotes a finite expression set; construction sorts and deduplicates structural keys.
 * L denotes an interval with canonical 0/1 closure flags; infinite endpoints are open.
 * W denotes a structural interval union; sets::normalize orders and merges its members.
 * G denotes a number-domain set; R and C contain finite mathematical values.
 * All integer fields are canonical unsigned decimals; IDs are zero based.
 * Number payloads preserve cohorts and signed zero. No legacy formats,
 * unreachable records, or trailing bytes are accepted. */
LMCAS_KERNEL_API Outcome<std::string> encode(const Expression &value, Context &context);
LMCAS_KERNEL_API Outcome<Expression> decode(std::string_view text, Context &context);

} // namespace lmcas
