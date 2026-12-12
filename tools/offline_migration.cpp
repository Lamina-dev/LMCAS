#include "offline_migration.hpp"

#include <lmcas/functions.hpp>
#include <lmcas/numbers.hpp>
#include <lmcas/scalar_tasks.hpp>
#include <lmcas/semantics.hpp>
#include <lmcas/text.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <iterator>
#include <limits>
#include <map>
#include <new>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace lmcas::migration {
namespace {
constexpr std::string_view old_header = "LMCAS_EXPR/1\n";
constexpr std::string_view graph_header = "LMCAS-GRAPH/1;";
constexpr std::string_view envelope_header = "LMCAS-MIGRATION/3\n";
constexpr std::string_view expression_notes =
    "Original bytes are authoritative provenance. Quantities already contain base values; "
    "their original display unit and scale were not serialized. RootOf dummy names are "
    "provenance only. Indefinite Integrals become Primitives with an explicit result coordinate "
    "and the caller-selected domain/basis. No expression is evaluated during migration.";
constexpr std::string_view assumption_notes =
    "Original bytes are authoritative provenance. Scope order is preserved. The old writer "
    "serialized its property store, not a distinction between declared and inferred properties. "
    "Caller origin choices identify roots and omitted claims. Derived claims require a retained "
    "same-scope proof; finite-derived Bounded is an explicit historical-origin attestation, "
    "not a current Finite implication. Old declared Transcendental means Real and Transcendental. "
    "Display-only expression records are rejected; no precision is inferred from display text.";

SymbolDomain mapped_symbol_domain(std::string_view name, const Options &options) {
    return std::find(options.value_symbols.begin(), options.value_symbols.end(), name) != options.value_symbols.end()
        ? SymbolDomain::Value : SymbolDomain::Complex;
}

template<class T> T take(Outcome<T> result) {
    if (!result) throw result.error();
    return std::move(result).value();
}
[[noreturn]] void corrupt(const char *message, std::size_t offset = 0) {
    throw Failure{ErrorCode::CorruptEncoding, message, offset};
}
[[noreturn]] void unsupported(const char *message, std::size_t offset = 0) {
    throw Failure{ErrorCode::InvalidArgument, message, offset};
}
std::string_view origin_name(Origin origin) {
    switch (origin) {
    case Origin::Unspecified: return "unspecified";
    case Origin::Declared: return "declared";
    case Origin::Derived: return "derived";
    case Origin::FiniteDerived: return "finite-derived";
    }
    return {};
}
Origin parse_origin(std::string_view text) {
    for (const auto origin : {Origin::Unspecified, Origin::Declared, Origin::Derived, Origin::FiniteDerived})
        if (text == origin_name(origin)) return origin;
    corrupt("invalid migration property-origin provenance");
}
using FactOrigins = std::map<std::tuple<std::size_t, std::string_view, semantics::Property>, Origin>;
Origin fact_origin(std::size_t scope, std::string_view name, semantics::Property property,
    const Options &options, const FactOrigins &origins) {
    const auto choice = origins.find(std::make_tuple(scope, name, property));
    if (choice != origins.end()) return choice->second;
    if ((property == semantics::Property::Bounded || property == semantics::Property::Unbounded) &&
        options.bounded_origin != Origin::Unspecified) return options.bounded_origin;
    return options.property_origin;
}
std::size_t unsigned_value(std::string_view text, std::size_t offset = 0) {
    if (text.empty()) corrupt("invalid canonical unsigned integer", offset);
    std::size_t value = 0;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    if ((text.size() > 1 && text.front() == '0') ||
        parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
        corrupt("invalid canonical unsigned integer", offset);
    return value;
}
void frame(std::string &output, std::string_view value) {
    output += std::to_string(value.size());
    output += ':';
    if (!value.empty()) output.append(value.data(), value.size());
}

class Frames {
public:
    Frames(std::string_view source, bool commas, std::size_t position = 0)
        : source_(source), position_(position), commas_(commas) {}
    std::string_view next() {
        const auto begin = position_;
        const auto colon = source_.find(':', begin);
        if (colon == std::string_view::npos) corrupt("missing field length", begin);
        const auto size = unsigned_value(source_.substr(begin, colon - begin), begin);
        position_ = colon + 1;
        if (size > source_.size() - position_) corrupt("truncated field", begin);
        const auto value = source_.substr(position_, size);
        position_ += size;
        if (commas_) {
            if (position_ == source_.size() || source_[position_++] != ',')
                corrupt("missing legacy field terminator", begin);
        }
        return value;
    }
    std::size_t integer() { const auto at = position_; return unsigned_value(next(), at); }
    bool done() const noexcept { return position_ == source_.size(); }
    std::size_t position() const noexcept { return position_; }
    std::size_t remaining() const noexcept { return source_.size() - position_; }
private:
    std::string_view source_;
    std::size_t position_;
    bool commas_;
};

/* Only the public graph schema is used here. Number payloads are always emitted
 * by encode(), never constructed by the migration tool. Raw graph records avoid
 * eager arithmetic changing stored operation order or approximation boundaries. */
class ExpressionReader {
public:
    ExpressionReader(std::string_view source, Context &context, const Options &options)
        : input_(source, true, old_header.size()), context_(context), options_(options) {}
    std::string finish() {
        const auto root = node(0);
        if (!input_.done()) corrupt("trailing legacy expression data", input_.position());
        std::string graph(graph_header);
        frame(graph, std::to_string(records_.size()));
        for (const auto &record : records_) frame(graph, record);
        frame(graph, std::to_string(root));
        auto value = take(decode(graph, context_));
        return take(encode(value, context_));
    }
private:
    std::size_t record(std::string text) {
        if (records_.size() >= context_.budget().max_output_nodes)
            throw Failure{ErrorCode::ResourceLimit, "migration node budget exhausted", input_.position()};
        records_.push_back(std::move(text));
        return records_.size() - 1;
    }
    std::size_t compound(std::string_view tag, const std::vector<std::string> &metadata,
                         const std::vector<std::size_t> &children) {
        std::string text;
        frame(text, tag);
        for (const auto &field : metadata) frame(text, field);
        frame(text, std::to_string(children.size()));
        for (const auto child : children) frame(text, std::to_string(child));
        return record(std::move(text));
    }
    std::size_t imported(const Expression &value) {
        const auto encoded = take(encode(value, context_));
        Frames graph(encoded, false, graph_header.size());
        const auto count = graph.integer(), base = records_.size();
        for (std::size_t i = 0; i < count; ++i) {
            Frames fields(graph.next(), false);
            const auto tag = fields.next();
            std::string text;
            frame(text, tag);
            if (tag == "N" || tag == "S" || tag == "s") frame(text, fields.next());
            else {
                // Exact mathematical constants use scalar arithmetic and registered calls.
                if (tag == "F") frame(text, fields.next());
                else if (tag != "+" && tag != "-" && tag != "*" && tag != "/" &&
                         tag != "^" && tag != "~" && tag != "C" && tag != "a" && tag != "m")
                    throw Failure{ErrorCode::InternalInvariant, "unexpected constant graph kind"};
                const auto children = fields.integer();
                frame(text, std::to_string(children));
                for (std::size_t j = 0; j < children; ++j)
                    frame(text, std::to_string(base + fields.integer()));
            }
            if (!fields.done()) throw Failure{ErrorCode::InternalInvariant, "unexpected constant metadata"};
            record(std::move(text));
        }
        const auto root = graph.integer();
        if (!graph.done() || !count || root != count - 1)
            throw Failure{ErrorCode::InternalInvariant, "unexpected encoded constant graph"};
        return base + root;
    }
    std::string number_payload(const Expression &value) {
        const auto encoded = take(encode(value, context_));
        Frames graph(encoded, false, graph_header.size());
        if (graph.integer() != 1) throw Failure{ErrorCode::InternalInvariant, "expected number leaf"};
        Frames fields(graph.next(), false);
        if (fields.next() != "N") throw Failure{ErrorCode::InternalInvariant, "expected number payload"};
        auto payload = std::string(fields.next());
        if (!fields.done() || graph.integer() != 0 || !graph.done())
            throw Failure{ErrorCode::InternalInvariant, "unexpected number encoding"};
        return payload;
    }
    Expression integer_field() {
        const auto at = input_.position();
        const auto text = input_.next();
        const std::size_t first = !text.empty() && text.front() == '-' ? 1 : 0;
        if (first == text.size() || (text.size() - first > 1 && text[first] == '0') || text == "-0")
            corrupt("invalid legacy integer", at);
        for (std::size_t i = first; i < text.size(); ++i)
            if (text[i] < '0' || text[i] > '9') corrupt("invalid legacy integer", at);
        return take(exact(text, context_));
    }
    Expression rational_fields() {
        auto numerator = integer_field();
        auto denominator = integer_field();
        const auto properties = denominator.number_properties();
        if (!properties || properties->zero || properties->signbit)
            corrupt("invalid legacy rational denominator", input_.position());
        return take(rational(std::move(numerator), std::move(denominator), context_));
    }
    std::size_t count() {
        const auto n = input_.integer();
        if (n > input_.remaining()) corrupt("invalid legacy child count", input_.position());
        if (n > context_.budget().max_output_nodes)
            throw Failure{ErrorCode::ResourceLimit, "migration node budget exhausted", input_.position()};
        return n;
    }
    bool flag() {
        const auto text = input_.next();
        if (text == "0") return false;
        if (text == "1") return true;
        corrupt("invalid legacy flag", input_.position());
    }
    std::vector<std::size_t> children(std::size_t size, std::size_t depth) {
        std::vector<std::size_t> result;
        result.reserve(size);
        for (std::size_t i = 0; i < size; ++i) result.push_back(node(depth + 1));
        return result;
    }
    std::size_t bound_node(std::string_view name, SymbolDomain domain, std::size_t depth,
                           SymbolDomain expected = SymbolDomain::Complex) {
        bindings_.emplace_back(name, domain);
        const auto body = node(depth + 1, expected);
        bindings_.pop_back();
        return body;
    }
    std::size_t approximate_leaf() {
        const auto text = input_.next();
        std::uint64_t bits = 0;
        const auto parsed = std::from_chars(text.data(), text.data() + text.size(), bits, 16);
        if (text.size() != 16 || parsed.ec != std::errc{} || parsed.ptr != text.data() + text.size())
            corrupt("invalid legacy binary64 bits", input_.position());
        const auto precision = input_.integer();
        double value;
        static_assert(sizeof(value) == sizeof(bits));
        std::memcpy(&value, &bits, sizeof(value));
        if (!std::isfinite(value) || precision == 0 || precision > 15)
            corrupt("invalid legacy binary64 precision or value", input_.position());
        return imported(take(import_binary64(value, static_cast<std::int64_t>(precision), context_)));
    }
    std::size_t function(std::size_t depth) {
        auto name = input_.next();
        const auto size = count();
        constexpr std::string_view names[] = {
            "sin", "cos", "tan", "cot", "sec", "csc", "asin", "acos", "atan",
            "sinh", "cosh", "tanh", "ln", "log", "abs", "sqrt", "exp",
            "lambert_w", "atan2", "infinity", "erf", "ei", "si", "ci", "li",
            "max", "min", "sgn", "floor", "ceil", "round", "real", "imag",
            "conjugate", "complex_abs", "complex_arg", "gamma", "log_gamma",
            "digamma", "beta", "lambert_w_minus_one", "approximate",
            "asinh", "acosh", "atanh", "expm1", "log1p", "erfc"
        };
        if (std::find(std::begin(names), std::end(names), name) == std::end(names))
            corrupt("unknown legacy function", input_.position());
        if (name == "infinity") {
            if (size != 0) corrupt("legacy infinity requires no arguments", input_.position());
            return imported(take(infinity(InfinitySign::Positive, context_)));
        }
        if (name == "approximate") {
            if (size != 2) corrupt("legacy approximate requires two arguments", input_.position());
            const auto argument = node(depth + 1);
            const auto kind = input_.next();
            auto precision = kind == "integer" ? integer_field() :
                kind == "rational" ? rational_fields() :
                throw Failure{ErrorCode::CorruptEncoding, "legacy precision must be an exact integer", input_.position()};
            const auto p = take(numbers::to_int64(precision, context_));
            if (!p || *p < 1 || *p > 15) corrupt("invalid legacy approximation precision", input_.position());
            return compound("A", {std::to_string(*p)}, {argument});
        }
        if (name == "complex_abs") name = "abs";
        else if (name == "complex_arg") name = "arg";
        else if (name == "sgn") name = "sign";
        else if (name == "real") name = "real_part";
        else if (name == "imag") name = "imag_part";
        else if (name == "log" && size == 1) name = "ln";
        const auto builtin = find_function(name);
        if (!builtin) corrupt("unknown legacy function", input_.position());
        const auto info = function_info(*builtin);
        if (size < info->minimum_arity || (info->maximum_arity && size > *info->maximum_arity))
            unsupported("legacy function arity has no Kernel representation", input_.position());
        return compound("F", {std::string(info->name)}, children(size, depth));
    }
    std::size_t symbol_node(std::string_view name, SymbolDomain expected) {
        for (auto binding = bindings_.rbegin(); binding != bindings_.rend(); ++binding)
            if (binding->first == name)
                return imported(take(symbol(name, binding->second, context_)));
        const auto domain = mapped_symbol_domain(name, options_);
        if (expected == SymbolDomain::Value && domain != SymbolDomain::Value)
            unsupported("needs-disambiguation: set/proposition symbol requires an explicit value-symbol declaration mapping", input_.position());
        return imported(take(symbol(name, domain, context_)));
    }
    std::size_t node(std::size_t depth, SymbolDomain expected = SymbolDomain::Complex) {
        if (depth >= context_.budget().max_depth)
            throw Failure{ErrorCode::ResourceLimit, "migration depth budget exhausted", input_.position()};
        const auto at = input_.position();
        const auto kind = input_.next();
        if (kind == "integer") return imported(integer_field());
        if (kind == "rational") return imported(rational_fields());
        if (kind == "approx_binary64") return approximate_leaf();
        if (kind == "symbol") return symbol_node(input_.next(), expected);
        if (kind == "constant") {
            auto name = input_.next();
            if (name == "π") name = "pi";
            if (name != "pi" && name != "e" && name != "phi")
                unsupported("unknown legacy mathematical constant", at);
            return imported(take(scalar::constant(name, context_)));
        }
        if (kind == "add" || kind == "multiply") {
            const auto size = count();
            if (size == 0) corrupt("legacy arithmetic requires at least one operand", at);
            auto values = children(size, depth);
            return compound(kind == "add" ? "a" : "m", {}, values);
        }
        if (kind == "power" || kind == "complex")
            return compound(kind == "power" ? "^" : "C", {}, children(2, depth));
        if (kind == "membership") {
            const auto element = node(depth + 1);
            const auto set = node(depth + 1, SymbolDomain::Value);
            return compound("H", {}, {element, set});
        }
        if (kind == "function") return function(depth);
        if (kind == "call") {
            const auto name = input_.next();
            if (name.empty()) corrupt("empty legacy function name", at);
            const auto size = count();
            const bool general = std::any_of(options_.value_functions.begin(), options_.value_functions.end(),
                [&](const ValueFunction &function) { return function.name == name && function.arity == size; });
            if (expected == SymbolDomain::Value && !general)
                unsupported("needs-disambiguation: set/proposition call requires an explicit value-function declaration mapping", at);
            take(symbolic_function(name, size, general ? SymbolDomain::Value : SymbolDomain::Complex, context_));
            return compound(general ? "u" : "U", {std::string(name), std::to_string(size)}, children(size, depth));
        }
        if (kind == "matrix") {
            const auto rows = input_.integer(), cols = input_.integer();
            if (!rows || !cols || rows > std::numeric_limits<std::size_t>::max() / cols || rows * cols > input_.remaining())
                corrupt("invalid legacy matrix shape", at);
            if (rows * cols > context_.budget().max_output_nodes)
                throw Failure{ErrorCode::ResourceLimit, "migration matrix budget exhausted", at};
            return compound("M", {std::to_string(rows), std::to_string(cols)}, children(rows * cols, depth));
        }
        if (kind == "relation") {
            auto op = input_.next();
            if (op == "neq") op = "ne";
            else if (op == "leq") op = "le";
            else if (op == "geq") op = "ge";
            else if (op != "eq" && op != "lt" && op != "gt") corrupt("invalid legacy relation", at);
            return compound("R", {std::string(op)}, children(2, depth));
        }
        if (kind == "logic") {
            const auto op = input_.next();
            const auto tag = op == "and" ? "&" : op == "or" ? "|" : op == "not" ? "!" : op == "implies" ? ">" : nullptr;
            if (!tag) corrupt("invalid legacy logical operator", at);
            std::vector<std::size_t> operands;
            operands.push_back(node(depth + 1, SymbolDomain::Value));
            if (op != "not") operands.push_back(node(depth + 1, SymbolDomain::Value));
            return compound(tag, {}, operands);
        }
        if (kind == "piecewise") {
            const auto size = count();
            if (!size) corrupt("legacy piecewise requires at least one branch", at);
            if (size > context_.budget().max_output_nodes / 2)
                throw Failure{ErrorCode::ResourceLimit, "migration branch budget exhausted", at};
            std::vector<std::size_t> branches;
            branches.reserve(2 * size + 1);
            for (std::size_t i = 0; i < size; ++i) {
                branches.push_back(node(depth + 1));
                branches.push_back(node(depth + 1, SymbolDomain::Value));
            }
            if (flag()) branches.push_back(node(depth + 1));
            return compound("P", {}, branches);
        }
        if (kind == "sum" || kind == "product" || kind == "integral" || kind == "limit") {
            const auto name_source = input_.next();
            const auto name = std::string(name_source);
            if (name.empty()) corrupt("empty legacy binding variable", at);
            take(symbol(name, context_));
            if (kind == "limit") {
                const auto direction = input_.next();
                if (direction != "both" && direction != "below" && direction != "above")
                    corrupt("invalid legacy limit direction", at);
                const auto point = node(depth + 1);
                const auto body = bound_node(name, SymbolDomain::Complex, depth);
                return compound("T", {name, "real", std::string(direction)}, {body, point});
            }
            if (kind == "integral" && !flag()) {
                if (options_.indefinite_domain == IntegralDomain::Unspecified)
                    unsupported("needs-disambiguation: indefinite Integral requires an explicit real/complex domain and basis; original bytes retained", at);
                const auto body = bound_node(name, SymbolDomain::Complex, depth);
                const auto point = symbol_node(name_source, SymbolDomain::Complex);
                return compound("O", {name, options_.indefinite_domain == IntegralDomain::Real ? "real" : "complex"},
                    {body, point});
            }
            const auto lower = node(depth + 1), upper = node(depth + 1);
            const auto body = bound_node(name, SymbolDomain::Complex, depth);
            return compound(kind == "sum" ? "J" : kind == "product" ? "K" : "I", {name}, {body, lower, upper});
        }
        if (kind == "set") return compound("E", {}, children(count(), depth));
        if (kind == "interval") {
            const auto lower = flag(), upper = flag();
            return compound("L", {lower ? "1" : "0", upper ? "1" : "0"}, children(2, depth));
        }
        if (kind == "quantity") {
            const auto size = count();
            std::vector<std::string> metadata{"", number_payload(take(integer(1, context_))), std::to_string(size)};
            std::set<std::string_view> names;
            for (std::size_t i = 0; i < size; ++i) {
                const auto name = input_.next();
                auto exponent = rational_fields();
                if (name.empty() || !names.insert(name).second || exponent.number_properties()->zero)
                    corrupt("invalid legacy dimension", at);
                metadata.emplace_back(name);
                metadata.push_back(number_payload(exponent));
            }
            return compound("Y", metadata, children(1, depth));
        }
        if (kind == "root_of") {
            if (input_.next().empty()) corrupt("empty legacy root variable", at);
            const auto index = input_.integer(), size = count();
            if (size < 2 || index >= size - 1) corrupt("invalid legacy root identity", at);
            std::vector<std::string> metadata{std::to_string(index), std::to_string(size)};
            for (std::size_t i = 0; i < size; ++i) {
                auto coefficient = rational_fields();
                if (i + 1 == size && coefficient.number_properties()->zero)
                    corrupt("zero legacy leading root coefficient", at);
                metadata.push_back(number_payload(coefficient));
            }
            return compound("B", metadata, {});
        }
        if (kind == "transform") {
            auto type = input_.next();
            if (type == "z") type = "z_transform";
            else if (type != "laplace" && type != "inverse_laplace" &&
                     type != "fourier" && type != "inverse_fourier")
                corrupt("invalid legacy transform type", at);
            const auto name = input_.next();
            if (name.empty()) corrupt("empty legacy transform variable", at);
            const auto target = node(depth + 1);
            const auto body = bound_node(name, SymbolDomain::Complex, depth);
            return compound("t", {std::string(name), std::string(type)}, {body, target});
        }
        if (kind == "quantifier" || kind == "set_builder") {
            const auto type = kind == "quantifier" ? input_.next() : std::string_view{};
            if (kind == "quantifier" && type != "forall" && type != "exists")
                corrupt("invalid legacy quantifier type", at);
            const auto name = input_.next();
            if (name.empty()) corrupt("empty legacy set binding variable", at);
            const auto domain = node(depth + 1, SymbolDomain::Value);
            const auto predicate = bound_node(name, SymbolDomain::Value, depth);
            if (kind == "quantifier")
                return compound("q", {std::string(name), std::string(type)}, {predicate, domain});
            return compound("b", {std::string(name)}, {predicate, domain});
        }
        corrupt("unknown legacy expression kind", at);
    }
    Frames input_;
    Context &context_;
    const Options &options_;
    std::vector<std::string> records_;
    std::vector<std::pair<std::string_view, SymbolDomain>> bindings_;
};

std::string_view trim(std::string_view text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string_view::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n") - first + 1);
}
std::string_view word(std::string_view &text) {
    text = trim(text);
    const auto end = text.find_first_of(" \t\r\n");
    const auto result = text.substr(0, end);
    text = end == std::string_view::npos ? std::string_view{} : trim(text.substr(end));
    return result;
}

std::string assumptions(std::string_view source, Context &context, const Options &options, const FactOrigins &origins) {
    using semantics::Property;
    auto snapshot = take(Assumptions::empty(context));
    struct DerivedFact {
        semantics::Condition condition;
        std::size_t offset;
    };
    std::vector<semantics::Condition> roots;
    std::vector<DerivedFact> derived;
    std::size_t scope = 0, position = 0;
    bool have_scope = false, ended = false;
    const auto flush = [&] {
        if (!derived.empty()) {
            auto local = take(Assumptions::empty(context));
            local = take(local->with_facts(roots, context));
            Context proof_context(context.budget(), context.numerical(), local);
            for (const auto &fact : derived) {
                const auto proof = take(semantics::query(fact.condition, proof_context));
                if (proof.verdict() != semantics::Verdict::Proven || !proof.conditions().empty())
                    unsupported("needs-disambiguation: derived property lacks a retained same-scope proof; original file retained", fact.offset);
            }
        }
        snapshot = take(snapshot->with_facts(std::move(roots), context));
        roots.clear();
        derived.clear();
    };
    while (position < source.size()) {
        const auto at = position, end = source.find('\n', position);
        auto line = source.substr(position, end == std::string_view::npos ? source.size() - position : end - position);
        position = end == std::string_view::npos ? source.size() : end + 1;
        line = trim(line);
        if (line.empty()) continue;
        if (ended) corrupt("data after legacy END", at);
        const auto kind = word(line);
        if (kind == "END") {
            if (!line.empty() || !have_scope) corrupt("invalid legacy END", at);
            ended = true;
            continue;
        }
        if (kind == "SCOPE") {
            const auto index = unsigned_value(word(line), at);
            if (!line.empty() || index != scope) corrupt("legacy scopes must be sequential from zero", at);
            if (have_scope) { flush(); snapshot = take(snapshot->push_scope(context)); }
            have_scope = true;
            ++scope;
            continue;
        }
        if (!have_scope) corrupt("legacy assumption before SCOPE", at);
        if (kind == "RELATION" || kind == "CONDITIONAL" || kind == "PERIODIC" ||
            kind == "CONTINUOUS" || kind == "DIFFERENTIABLE" || kind == "MONOTONICITY")
            unsupported("legacy display-only assumption cannot recover expression identity or precision; original file retained", at);
        const auto name = word(line), value = word(line);
        if (name.empty()) corrupt("missing legacy assumption symbol", at);
        Property property = Property::Defined;
        if (kind == "DOMAIN") {
            if (value == "Complex") property = Property::Complex;
            else if (value == "Real") property = Property::Real;
            else if (value == "Algebraic") property = Property::Algebraic;
            else if (value == "Rational") property = Property::Rational;
            else if (value == "Integer") property = Property::Integer;
            else if (value == "Natural") property = Property::Natural;
            else if (value == "PositiveInt") property = Property::PositiveInteger;
            else corrupt("unknown legacy domain", at);
        } else if (kind == "SIGN") {
            if (value == "Positive") property = Property::Positive;
            else if (value == "Negative") property = Property::Negative;
            else if (value == "NonNegative") property = Property::Nonnegative;
            else if (value == "NonPositive") property = Property::Nonpositive;
            else if (value == "Zero") property = Property::Zero;
            else if (value == "NonZero") property = Property::Nonzero;
            else corrupt("unknown legacy sign", at);
        } else if (kind == "FINITENESS") {
            if (value == "Finite") property = Property::Finite;
            else if (value == "Divergent") property = Property::Divergent;
            else corrupt("unknown legacy finiteness", at);
        } else if (kind == "TRANSCENDENTAL") {
            if (!value.empty()) corrupt("trailing transcendental declaration fields", at);
            property = Property::Transcendental;
        } else if (kind == "DEFINITENESS") {
            if (value == "PositiveDefinite") property = Property::PositiveDefinite;
            else if (value == "PositiveSemiDefinite") property = Property::PositiveSemidefinite;
            else if (value == "NegativeDefinite") property = Property::NegativeDefinite;
            else if (value == "NegativeSemiDefinite") property = Property::NegativeSemidefinite;
            else if (value == "Indefinite") property = Property::Indefinite;
            else corrupt("unknown legacy definiteness", at);
        } else if (kind == "PARITY") {
            if (value == "Even") property = Property::Even;
            else if (value == "Odd") property = Property::Odd;
            else corrupt("unknown legacy parity", at);
        } else if (kind == "BOUNDED") {
            if (value == "Bounded") property = Property::Bounded;
            else if (value == "Unbounded") property = Property::Unbounded;
            else corrupt("unknown legacy boundedness", at);
            if (!line.empty()) {
                if (value == "Unbounded") corrupt("only legacy Bounded may carry an interval", at);
                unsupported("legacy interval display cannot recover expression identity or precision; original file retained", at);
            }
        } else corrupt("unknown legacy assumption record", at);
        if (!line.empty()) corrupt("trailing legacy assumption fields", at);
        const auto origin = fact_origin(scope - 1, name, property, options, origins);
        if (origin == Origin::Unspecified)
            unsupported("needs-disambiguation: legacy property origin is unknown; select declared, derived, or finite-derived with a basis; original file retained", at);
        if (origin == Origin::FiniteDerived && property != Property::Bounded)
            unsupported("needs-disambiguation: finite-derived origin applies only to legacy Bounded; original file retained", at);
        if (origin != Origin::FiniteDerived) {
            semantics::Condition condition{take(symbol(name, mapped_symbol_domain(name, options), context)), property, true};
            if (origin == Origin::Declared) {
                // The old declaration was restricted to real transcendental values.
                if (property == Property::Transcendental)
                    roots.push_back({condition.subject, Property::Real, true});
                roots.push_back(std::move(condition));
            } else derived.push_back({std::move(condition), at});
        }
    }
    if (!ended) corrupt("missing legacy END", source.size());
    flush();
    return take(snapshot->encode(context));
}

std::string envelope(std::string_view source, std::string_view name, Context &context, const Options &options) {
    if (source.size() > context.budget().max_input_bytes || name.size() > context.budget().max_input_bytes ||
        options.basis.size() > context.budget().max_input_bytes)
        throw Failure{ErrorCode::ResourceLimit, "migration input byte budget exhausted"};
    if (options.indefinite_domain != IntegralDomain::Unspecified &&
        options.indefinite_domain != IntegralDomain::Real && options.indefinite_domain != IntegralDomain::Complex)
        unsupported("invalid indefinite Integral migration domain");
    if ((options.indefinite_domain != IntegralDomain::Unspecified || !options.value_symbols.empty() ||
         !options.value_functions.empty() || options.property_origin != Origin::Unspecified ||
         options.bounded_origin != Origin::Unspecified || !options.fact_origins.empty()) && trim(options.basis).empty())
        unsupported("migration semantic choices require an explicit nonempty basis");
    if (origin_name(options.property_origin).empty() || origin_name(options.bounded_origin).empty() ||
        options.property_origin == Origin::FiniteDerived)
        unsupported("invalid default property origin");
    std::set<std::string_view> symbols;
    std::set<std::pair<std::string_view, std::size_t>> functions;
    std::size_t declaration_bytes = 0;
    const auto charge = [&](std::string_view declaration) {
        if (declaration.size() > context.budget().max_input_bytes - declaration_bytes)
            throw Failure{ErrorCode::ResourceLimit, "migration declaration byte budget exhausted"};
        declaration_bytes += declaration.size();
    };
    for (const auto symbol : options.value_symbols) {
        charge(symbol);
        if (!symbols.insert(symbol).second) unsupported("duplicate value-symbol declaration mapping");
    }
    for (const auto &function : options.value_functions) {
        charge(function.name);
        if (function.name.empty() || !functions.emplace(function.name, function.arity).second)
            unsupported("invalid or duplicate value-function declaration mapping");
    }
    FactOrigins origins;
    for (const auto &choice : options.fact_origins) {
        const auto property = semantics::property_name(choice.property), origin = origin_name(choice.origin);
        charge(choice.symbol);
        charge(property);
        charge(origin);
        if (choice.symbol.empty() || property.empty() || origin.empty() || choice.origin == Origin::Unspecified ||
            (choice.origin == Origin::FiniteDerived && choice.property != semantics::Property::Bounded) ||
            !origins.emplace(std::make_tuple(choice.scope, choice.symbol, choice.property), choice.origin).second)
            unsupported("invalid or duplicate property-origin mapping");
    }
    const bool expression = source.substr(0, old_header.size()) == old_header;
    auto payload = expression ? ExpressionReader(source, context, options).finish() : assumptions(source, context, options, origins);
    // Check the modern public decoder before publishing any bytes.
    if (expression) take(decode(payload, context));
    else take(Assumptions::decode(payload, context));
    std::string result(envelope_header);
    frame(result, expression ? "LMCAS_EXPR/1" : "LMCAS-SCOPE/unversioned");
    frame(result, name);
    frame(result, source);
    frame(result, expression ? "expression" : "assumptions");
    frame(result, payload);
    frame(result, expression ? expression_notes : assumption_notes);
    frame(result, options.indefinite_domain == IntegralDomain::Unspecified ? "unspecified" :
        options.indefinite_domain == IntegralDomain::Real ? "real" : "complex");
    frame(result, options.basis);
    std::string declarations;
    frame(declarations, std::to_string(options.value_symbols.size()));
    for (const auto symbol : options.value_symbols) frame(declarations, symbol);
    frame(result, declarations);
    declarations.clear();
    frame(declarations, std::to_string(options.value_functions.size()));
    for (const auto &function : options.value_functions) {
        frame(declarations, function.name);
        frame(declarations, std::to_string(function.arity));
    }
    frame(result, declarations);
    frame(result, origin_name(options.property_origin));
    frame(result, origin_name(options.bounded_origin));
    declarations.clear();
    frame(declarations, std::to_string(options.fact_origins.size()));
    for (const auto &choice : options.fact_origins) {
        frame(declarations, std::to_string(choice.scope));
        frame(declarations, choice.symbol);
        frame(declarations, semantics::property_name(choice.property));
        frame(declarations, origin_name(choice.origin));
    }
    frame(result, declarations);
    return result;
}

template<class F> Outcome<std::string> guarded(F &&function) {
    try { return function(); }
    catch (const Failure &failure) { return failure; }
    catch (const std::bad_alloc &) { return Failure{ErrorCode::AllocationFailure, "migration allocation failed"}; }
    catch (const std::length_error &) { return Failure{ErrorCode::ResourceLimit, "migration storage limit exceeded"}; }
}
} // namespace

Outcome<std::string> migrate(std::string_view source, std::string_view source_name, Context &context, const Options &options) {
    return guarded([&] { return envelope(source, source_name, context, options); });
}
Outcome<std::string> extract(std::string_view source, Context &context) {
    return guarded([&]() -> std::string {
        if (source.substr(0, envelope_header.size()) != envelope_header)
            corrupt("unknown migration envelope version");
        Frames fields(source, false, envelope_header.size());
        const auto format = fields.next(), name = fields.next(), original = fields.next();
        const auto kind = fields.next(), payload = fields.next(), notes = fields.next();
        const auto domain = fields.next(), basis = fields.next();
        Options options;
        if (domain == "real") options.indefinite_domain = IntegralDomain::Real;
        else if (domain == "complex") options.indefinite_domain = IntegralDomain::Complex;
        else if (domain != "unspecified") corrupt("invalid migration domain provenance");
        options.basis = basis;
        Frames symbols(fields.next(), false), functions(fields.next(), false);
        const auto symbol_count = symbols.integer(), function_count = functions.integer();
        if (symbol_count > symbols.remaining() || function_count > functions.remaining())
            corrupt("invalid migration declaration count");
        for (std::size_t i = 0; i < symbol_count; ++i) options.value_symbols.push_back(symbols.next());
        for (std::size_t i = 0; i < function_count; ++i) {
            const auto name = functions.next();
            options.value_functions.push_back({name, functions.integer()});
        }
        if (!symbols.done() || !functions.done()) corrupt("trailing migration declaration data");
        options.property_origin = parse_origin(fields.next());
        options.bounded_origin = parse_origin(fields.next());
        Frames origins(fields.next(), false);
        const auto origin_count = origins.integer();
        if (origin_count > origins.remaining()) corrupt("invalid migration property-origin count");
        for (std::size_t i = 0; i < origin_count; ++i) {
            const auto scope = origins.integer();
            const auto symbol = origins.next(), name = origins.next();
            const auto property = semantics::property_from_name(name);
            if (!property || semantics::property_name(*property) != name)
                corrupt("invalid migration property name");
            options.fact_origins.push_back({scope, symbol, *property, parse_origin(origins.next())});
        }
        if (!origins.done()) corrupt("trailing migration property-origin data");
        if (!fields.done()) corrupt("trailing migration envelope data", fields.position());
        const bool expression = original.substr(0, old_header.size()) == old_header;
        if (format != (expression ? "LMCAS_EXPR/1" : "LMCAS-SCOPE/unversioned") ||
            kind != (expression ? "expression" : "assumptions") ||
            notes != (expression ? expression_notes : assumption_notes))
            corrupt("inconsistent migration provenance");
        if (envelope(original, name, context, options) != source)
            corrupt("migration payload differs from its source provenance");
        return std::string(payload);
    });
}
} // namespace lmcas::migration
