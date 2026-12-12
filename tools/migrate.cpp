#include "offline_migration.hpp"

#include <charconv>
#include <cstdio>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>

namespace {
const char *code_name(lmcas::ErrorCode code) {
    using lmcas::ErrorCode;
    switch (code) {
    case ErrorCode::InvalidArgument: return "InvalidArgument";
    case ErrorCode::Domain: return "Domain";
    case ErrorCode::ResourceLimit: return "ResourceLimit";
    case ErrorCode::AllocationFailure: return "AllocationFailure";
    case ErrorCode::Cancelled: return "Cancelled";
    case ErrorCode::WrongThread: return "WrongThread";
    case ErrorCode::UnknownName: return "UnknownName";
    case ErrorCode::CorruptEncoding: return "CorruptEncoding";
    case ErrorCode::NumericalRange: return "NumericalRange";
    case ErrorCode::Nonconvergence: return "Nonconvergence";
    case ErrorCode::ConflictingRules: return "ConflictingRules";
    case ErrorCode::InternalInvariant: return "InternalInvariant";
    case ErrorCode::InvalidPatternVariables: return "InvalidPatternVariables";
    }
    return "UnknownError";
}

/* An exclusively created sibling is linked into place only after close succeeds.
 * Hard-link publication never replaces an existing destination, even in a race.
 * Filesystems without hard-link support fail without changing either input. */
bool publish(const std::filesystem::path &destination, const std::string &bytes) {
    auto temporary = destination;
    temporary += ".migration-tmp";
#ifdef _WIN32
    auto *file = _wfopen(temporary.c_str(), L"wbx");
#else
    auto *file = std::fopen(temporary.c_str(), "wbx");
#endif
    if (!file) {
        std::fprintf(stderr, "IOError: cannot exclusively create temporary output\n");
        return false;
    }
    const bool written = std::fwrite(bytes.data(), 1, bytes.size(), file) == bytes.size();
    const bool closed = std::fclose(file) == 0;
    std::error_code error;
    if (written && closed) std::filesystem::create_hard_link(temporary, destination, error);
    const bool published = written && closed && !error;
    std::error_code cleanup;
    std::filesystem::remove(temporary, cleanup);
    if (!published) std::fprintf(stderr, "IOError: output not published (write failure, existing destination, or unsupported filesystem)\n");
    else if (cleanup) std::fprintf(stderr, "warning: output published; temporary hard link could not be removed\n");
    return published;
}
}

int main(int argc, char **argv) {
    const auto usage = [] {
        std::fprintf(stderr,
            "usage: lmcas_migrate [OPTIONS] INPUT OUTPUT\n"
            "       lmcas_migrate [OPTIONS] --batch OUTPUT_DIRECTORY INPUT...\n"
            "       lmcas_migrate --extract INPUT OUTPUT\n"
            "OPTIONS: --indefinite-domain real|complex --basis TEXT\n"
            "         --value-symbol NAME --value-function NAME ARITY\n"
            "         --property-origin declared|derived\n"
            "         --bounded-origin declared|derived|finite-derived\n"
            "         --fact-origin SCOPE SYMBOL PROPERTY declared|derived|finite-derived\n");
        return 2;
    };
    const auto origin_argument = [](std::string_view text) {
        using lmcas::migration::Origin;
        if (text == "declared") return Origin::Declared;
        if (text == "derived") return Origin::Derived;
        if (text == "finite-derived") return Origin::FiniteDerived;
        return Origin::Unspecified;
    };
    const auto unsigned_argument = [](std::string_view text, std::size_t &value) {
        if (text.empty() || (text.size() > 1 && text.front() == '0')) return false;
        const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
        return parsed.ec == std::errc{} && parsed.ptr == text.data() + text.size();
    };
    try {
        bool extract = false, literal = false, semantic_options = false;
        std::string_view batch_directory;
        lmcas::migration::Options options;
        std::vector<std::string_view> paths;
        for (int i = 1; i < argc; ++i) {
            const std::string_view argument(argv[i]);
            if (!literal && argument == "--") { literal = true; continue; }
            if (literal || argument.substr(0, 2) != "--") { paths.push_back(argument); continue; }
            if (argument == "--extract") {
                if (extract) return usage();
                extract = true;
            } else if (argument == "--batch") {
                if (!batch_directory.empty() || ++i == argc) return usage();
                batch_directory = argv[i];
                if (batch_directory.empty()) return usage();
            } else if (argument == "--indefinite-domain") {
                if (options.indefinite_domain != lmcas::migration::IntegralDomain::Unspecified || ++i == argc)
                    return usage();
                const std::string_view domain(argv[i]);
                if (domain == "real") options.indefinite_domain = lmcas::migration::IntegralDomain::Real;
                else if (domain == "complex") options.indefinite_domain = lmcas::migration::IntegralDomain::Complex;
                else return usage();
                semantic_options = true;
            } else if (argument == "--basis") {
                if (!options.basis.empty() || ++i == argc) return usage();
                options.basis = argv[i];
                semantic_options = true;
            } else if (argument == "--value-symbol") {
                if (++i == argc) return usage();
                options.value_symbols.push_back(argv[i]);
                semantic_options = true;
            } else if (argument == "--value-function") {
                if (i + 2 >= argc) return usage();
                const std::string_view name(argv[++i]), text(argv[++i]);
                std::size_t arity = 0;
                if (!unsigned_argument(text, arity)) return usage();
                options.value_functions.push_back({name, arity});
                semantic_options = true;
            } else if (argument == "--property-origin" || argument == "--bounded-origin") {
                auto &choice = argument == "--property-origin" ? options.property_origin : options.bounded_origin;
                if (choice != lmcas::migration::Origin::Unspecified || ++i == argc) return usage();
                choice = origin_argument(argv[i]);
                if (choice == lmcas::migration::Origin::Unspecified ||
                    (argument == "--property-origin" && choice == lmcas::migration::Origin::FiniteDerived))
                    return usage();
                semantic_options = true;
            } else if (argument == "--fact-origin") {
                if (i + 4 >= argc) return usage();
                const std::string_view scope_text(argv[++i]), symbol(argv[++i]), property_text(argv[++i]), origin_text(argv[++i]);
                std::size_t scope = 0;
                const auto property = lmcas::semantics::property_from_name(property_text);
                const auto origin = origin_argument(origin_text);
                if (!unsigned_argument(scope_text, scope) || !property || origin == lmcas::migration::Origin::Unspecified)
                    return usage();
                options.fact_origins.push_back({scope, symbol, *property, origin});
                semantic_options = true;
            } else return usage();
        }
        const bool batch = !batch_directory.empty();
        if ((extract && (batch || semantic_options)) || (batch ? paths.empty() : paths.size() != 2))
            return usage();
        if (batch && !std::filesystem::is_directory(std::filesystem::path(batch_directory))) {
            std::fprintf(stderr, "IOError: batch output directory must already exist\n");
            return 3;
        }
        struct Pending { std::filesystem::path path; std::string bytes; };
        std::vector<Pending> pending;
        const auto count = batch ? paths.size() : 1;
        pending.reserve(count);
        std::set<std::filesystem::path> destinations;
        for (std::size_t i = 0; i < count; ++i) {
            const std::filesystem::path input_name(paths[i]);
            auto output_name = batch ? std::filesystem::path(batch_directory) / input_name.filename()
                                     : std::filesystem::path(paths[1]);
            if (batch) output_name += ".migration";
            if (!destinations.insert(output_name).second || std::filesystem::exists(output_name)) {
                std::fprintf(stderr, "IOError: output already exists or batch output names collide\n");
                return 3;
            }
            std::ifstream input(input_name, std::ios::binary | std::ios::ate);
            if (!input) {
                std::fprintf(stderr, "IOError: cannot open input\n");
                return 3;
            }
            const auto length = input.tellg();
            if (length < 0) {
                std::fprintf(stderr, "IOError: cannot determine input size\n");
                return 3;
            }
            const auto size = static_cast<std::uintmax_t>(length);
            std::string source;
            if (size > std::numeric_limits<std::size_t>::max() ||
                size > source.max_size() ||
                size > static_cast<std::uintmax_t>(std::numeric_limits<std::streamsize>::max())) {
                std::fprintf(stderr, "ResourceLimit: migration file exceeds storage range\n");
                return 1;
            }
            source.resize(static_cast<std::size_t>(size));
            input.seekg(0);
            if (!input.read(source.data(), static_cast<std::streamsize>(source.size()))) {
                std::fprintf(stderr, "IOError: cannot read complete input\n");
                return 3;
            }
            lmcas::Context context;
            auto result = extract ? lmcas::migration::extract(source, context) :
                lmcas::migration::migrate(source, paths[i], context, options);
            if (!result) {
                const auto &error = result.error();
                std::fprintf(stderr, "%s: %s at byte %zu: %s\n",
                    paths[i].data(), code_name(error.code), error.offset, error.message);
                return 1;
            }
            pending.push_back({std::move(output_name), std::move(result).value()});
        }
        // Validate every selected source before publishing the first batch output.
        for (const auto &output : pending)
            if (!publish(output.path, output.bytes)) return 3;
        return 0;
    } catch (const std::bad_alloc &) {
        std::fprintf(stderr, "AllocationFailure: migration allocation failed\n");
        return 1;
    } catch (const std::length_error &) {
        std::fprintf(stderr, "ResourceLimit: migration storage size exceeded\n");
        return 1;
    } catch (const std::exception &error) {
        std::fprintf(stderr, "IOError: %s\n", error.what());
        return 3;
    }
}
