#pragma once

#include <string_view>

namespace lmcas_cli {
bool known_command(std::string_view mode);
int help(std::string_view mode);
int usage(std::string_view mode, std::string_view detail = {}, std::string_view token = {});
} // namespace lmcas_cli
