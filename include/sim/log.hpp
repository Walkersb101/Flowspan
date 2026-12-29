#pragma once

#include <spdlog/sinks/stdout_color_sinks.h>
#include <spdlog/spdlog.h>

#include <algorithm>
#include <cctype>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>

namespace sim::log {

using Level = spdlog::level::level_enum;

inline std::shared_ptr<spdlog::logger> default_logger() {
  static auto logger = [] {
    auto existing = spdlog::get("flowspan");
    if (existing) return existing;
    auto created = spdlog::stderr_color_mt("flowspan");
    created->set_pattern("[%H:%M:%S.%e] [%^%l%$] %v");
    created->set_level(Level::info);
    return created;
  }();
  return logger;
}

inline void set_level(Level level) { default_logger()->set_level(level); }

inline Level level() { return default_logger()->level(); }

inline Level parse_level(std::string_view name) {
  std::string lower(name);
  std::ranges::transform(lower, lower.begin(), [](unsigned char ch) {
    return static_cast<char>(std::tolower(ch));
  });
  if (lower == "trace") return Level::trace;
  if (lower == "debug") return Level::debug;
  if (lower == "info") return Level::info;
  if (lower == "warn" || lower == "warning") return Level::warn;
  if (lower == "err" || lower == "error") return Level::err;
  if (lower == "critical") return Level::critical;
  if (lower == "off") return Level::off;
  throw std::invalid_argument("Unknown log level: " + std::string(name));
}

inline void set_level(std::string_view name) { set_level(parse_level(name)); }

}  // namespace sim::log

#define FLOWSPAN_LOG_TRACE(...) \
  SPDLOG_LOGGER_TRACE(::sim::log::default_logger(), __VA_ARGS__)
#define FLOWSPAN_LOG_DEBUG(...) \
  SPDLOG_LOGGER_DEBUG(::sim::log::default_logger(), __VA_ARGS__)
#define FLOWSPAN_LOG_INFO(...) \
  SPDLOG_LOGGER_INFO(::sim::log::default_logger(), __VA_ARGS__)
#define FLOWSPAN_LOG_WARN(...) \
  SPDLOG_LOGGER_WARN(::sim::log::default_logger(), __VA_ARGS__)
#define FLOWSPAN_LOG_ERROR(...) \
  SPDLOG_LOGGER_ERROR(::sim::log::default_logger(), __VA_ARGS__)
