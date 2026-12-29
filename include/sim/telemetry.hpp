#pragma once

#ifndef FLOWSPAN_ENABLE_TELEMETRY
#define FLOWSPAN_ENABLE_TELEMETRY 1
#endif

#include <array>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

namespace sim::telemetry {

using MetricValue =
    std::variant<double, std::int64_t, std::uint64_t, bool, std::string_view>;

struct MetricField {
  std::string_view name;
  MetricValue value;
};

struct ProcessSnapshot {
  double rss_gib{0.0};
  double host_mem_total_gib{0.0};
  double host_mem_avail_gib{0.0};
};

class TelemetrySink {
 public:
  virtual ~TelemetrySink() = default;
  virtual void emit(std::string_view event_type, double t_s,
                    std::span<const MetricField> fields) = 0;
};

namespace detail {

inline void append_json_string(std::string& out, std::string_view text) {
  static constexpr char kHex[] = "0123456789abcdef";
  out.push_back('"');
  for (unsigned char ch : text) {
    switch (ch) {
      case '"':
        out.append("\\\"");
        break;
      case '\\':
        out.append("\\\\");
        break;
      case '\b':
        out.append("\\b");
        break;
      case '\f':
        out.append("\\f");
        break;
      case '\n':
        out.append("\\n");
        break;
      case '\r':
        out.append("\\r");
        break;
      case '\t':
        out.append("\\t");
        break;
      default:
        if (ch < 0x20) {
          out.append("\\u00");
          out.push_back(kHex[(ch >> 4) & 0x0F]);
          out.push_back(kHex[ch & 0x0F]);
        } else {
          out.push_back(static_cast<char>(ch));
        }
        break;
    }
  }
  out.push_back('"');
}

inline void append_json_double(std::string& out, double value) {
  if (!std::isfinite(value)) {
    out.append("null");
    return;
  }
  std::array<char, 64> buf{};
  auto [ptr, ec] = std::to_chars(buf.data(), buf.data() + buf.size(), value);
  if (ec != std::errc{}) {
    out.append("null");
    return;
  }
  out.append(buf.data(), static_cast<std::size_t>(ptr - buf.data()));
}

inline void append_json_value(std::string& out, const MetricValue& value) {
  std::visit(
      [&](const auto& v) {
        using T = std::decay_t<decltype(v)>;
        if constexpr (std::is_same_v<T, double>) {
          append_json_double(out, v);
        } else if constexpr (std::is_same_v<T, std::int64_t> ||
                             std::is_same_v<T, std::uint64_t>) {
          std::array<char, 32> buf{};
          auto [ptr, ec] =
              std::to_chars(buf.data(), buf.data() + buf.size(), v);
          if (ec == std::errc{}) {
            out.append(buf.data(), static_cast<std::size_t>(ptr - buf.data()));
          } else {
            out.append("null");
          }
        } else if constexpr (std::is_same_v<T, bool>) {
          out.append(v ? "true" : "false");
        } else if constexpr (std::is_same_v<T, std::string_view>) {
          append_json_string(out, v);
        }
      },
      value);
}

struct SinkEntry {
  std::uint64_t id{0};
  std::shared_ptr<TelemetrySink> sink;
};

inline std::mutex& sink_mutex() {
  static std::mutex mutex;
  return mutex;
}

inline std::vector<SinkEntry>& sink_stack() {
  static std::vector<SinkEntry> stack;
  return stack;
}

inline std::uint64_t& next_sink_id() noexcept {
  static std::uint64_t next_id = 1;
  return next_id;
}

inline std::atomic<bool>& active_flag() noexcept {
  static std::atomic<bool> active{false};
  return active;
}

inline void update_active_flag_locked() noexcept {
  const auto& stack = sink_stack();
  const bool has_sink = !stack.empty() && stack.back().sink != nullptr;
  active_flag().store(has_sink, std::memory_order_release);
}

inline std::chrono::steady_clock::time_point epoch() noexcept {
  static const auto start = std::chrono::steady_clock::now();
  return start;
}

template <typename MakeFieldsFn>
inline void emit_snapshot(std::string_view event_type,
                          MakeFieldsFn&& make_fields) {
  std::shared_ptr<TelemetrySink> sink;
  {
    std::lock_guard<std::mutex> lock(sink_mutex());
    const auto& stack = sink_stack();
    if (!stack.empty()) {
      sink = stack.back().sink;
    }
  }
  if (!sink) return;
  const double t_s =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - epoch())
          .count();
  const auto fields = std::forward<MakeFieldsFn>(make_fields)();
  sink->emit(event_type, t_s, std::span<const MetricField>(fields));
}

}  // namespace detail

class JsonlTelemetrySink final : public TelemetrySink {
 public:
  explicit JsonlTelemetrySink(const std::filesystem::path& path,
                              bool append = false)
      : out_(path, std::ios::out | std::ios::binary |
                       (append ? std::ios::app : std::ios::trunc)) {
    if (!out_.is_open() || !out_.good()) {
      throw std::runtime_error("Failed to open telemetry JSONL file: " +
                               path.string());
    }
  }

  void emit(std::string_view event_type, double t_s,
            std::span<const MetricField> fields) override {
    std::string line;
    line.reserve(128 + fields.size() * 32);
    line.append("{\"event\":");
    detail::append_json_string(line, event_type);
    line.append(",\"t_s\":");
    detail::append_json_double(line, t_s);
    line.append(",\"fields\":{");
    for (std::size_t i = 0; i < fields.size(); ++i) {
      if (i > 0) line.push_back(',');
      detail::append_json_string(line, fields[i].name);
      line.push_back(':');
      detail::append_json_value(line, fields[i].value);
    }
    line.append("}}\n");

    std::lock_guard<std::mutex> lock(write_mutex_);
    out_.write(line.data(), static_cast<std::streamsize>(line.size()));
    out_.flush();
    if (!out_.good()) {
      throw std::runtime_error("Failed to write telemetry JSONL event");
    }
  }

  void flush() {
    std::lock_guard<std::mutex> lock(write_mutex_);
    out_.flush();
    if (!out_.good()) {
      throw std::runtime_error("Failed to flush telemetry JSONL stream");
    }
  }

 private:
  std::mutex write_mutex_;
  std::ofstream out_;
};

#if FLOWSPAN_ENABLE_TELEMETRY

inline bool is_active() noexcept {
  return detail::active_flag().load(std::memory_order_acquire);
}

inline std::shared_ptr<TelemetrySink> current_sink() {
  std::lock_guard<std::mutex> lock(detail::sink_mutex());
  const auto& stack = detail::sink_stack();
  return stack.empty() ? nullptr : stack.back().sink;
}

inline std::shared_ptr<TelemetrySink> exchange_sink(
    std::shared_ptr<TelemetrySink> next) {
  std::lock_guard<std::mutex> lock(detail::sink_mutex());
  auto& stack = detail::sink_stack();
  std::shared_ptr<TelemetrySink> prev;
  if (stack.empty()) {
    if (next) {
      stack.push_back(
          detail::SinkEntry{detail::next_sink_id()++, std::move(next)});
    }
  } else {
    prev = std::move(stack.back().sink);
    if (next) {
      stack.back().sink = std::move(next);
    } else {
      stack.pop_back();
    }
  }
  detail::update_active_flag_locked();
  return prev;
}

template <typename MakeFieldsFn>
inline void emit_if_active(std::string_view event_type,
                           MakeFieldsFn&& make_fields) {
  if (!is_active()) return;
  detail::emit_snapshot(event_type, std::forward<MakeFieldsFn>(make_fields));
}

class ScopedTelemetrySink {
 public:
  explicit ScopedTelemetrySink(std::shared_ptr<TelemetrySink> sink) {
    std::lock_guard<std::mutex> lock(detail::sink_mutex());
    id_ = detail::next_sink_id()++;
    detail::sink_stack().push_back(detail::SinkEntry{id_, std::move(sink)});
    detail::update_active_flag_locked();
    engaged_ = true;
  }

  ScopedTelemetrySink(const ScopedTelemetrySink&) = delete;
  ScopedTelemetrySink& operator=(const ScopedTelemetrySink&) = delete;

  ScopedTelemetrySink(ScopedTelemetrySink&& other) noexcept
      : id_(std::exchange(other.id_, 0)),
        engaged_(std::exchange(other.engaged_, false)) {}

  ScopedTelemetrySink& operator=(ScopedTelemetrySink&&) = delete;

  ~ScopedTelemetrySink() {
    if (!engaged_) return;
    std::shared_ptr<TelemetrySink> removed;
    {
      std::lock_guard<std::mutex> lock(detail::sink_mutex());
      auto& stack = detail::sink_stack();
      for (auto it = stack.end(); it != stack.begin();) {
        --it;
        if (it->id == id_) {
          removed = std::move(it->sink);
          stack.erase(it);
          break;
        }
      }
      detail::update_active_flag_locked();
    }
    // Destroy `removed` after releasing sink_mutex so a custom sink destructor
    // can safely inspect telemetry state without deadlocking.
  }

 private:
  std::uint64_t id_{0};
  bool engaged_{false};
};

#define FLOWSPAN_TELEMETRY_EMIT(event_type, ...)                          \
  do {                                                                    \
    if (::sim::telemetry::is_active()) {                                  \
      ::sim::telemetry::detail::emit_snapshot((event_type), __VA_ARGS__); \
    }                                                                     \
  } while (0)

#else

constexpr bool is_active() noexcept { return false; }

inline std::shared_ptr<TelemetrySink> current_sink() noexcept {
  return nullptr;
}

inline std::shared_ptr<TelemetrySink> exchange_sink(
    std::shared_ptr<TelemetrySink>) noexcept {
  return nullptr;
}

template <typename MakeFieldsFn>
inline void emit_if_active(std::string_view, MakeFieldsFn&&) noexcept {}

class ScopedTelemetrySink {
 public:
  explicit ScopedTelemetrySink(std::shared_ptr<TelemetrySink>) noexcept {}
  ScopedTelemetrySink(const ScopedTelemetrySink&) = delete;
  ScopedTelemetrySink& operator=(const ScopedTelemetrySink&) = delete;
  ScopedTelemetrySink(ScopedTelemetrySink&&) noexcept = default;
  ScopedTelemetrySink& operator=(ScopedTelemetrySink&&) = delete;
  ~ScopedTelemetrySink() = default;
};

#define FLOWSPAN_TELEMETRY_EMIT(event_type, ...) ((void)0)

#endif

inline std::optional<ProcessSnapshot> sample_process_snapshot() {
#ifdef __linux__
  constexpr double kKiBToGiB = 1.0 / (1024.0 * 1024.0);
  auto read_kib_field = [](const char* path,
                           std::string_view key) -> std::optional<double> {
    std::ifstream in(path);
    if (!in.is_open()) return std::nullopt;
    std::string line;
    while (std::getline(in, line)) {
      if (!line.starts_with(key)) continue;
      std::string_view rest(line);
      rest.remove_prefix(key.size());
      while (!rest.empty() && (rest.front() == ' ' || rest.front() == '\t')) {
        rest.remove_prefix(1);
      }
      std::uint64_t kib = 0;
      auto [ptr, ec] =
          std::from_chars(rest.data(), rest.data() + rest.size(), kib);
      if (ec == std::errc{}) {
        return static_cast<double>(kib) * kKiBToGiB;
      }
      return std::nullopt;
    }
    return std::nullopt;
  };

  ProcessSnapshot snap{};
  bool any = false;
  if (auto rss = read_kib_field("/proc/self/status", "VmRSS:")) {
    snap.rss_gib = *rss;
    any = true;
  }
  if (auto total = read_kib_field("/proc/meminfo", "MemTotal:")) {
    snap.host_mem_total_gib = *total;
    any = true;
  }
  if (auto avail = read_kib_field("/proc/meminfo", "MemAvailable:")) {
    snap.host_mem_avail_gib = *avail;
    any = true;
  }
  if (!any) return std::nullopt;
  return snap;
#else
  return std::nullopt;
#endif
}

}  // namespace sim::telemetry
