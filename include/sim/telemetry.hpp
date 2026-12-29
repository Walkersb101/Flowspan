#pragma once

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <locale>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <variant>
#include <vector>

#if defined(__unix__) || defined(__APPLE__)
#include <sys/resource.h>
#endif

namespace sim::telemetry {

// Snapshot of process and Linux host memory/blocking/I/O counters used to
// diagnose solver bottlenecks, OpenMP barrier stalls, and swap thrashing.
struct ProcessSnapshot {
  double rss_gib = 0.0;
  double hwm_gib = 0.0;
  double vmsize_gib = 0.0;
  double swap_gib = 0.0;
  long long os_threads = 0;

  double host_mem_total_gib = 0.0;
  double host_mem_avail_gib = 0.0;
  double host_swap_used_gib = 0.0;
  double host_dirty_mib = 0.0;
  double host_writeback_mib = 0.0;

  double user_cpu_s = 0.0;
  double sys_cpu_s = 0.0;
  long long majflt = 0;
  long long minflt = 0;
  long long vol_ctx_sw = 0;
  long long invol_ctx_sw = 0;
  long long inblock = 0;
  long long oublock = 0;
};

inline ProcessSnapshot sample_process_snapshot() noexcept {
  ProcessSnapshot out;
#if defined(__linux__)
  {
    std::ifstream stat("/proc/self/status");
    std::string key;
    while (stat >> key) {
      if (key == "VmRSS:" || key == "VmHWM:" || key == "VmSize:" ||
          key == "VmSwap:") {
        double kb = 0.0;
        if (stat >> kb) {
          const double gib = kb / (1024.0 * 1024.0);
          if (key == "VmRSS:")
            out.rss_gib = gib;
          else if (key == "VmHWM:")
            out.hwm_gib = gib;
          else if (key == "VmSize:")
            out.vmsize_gib = gib;
          else if (key == "VmSwap:")
            out.swap_gib = gib;
        }
      } else if (key == "Threads:") {
        long long t = 0;
        if (stat >> t) out.os_threads = t;
      }
      std::string rest;
      std::getline(stat, rest);
    }
  }
  {
    std::ifstream meminfo("/proc/meminfo");
    std::string key;
    double swap_total_kb = 0.0;
    double swap_free_kb = 0.0;
    while (meminfo >> key) {
      double kb = 0.0;
      if (key == "MemTotal:" && (meminfo >> kb)) {
        out.host_mem_total_gib = kb / (1024.0 * 1024.0);
      } else if (key == "MemAvailable:" && (meminfo >> kb)) {
        out.host_mem_avail_gib = kb / (1024.0 * 1024.0);
      } else if (key == "SwapTotal:" && (meminfo >> kb)) {
        swap_total_kb = kb;
      } else if (key == "SwapFree:" && (meminfo >> kb)) {
        swap_free_kb = kb;
      } else if (key == "Dirty:" && (meminfo >> kb)) {
        out.host_dirty_mib = kb / 1024.0;
      } else if (key == "Writeback:" && (meminfo >> kb)) {
        out.host_writeback_mib = kb / 1024.0;
      }
      std::string rest;
      std::getline(meminfo, rest);
    }
    if (swap_total_kb >= swap_free_kb) {
      out.host_swap_used_gib =
          (swap_total_kb - swap_free_kb) / (1024.0 * 1024.0);
    }
  }
#endif
#if defined(__unix__) || defined(__APPLE__)
  struct rusage ru{};
  if (::getrusage(RUSAGE_SELF, &ru) == 0) {
    out.user_cpu_s =
        static_cast<double>(ru.ru_utime.tv_sec) + ru.ru_utime.tv_usec * 1.0e-6;
    out.sys_cpu_s =
        static_cast<double>(ru.ru_stime.tv_sec) + ru.ru_stime.tv_usec * 1.0e-6;
    out.majflt = static_cast<long long>(ru.ru_majflt);
    out.minflt = static_cast<long long>(ru.ru_minflt);
    out.vol_ctx_sw = static_cast<long long>(ru.ru_nvcsw);
    out.invol_ctx_sw = static_cast<long long>(ru.ru_nivcsw);
    out.inblock = static_cast<long long>(ru.ru_inblock);
    out.oublock = static_cast<long long>(ru.ru_oublock);
  }
#endif
  return out;
}

using MetricValue =
    std::variant<double, std::int64_t, std::uint64_t, bool, std::string_view>;

struct MetricField {
  std::string_view key;
  MetricValue value;
};

// Optional hook implemented by profiling or logging backends. Solvers query
// active_sink() once per substep/frame (never inside per-cell/particle loops).
class TelemetrySink {
 public:
  virtual ~TelemetrySink() = default;
  virtual void emit(std::string_view event_type,
                    std::span<const MetricField> fields) = 0;
  virtual void flush() {}
};

namespace detail {

inline std::atomic<TelemetrySink *> &global_sink_ptr() noexcept {
  static std::atomic<TelemetrySink *> sink{nullptr};
  return sink;
}

inline void write_json_escaped(std::ostream &os, std::string_view s) {
  os << '"';
  for (const unsigned char c : s) {
    switch (c) {
      case '"':
        os << "\\\"";
        break;
      case '\\':
        os << "\\\\";
        break;
      case '\b':
        os << "\\b";
        break;
      case '\f':
        os << "\\f";
        break;
      case '\n':
        os << "\\n";
        break;
      case '\r':
        os << "\\r";
        break;
      case '\t':
        os << "\\t";
        break;
      default:
        if (c < 0x20) {
          static constexpr char kHex[] = "0123456789abcdef";
          os << "\\u00" << kHex[(c >> 4) & 0xf] << kHex[c & 0xf];
        } else {
          os << static_cast<char>(c);
        }
        break;
    }
  }
  os << '"';
}

inline void write_json_value(std::ostream &os, const MetricValue &val) {
  if (const auto *d = std::get_if<double>(&val)) {
    if (std::isfinite(*d)) {
      os << std::setprecision(9) << *d;
    } else {
      os << "null";
    }
  } else if (const auto *i = std::get_if<std::int64_t>(&val)) {
    os << *i;
  } else if (const auto *u = std::get_if<std::uint64_t>(&val)) {
    os << *u;
  } else if (const auto *b = std::get_if<bool>(&val)) {
    os << (*b ? "true" : "false");
  } else if (const auto *sv = std::get_if<std::string_view>(&val)) {
    write_json_escaped(os, *sv);
  }
}

}  // namespace detail

inline TelemetrySink *active_sink() noexcept {
  return detail::global_sink_ptr().load(std::memory_order_acquire);
}

inline TelemetrySink *exchange_active_sink(TelemetrySink *next) noexcept {
  return detail::global_sink_ptr().exchange(next, std::memory_order_acq_rel);
}

// Binds an active telemetry sink for the current scope and restores the prior
// sink on exit.
class ScopedTelemetrySink {
 public:
  explicit ScopedTelemetrySink(TelemetrySink *sink) noexcept
      : previous_(exchange_active_sink(sink)) {}
  ~ScopedTelemetrySink() { exchange_active_sink(previous_); }
  ScopedTelemetrySink(const ScopedTelemetrySink &) = delete;
  ScopedTelemetrySink &operator=(const ScopedTelemetrySink &) = delete;

 private:
  TelemetrySink *previous_ = nullptr;
};

// Emits a structured event if a global telemetry sink is attached.
inline void emit_if_active(std::string_view event_type,
                           std::span<const MetricField> fields) {
  if (auto *sink = active_sink()) {
    sink->emit(event_type, fields);
  }
}

// Accumulates elapsed wall-clock milliseconds into `target_ms` on destruction.
class ScopedDurationMs {
 public:
  explicit ScopedDurationMs(double &target_ms, bool accumulate = false) noexcept
      : target_ms_(target_ms),
        accumulate_(accumulate),
        start_(std::chrono::steady_clock::now()) {}
  ~ScopedDurationMs() {
    const double ms = std::chrono::duration<double, std::milli>(
                          std::chrono::steady_clock::now() - start_)
                          .count();
    target_ms_ = accumulate_ ? (target_ms_ + ms) : ms;
  }
  ScopedDurationMs(const ScopedDurationMs &) = delete;
  ScopedDurationMs &operator=(const ScopedDurationMs &) = delete;

 private:
  double &target_ms_;
  bool accumulate_;
  std::chrono::steady_clock::time_point start_;
};

// Thread-safe JSON Lines telemetry writer flushing each record cleanly to disk
// so completed stages/frames survive crashes or OOM termination.
class JsonlTelemetrySink final : public TelemetrySink {
 public:
  explicit JsonlTelemetrySink(const std::filesystem::path &path,
                              bool flush_each_event = true)
      : path_(path),
        flush_each_event_(flush_each_event),
        start_time_(std::chrono::steady_clock::now()) {
    if (path_.has_parent_path()) {
      std::filesystem::create_directories(path_.parent_path());
    }
    out_.open(path_, std::ios::trunc);
    if (!out_) {
      throw std::runtime_error("Failed to open telemetry JSONL log: " +
                               path_.string());
    }
    out_.imbue(std::locale::classic());
  }

  void emit(std::string_view event_type,
            std::span<const MetricField> fields) override {
    const double ts_s = std::chrono::duration<double>(
                            std::chrono::steady_clock::now() - start_time_)
                            .count();
    std::lock_guard<std::mutex> lock(mutex_);
    out_ << "{\"event\":";
    detail::write_json_escaped(out_, event_type);
    out_ << ",\"ts_s\":" << std::fixed << std::setprecision(6) << ts_s;
    out_ << std::defaultfloat;
    for (const auto &f : fields) {
      out_ << ',';
      detail::write_json_escaped(out_, f.key);
      out_ << ':';
      detail::write_json_value(out_, f.value);
    }
    out_ << "}\n";
    if (flush_each_event_) {
      out_.flush();
    }
    if (!out_) {
      throw std::runtime_error("Failed writing telemetry JSONL log: " +
                               path_.string());
    }
  }

  void flush() override {
    std::lock_guard<std::mutex> lock(mutex_);
    out_.flush();
    if (!out_) {
      throw std::runtime_error("Failed flushing telemetry JSONL log: " +
                               path_.string());
    }
  }

  const std::filesystem::path &path() const noexcept { return path_; }

 private:
  std::filesystem::path path_;
  bool flush_each_event_ = true;
  std::chrono::steady_clock::time_point start_time_;
  std::mutex mutex_;
  std::ofstream out_;
};

}  // namespace sim::telemetry
