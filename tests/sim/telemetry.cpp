#include "sim/telemetry.hpp"

#include <array>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#ifdef _WIN32
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {

std::uint64_t current_pid() {
#ifdef _WIN32
  return static_cast<std::uint64_t>(_getpid());
#else
  return static_cast<std::uint64_t>(getpid());
#endif
}

struct TempFile {
  std::filesystem::path path;

  explicit TempFile(std::string_view tag) {
    static std::atomic<std::uint64_t> counter{0};
    const auto id = counter.fetch_add(1, std::memory_order_relaxed);
    path =
        std::filesystem::temp_directory_path() /
        ("flowspan_telemetry_" + std::string(tag) + "_" +
         std::to_string(current_pid()) + "_" + std::to_string(id) + ".jsonl");
  }

  ~TempFile() {
    std::error_code ec;
    std::filesystem::remove(path, ec);
  }
};

std::vector<std::string> read_lines(const std::filesystem::path& path) {
  std::ifstream in(path);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(in, line)) {
    lines.push_back(std::move(line));
  }
  return lines;
}

class CountingSink final : public sim::telemetry::TelemetrySink {
 public:
  explicit CountingSink(std::atomic<std::uint64_t>* shared_total = nullptr)
      : shared_total_(shared_total) {}

  void emit(std::string_view, double,
            std::span<const sim::telemetry::MetricField>) override {
    count.fetch_add(1, std::memory_order_relaxed);
    if (shared_total_) {
      shared_total_->fetch_add(1, std::memory_order_relaxed);
    }
  }

  std::atomic<std::uint64_t> count{0};

 private:
  std::atomic<std::uint64_t>* shared_total_{nullptr};
};

}  // namespace

TEST_CASE("sim::telemetry disabled fast path skips field builder",
          "[sim][telemetry]") {
  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);

  bool invoked = false;
  sim::telemetry::emit_if_active("noop", [&] {
    invoked = true;
    return std::array<sim::telemetry::MetricField, 1>{
        sim::telemetry::MetricField{"x", 1.0}};
  });
  CHECK_FALSE(invoked);

  FLOWSPAN_TELEMETRY_EMIT("noop_macro", [&] {
    invoked = true;
    return std::array<sim::telemetry::MetricField, 0>{};
  });
  CHECK_FALSE(invoked);
}

#if FLOWSPAN_ENABLE_TELEMETRY

TEST_CASE("JsonlTelemetrySink writes escaped valid JSON lines",
          "[sim][telemetry]") {
  TempFile temp("jsonl");
  auto sink = std::make_shared<sim::telemetry::JsonlTelemetrySink>(temp.path);

  const double nan_val = std::numeric_limits<double>::quiet_NaN();
  const double inf_val = std::numeric_limits<double>::infinity();
  const double ninf_val = -std::numeric_limits<double>::infinity();

  {
    sim::telemetry::ScopedTelemetrySink scope(sink);
    REQUIRE(sim::telemetry::is_active());

    FLOWSPAN_TELEMETRY_EMIT("step\n\"1\"", [&] {
      return std::array<sim::telemetry::MetricField, 8>{
          sim::telemetry::MetricField{"dbl", 1.5},
          sim::telemetry::MetricField{"i64", std::int64_t{-42}},
          sim::telemetry::MetricField{"u64", std::uint64_t{9001}},
          sim::telemetry::MetricField{"flag", true},
          sim::telemetry::MetricField{"off", false},
          sim::telemetry::MetricField{"nan", nan_val},
          sim::telemetry::MetricField{"inf", inf_val},
          sim::telemetry::MetricField{"text", "a\"b\\c\nd\te\x01"},
      };
    });

    sink->emit("neg_inf", 0.25,
               std::array<sim::telemetry::MetricField, 1>{
                   sim::telemetry::MetricField{"v", ninf_val}});
    sink->flush();
  }

  CHECK_FALSE(sim::telemetry::is_active());

  const auto lines = read_lines(temp.path);
  REQUIRE(lines.size() == 2);

  const std::string& line0 = lines[0];
  CHECK(line0.find("\"event\":\"step\\n\\\"1\\\"\"") != std::string::npos);
  CHECK(line0.find("\"dbl\":1.5") != std::string::npos);
  CHECK(line0.find("\"i64\":-42") != std::string::npos);
  CHECK(line0.find("\"u64\":9001") != std::string::npos);
  CHECK(line0.find("\"flag\":true") != std::string::npos);
  CHECK(line0.find("\"off\":false") != std::string::npos);
  CHECK(line0.find("\"nan\":null") != std::string::npos);
  CHECK(line0.find("\"inf\":null") != std::string::npos);
  CHECK(line0.find("\"text\":\"a\\\"b\\\\c\\nd\\te\\u0001\"") !=
        std::string::npos);

  const std::string& line1 = lines[1];
  CHECK(line1.find("\"event\":\"neg_inf\"") != std::string::npos);
  CHECK(line1.find("\"t_s\":0.25") != std::string::npos);
  CHECK(line1.find("\"v\":null") != std::string::npos);
}

TEST_CASE("JsonlTelemetrySink throws on invalid path", "[sim][telemetry]") {
  const std::filesystem::path bad_path =
      std::filesystem::temp_directory_path() /
      "flowspan_nonexistent_dir_xyz_12345" / "telemetry.jsonl";
  CHECK_THROWS_AS(sim::telemetry::JsonlTelemetrySink(bad_path),
                  std::runtime_error);
}

TEST_CASE("ScopedTelemetrySink restores previous sink on nested scopes",
          "[sim][telemetry]") {
  auto outer = std::make_shared<CountingSink>();
  auto inner = std::make_shared<CountingSink>();

  {
    sim::telemetry::ScopedTelemetrySink s1(outer);
    CHECK(sim::telemetry::is_active());
    CHECK(sim::telemetry::current_sink() == outer);

    {
      sim::telemetry::ScopedTelemetrySink s2(inner);
      CHECK(sim::telemetry::is_active());
      CHECK(sim::telemetry::current_sink() == inner);
      FLOWSPAN_TELEMETRY_EMIT(
          "inner", [] { return std::array<sim::telemetry::MetricField, 0>{}; });
    }

    CHECK(sim::telemetry::is_active());
    CHECK(sim::telemetry::current_sink() == outer);
    FLOWSPAN_TELEMETRY_EMIT(
        "outer", [] { return std::array<sim::telemetry::MetricField, 0>{}; });
  }

  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);
  CHECK(inner->count.load() == 1);
  CHECK(outer->count.load() == 1);
}

TEST_CASE("ScopedTelemetrySink handles out-of-order destruction",
          "[sim][telemetry]") {
  auto sink_a = std::make_shared<CountingSink>();
  auto sink_b = std::make_shared<CountingSink>();

  std::optional<sim::telemetry::ScopedTelemetrySink> scope_a;
  std::optional<sim::telemetry::ScopedTelemetrySink> scope_b;

  scope_a.emplace(sink_a);
  CHECK(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == sink_a);

  scope_b.emplace(sink_b);
  CHECK(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == sink_b);

  scope_a.reset();
  CHECK(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == sink_b);
  FLOWSPAN_TELEMETRY_EMIT("after_a_destroyed", [] {
    return std::array<sim::telemetry::MetricField, 0>{};
  });

  scope_b.reset();
  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);
  CHECK(sink_a->count.load() == 0);
  CHECK(sink_b->count.load() == 1);
}

TEST_CASE("Concurrent emitters survive ScopedTelemetrySink attach/detach churn",
          "[sim][telemetry]") {
  std::atomic<bool> stop{false};
  std::atomic<std::uint64_t> total_emitted{0};

  std::vector<std::thread> emitters;
  for (int t = 0; t < 4; ++t) {
    emitters.emplace_back([&stop, &total_emitted, t] {
      std::uint64_t seq = 0;
      while (!stop.load(std::memory_order_relaxed)) {
        sim::telemetry::emit_if_active("churn", [t, &seq] {
          return std::array<sim::telemetry::MetricField, 2>{
              sim::telemetry::MetricField{"thread", std::int64_t{t}},
              sim::telemetry::MetricField{"seq", seq++}};
        });
      }
      total_emitted.fetch_add(seq, std::memory_order_relaxed);
    });
  }

  std::atomic<std::uint64_t> sink_received{0};
  constexpr int kOwnerIterations = 200;
  for (int i = 0; i < kOwnerIterations; ++i) {
    auto sink = std::make_shared<CountingSink>(&sink_received);
    {
      sim::telemetry::ScopedTelemetrySink scope(sink);
      std::this_thread::yield();
      sim::telemetry::emit_if_active("owner", [i] {
        return std::array<sim::telemetry::MetricField, 1>{
            sim::telemetry::MetricField{"iter", std::int64_t{i}}};
      });
    }
  }

  stop.store(true, std::memory_order_relaxed);
  for (auto& th : emitters) {
    th.join();
  }

  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);
  CHECK(sink_received.load() ==
        total_emitted.load() + static_cast<std::uint64_t>(kOwnerIterations));
}

TEST_CASE("Concurrent overlapping ScopedTelemetrySink guards restore cleanly",
          "[sim][telemetry]") {
  std::atomic<bool> stop{false};
  std::atomic<std::uint64_t> sink_received{0};

  std::vector<std::thread> emitters;
  for (int t = 0; t < 2; ++t) {
    emitters.emplace_back([&stop, t] {
      std::uint64_t seq = 0;
      while (!stop.load(std::memory_order_relaxed)) {
        sim::telemetry::emit_if_active("overlap", [t, &seq] {
          return std::array<sim::telemetry::MetricField, 2>{
              sim::telemetry::MetricField{"thread", std::int64_t{t}},
              sim::telemetry::MetricField{"seq", seq++}};
        });
      }
    });
  }

  std::vector<std::thread> owners;
  constexpr int kOwnerThreads = 4;
  constexpr int kIterations = 100;
  for (int t = 0; t < kOwnerThreads; ++t) {
    owners.emplace_back([&sink_received] {
      for (int i = 0; i < kIterations; ++i) {
        auto sink_a = std::make_shared<CountingSink>(&sink_received);
        auto sink_b = std::make_shared<CountingSink>(&sink_received);
        std::optional<sim::telemetry::ScopedTelemetrySink> scope_a;
        std::optional<sim::telemetry::ScopedTelemetrySink> scope_b;
        scope_a.emplace(sink_a);
        std::this_thread::yield();
        scope_b.emplace(sink_b);
        std::this_thread::yield();
        scope_a.reset();
        std::this_thread::yield();
        scope_b.reset();
      }
    });
  }

  for (auto& th : owners) {
    th.join();
  }
  stop.store(true, std::memory_order_relaxed);
  for (auto& th : emitters) {
    th.join();
  }

  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);
}

#else

TEST_CASE("sim::telemetry compile-time disabled path is a no-op",
          "[sim][telemetry]") {
  static_assert(!sim::telemetry::is_active());
  CHECK_FALSE(sim::telemetry::is_active());
  CHECK(sim::telemetry::current_sink() == nullptr);

  auto sink = std::make_shared<CountingSink>();
  CHECK(sim::telemetry::exchange_sink(sink) == nullptr);
  {
    sim::telemetry::ScopedTelemetrySink scope(sink);
    CHECK_FALSE(sim::telemetry::is_active());
    CHECK(sim::telemetry::current_sink() == nullptr);

    bool invoked = false;
    sim::telemetry::emit_if_active("disabled", [&] {
      invoked = true;
      return std::array<sim::telemetry::MetricField, 0>{};
    });
    FLOWSPAN_TELEMETRY_EMIT("disabled_macro", [&] {
      invoked = true;
      return std::array<sim::telemetry::MetricField, 0>{};
    });
    CHECK_FALSE(invoked);
  }
  CHECK(sink->count.load() == 0);
}

#endif

TEST_CASE("sample_process_snapshot returns valid values when supported",
          "[sim][telemetry]") {
  const auto snap = sim::telemetry::sample_process_snapshot();
#ifdef __linux__
  REQUIRE(snap.has_value());
  CHECK(snap->rss_gib > 0.0);
  CHECK(snap->host_mem_total_gib > 0.0);
  CHECK(snap->host_mem_avail_gib >= 0.0);
  CHECK(snap->host_mem_avail_gib <= snap->host_mem_total_gib);
#else
  CHECK_FALSE(snap.has_value());
#endif
}
