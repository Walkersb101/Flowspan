#include "sim/telemetry.hpp"

#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

std::filesystem::path telemetry_test_path() {
  return std::filesystem::temp_directory_path() /
         "flowspan_telemetry_unit_test.jsonl";
}

}  // namespace

TEST_CASE("sim::telemetry emits escaped JSONL records and restores active sink",
          "[sim][telemetry]") {
  const auto path = telemetry_test_path();
  std::filesystem::remove(path);

  CHECK(sim::telemetry::active_sink() == nullptr);
  {
    sim::telemetry::JsonlTelemetrySink sink(path);
    sim::telemetry::ScopedTelemetrySink guard(&sink);
    CHECK(sim::telemetry::active_sink() == &sink);

    const std::array<sim::telemetry::MetricField, 4> fields{{
        {"msg", std::string_view("line1\n\"quoted\"")},
        {"nan_val", std::numeric_limits<double>::quiet_NaN()},
        {"count", std::uint64_t{42}},
        {"ok", true},
    }};
    sim::telemetry::emit_if_active("custom_event", fields);
  }
  CHECK(sim::telemetry::active_sink() == nullptr);

  std::ifstream in(path);
  REQUIRE(in.good());
  std::string line;
  REQUIRE(std::getline(in, line));
  CHECK(line.find("\"event\":\"custom_event\"") != std::string::npos);
  CHECK(line.find("\"msg\":\"line1\\n\\\"quoted\\\"\"") != std::string::npos);
  CHECK(line.find("\"nan_val\":null") != std::string::npos);
  CHECK(line.find("\"count\":42") != std::string::npos);
  CHECK(line.find("\"ok\":true") != std::string::npos);
  std::filesystem::remove(path);
}

TEST_CASE("ScopedTelemetrySink nests sinks and samples process memory",
          "[sim][telemetry]") {
  struct RecordingSink final : sim::telemetry::TelemetrySink {
    std::vector<std::string> events;
    void emit(std::string_view event_type,
              std::span<const sim::telemetry::MetricField> fields) override {
      (void)fields;
      events.emplace_back(event_type);
    }
  } outer, inner;

  {
    sim::telemetry::ScopedTelemetrySink outer_guard(&outer);
    sim::telemetry::emit_if_active("outer_before", {});
    {
      sim::telemetry::ScopedTelemetrySink inner_guard(&inner);
      sim::telemetry::emit_if_active("inner_event", {});
    }
    sim::telemetry::emit_if_active("outer_after", {});
  }

  CHECK(sim::telemetry::active_sink() == nullptr);
  REQUIRE(outer.events.size() == 2);
  CHECK(outer.events[0] == "outer_before");
  CHECK(outer.events[1] == "outer_after");
  REQUIRE(inner.events.size() == 1);
  CHECK(inner.events[0] == "inner_event");

  const auto proc = sim::telemetry::sample_process_snapshot();
  CHECK(proc.rss_gib > 0.0);
  CHECK(proc.host_mem_total_gib >= proc.host_mem_avail_gib);
}
