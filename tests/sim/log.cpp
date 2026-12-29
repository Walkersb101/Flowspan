#include "sim/log.hpp"

#include <spdlog/sinks/ostream_sink.h>

#include <catch2/catch_test_macros.hpp>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

TEST_CASE("sim::log parses standard log levels and rejects invalid names",
          "[sim][log]") {
  CHECK(sim::log::parse_level("trace") == sim::log::Level::trace);
  CHECK(sim::log::parse_level("DEBUG") == sim::log::Level::debug);
  CHECK(sim::log::parse_level("info") == sim::log::Level::info);
  CHECK(sim::log::parse_level("warn") == sim::log::Level::warn);
  CHECK(sim::log::parse_level("warning") == sim::log::Level::warn);
  CHECK(sim::log::parse_level("error") == sim::log::Level::err);
  CHECK(sim::log::parse_level("off") == sim::log::Level::off);
  CHECK_THROWS_AS(sim::log::parse_level("verbose"), std::invalid_argument);
}

TEST_CASE("sim::log filters messages by level and is thread-safe",
          "[sim][log]") {
  std::ostringstream stream;
  auto sink = std::make_shared<spdlog::sinks::ostream_sink_mt>(stream);
  auto logger = std::make_shared<spdlog::logger>("flowspan_test_log", sink);
  logger->set_pattern("%l:%v");
  logger->set_level(sim::log::Level::warn);

  SPDLOG_LOGGER_INFO(logger, "suppressed {}", 1);
  SPDLOG_LOGGER_WARN(logger, "visible {}", 2);
  logger->flush();

  const std::string output = stream.str();
  CHECK(output.find("suppressed") == std::string::npos);
  CHECK(output.find("warning:visible 2") != std::string::npos);

  std::vector<std::thread> threads;
  for (int t = 0; t < 4; ++t) {
    threads.emplace_back([&, t] {
      for (int i = 0; i < 25; ++i) SPDLOG_LOGGER_ERROR(logger, "t{}#{}", t, i);
    });
  }
  for (auto &th : threads) th.join();
  logger->flush();
  CHECK(stream.str().find("error:t3#24") != std::string::npos);
}
