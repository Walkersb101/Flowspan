#include <array>
#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

#include "sync/in_process.hpp"
#include "sync/step_exchange.hpp"

namespace {
using namespace sim::sync;

TEST_CASE("Each endpoint receives only its peer's samples", "[sync]") {
  std::vector<int> left, right;
  run_in_process(
      [&](Exchange &link) {
        StepExchange step(link, 7, true);
        agree_timestep(step, 0.125f);
        const std::array values{1, 3, 5};
        step.swap(Stage::particles, std::span<const int>{values}, left, 0);
      },
      [&](Exchange &link) {
        StepExchange step(link, 7, false);
        agree_timestep(step, 0.125f);
        step.swap(Stage::particles, std::span<const int>{}, right, 3);
      });
  CHECK(left.empty());
  CHECK(right == std::vector<int>{1, 3, 5});
}

TEST_CASE("In-process peers reject an incomplete exchange", "[sync]") {
  auto send = [](Exchange &link) {
    StepExchange step(link, 0, true);
    agree_timestep(step, 1.0f);
  };
  auto stop = [](Exchange &) {};
  CHECK_THROWS_AS(run_in_process(send, stop), std::runtime_error);
  CHECK_THROWS_AS(run_in_process(stop, send), std::runtime_error);
}

TEST_CASE("Protocol rejects mismatched stages, clocks, sides and dimensions",
          "[sync]") {
  auto left = [](Exchange &link) {
    StepExchange step(link, 0, true);
    agree_timestep(step, 0.01f);
  };
  SECTION("step") {
    CHECK_THROWS_AS(run_in_process(left,
                                   [](Exchange &link) {
                                     StepExchange step(link, 1, false);
                                     agree_timestep(step, 0.01f);
                                   }),
                    std::runtime_error);
  }
  SECTION("side") {
    CHECK_THROWS_AS(run_in_process(left, left), std::runtime_error);
  }
  SECTION("stage") {
    CHECK_THROWS_AS(run_in_process(left,
                                   [](Exchange &link) {
                                     StepExchange step(link, 0, false);
                                     step.swap(Stage::pressure,
                                               std::array{1.0f});
                                   }),
                    std::runtime_error);
  }
  SECTION("fixed-length payload") {
    CHECK_THROWS_AS(run_in_process(left,
                                   [](Exchange &link) {
                                     StepExchange step(link, 0, false);
                                     step.swap(Stage::convergence,
                                               std::array{1.0f, 2.0f});
                                   }),
                    std::runtime_error);
  }
  SECTION("variable-length payload") {
    CHECK_THROWS_AS(run_in_process(left,
                                   [](Exchange &link) {
                                     StepExchange step(link, 0, false);
                                     std::vector<float> data;
                                     step.swap(Stage::convergence,
                                               std::span<const float>{}, data,
                                               3);
                                   }),
                    std::runtime_error);
  }
  SECTION("truncated header") {
    struct Truncated : Exchange {
      void swap(Stage, std::span<const std::byte>,
                std::vector<std::byte> &incoming) override {
        incoming.resize(1);
      }
    } broken;
    CHECK_THROWS_AS(left(broken), std::runtime_error);
  }
}
}  // namespace
