#include "sync/step_exchange.hpp"

#include <bit>
#include <cmath>

namespace sim::sync {

std::span<const std::byte> StepExchange::swap_bytes(
    Stage stage, std::span<const std::byte> local) {
  const Header header{step, sequence++, static_cast<std::uint64_t>(stage),
                      left};
  outgoing.resize(sizeof(header) + local.size_bytes());
  std::memcpy(outgoing.data(), header.data(), sizeof(header));
  if (!local.empty())
    std::memcpy(outgoing.data() + sizeof(header), local.data(),
                local.size_bytes());
  incoming.clear();
  transport.swap(stage, outgoing, incoming);
  if (incoming.size() < sizeof(header))
    throw std::runtime_error("Invalid split exchange payload size");
  Header peer;
  std::memcpy(peer.data(), incoming.data(), sizeof(peer));
  if (peer != Header{step, header[1], header[2], !left})
    throw std::runtime_error(
        "Split peer disagrees on step, stage, sequence or side");
  return std::span<const std::byte>{incoming}.subspan(sizeof(header));
}

void agree_timestep(StepExchange &exchange, float dt) {
  const bool valid_dt = std::isfinite(dt) && dt > 0;
  // Exchange the dt before either peer starts modifying its working grid.
  const auto time_step =
      std::array{valid_dt ? std::bit_cast<std::uint32_t>(dt) : 0u};
  const auto peer_step = exchange.swap(Stage::convergence, time_step);
  if (!valid_dt || peer_step != time_step)
    throw std::invalid_argument(
        "Split peers require the same finite, positive time step");
}

}  // namespace sim::sync
