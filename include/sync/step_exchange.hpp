#pragma once

#include "sync/exchange.hpp"

#include <array>
#include <cstdint>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <type_traits>

namespace sim::sync {

// Byte payloads use the native representations of fixed-width integers and
// floats. Peers must use the same byte order and floating-point representation.
// The sequence identifies every exchange, including each pressure batch.
class StepExchange {
public:
    StepExchange(Exchange &transport, std::uint64_t step, bool left)
        : transport(transport), step(step), left(left) {}

    template<class T>
    void swap(Stage stage, std::span<const T> local, std::vector<T> &remote,
              std::optional<std::size_t> expected = {}) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto payload = swap_bytes(stage, std::as_bytes(local));
        if (payload.size() % sizeof(T) || (expected && payload.size() / sizeof(T) != *expected))
            throw std::runtime_error("Split peer sent an unexpected sample count");
        remote.resize(payload.size() / sizeof(T));
        if (!payload.empty()) std::memcpy(remote.data(), payload.data(), payload.size());
    }

    template<class T, std::size_t count>
    auto swap(Stage stage, const std::array<T, count> &local) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto payload = swap_bytes(stage, std::as_bytes(std::span{local}));
        std::array<T, count> result;
        if (payload.size() != count * sizeof(T))
            throw std::runtime_error("Split peer sent an unexpected sample count");
        std::memcpy(result.data(), payload.data(), count * sizeof(T));
        return result;
    }

private:
    std::span<const std::byte> swap_bytes(Stage stage, std::span<const std::byte> local);

    // Wire order: step, sequence, stage, sender side.
    using Header = std::array<std::uint64_t, 4>;
    Exchange &transport;
    std::uint64_t step, sequence = 0;
    bool left;
    std::vector<std::byte> outgoing, incoming;
};

void agree_timestep(StepExchange &exchange, float dt);

} // namespace sim::sync
