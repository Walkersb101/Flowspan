#include "mpi/exchange.hpp"

#include <mpi.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {

using sim::sync::Stage;

bool inject_undefined_count = false;

constexpr auto oversized_byte_count =
    static_cast<std::uint64_t>(std::numeric_limits<int>::max()) + 1;
constexpr int header_tag = 0;
constexpr int payload_tag = 1;
using Header = std::array<std::uint64_t, 4>;

std::size_t packet_bound(Stage stage) {
    return stage == Stage::velocity ? 64 : 0;
}

std::vector<std::byte> bytes(std::initializer_list<unsigned char> values) {
    std::vector<std::byte> result;
    result.reserve(values.size());
    for (const auto value : values) result.push_back(static_cast<std::byte>(value));
    return result;
}

void check(bool condition, const char *description, int rank, int &failures) {
    if (condition) return;
    std::cerr << "rank " << rank << ": " << description << '\n';
    ++failures;
}

template <class Operation>
void expect_rejection(Operation operation, const char *description, int rank, int &failures) {
    int rejected = 0;
    try {
        operation();
    } catch (const std::runtime_error &) {
        rejected = 1;
    } catch (const std::exception &error) {
        std::cerr << "rank " << rank << ": " << description << " threw " << error.what() << '\n';
    }

    int rejected_on_both_ranks = 0;
    sim::mpi::check_mpi(MPI_Allreduce(&rejected, &rejected_on_both_ranks, 1, MPI_INT, MPI_SUM,
                                      MPI_COMM_WORLD));
    check(rejected_on_both_ranks == 2, description, rank, failures);
}

template <class Error, class Operation>
void expect_error(Operation operation, std::string_view message, int rank, int &failures) {
    try {
        operation();
        check(false, "expected exchange rejection", rank, failures);
    } catch (const Error &error) {
        check(error.what() == message, error.what(), rank, failures);
    } catch (const std::exception &error) {
        check(false, error.what(), rank, failures);
    }
}

void send_peer_message(std::span<const std::byte> message, int tag) {
    std::array<std::byte, sizeof(Header)> received{};
    sim::mpi::check_mpi(MPI_Sendrecv(message.data(), static_cast<int>(message.size()), MPI_BYTE,
                                     0, tag, received.data(), static_cast<int>(received.size()),
                                     MPI_BYTE, 0, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE));
}

void test_malformed_peer(int rank, int &failures) {
    constexpr std::uint64_t step = 13;
    constexpr auto stage = static_cast<std::uint64_t>(Stage::particles);
    if (rank == 1) {
        const Header short_header{step, stage, 0, 0};
        send_peer_message(std::as_bytes(std::span{short_header}).first(sizeof(std::uint64_t)),
                          header_tag);

        const Header oversized_header{step, stage, 0, oversized_byte_count};
        send_peer_message(std::as_bytes(std::span{oversized_header}), header_tag);

        const Header payload_header{step, stage, 0, 2};
        send_peer_message(std::as_bytes(std::span{payload_header}), header_tag);
        send_peer_message(bytes({1}), payload_tag);

        const Header end_header{step, std::numeric_limits<std::uint64_t>::max(), 0, 1};
        send_peer_message(std::as_bytes(std::span{end_header}), header_tag);
        return;
    }

    sim::mpi::MpiExchange exchange(MPI_COMM_WORLD, 1);
    std::vector<std::byte> incoming;
    const auto swap = [&] { exchange.swap(Stage::particles, {}, incoming); };
    exchange.begin_step(step);
    expect_error<std::runtime_error>(swap, "invalid MPI exchange header length", rank, failures);
    exchange.begin_step(step);
    expect_error<std::length_error>(swap, "exchange exceeds MPI byte count limit", rank, failures);
    exchange.begin_step(step);
    expect_error<std::runtime_error>(swap, "exchange payload length differs from its header", rank,
                                     failures);
    exchange.begin_step(step);
    expect_error<std::runtime_error>([&] { exchange.finish_step(); },
                                     "unexpected payload at end of MPI step", rank, failures);
    check(exchange.traffic.exchanges == 0, "malformed packets do not count as completed exchanges",
          rank, failures);
}

} // namespace

// A successful MPI_BYTE receive has a valid count. Inject MPI_UNDEFINED once
// after the real MPI call to exercise the transport's defensive check.
extern "C" int MPI_Get_count(const MPI_Status *status, MPI_Datatype datatype, int *count) {
    const int result = PMPI_Get_count(status, datatype, count);
    if (inject_undefined_count && result == MPI_SUCCESS && datatype == MPI_BYTE) {
        inject_undefined_count = false;
        *count = MPI_UNDEFINED;
    }
    return result;
}

int main(int argc, char **argv) {
    sim::mpi::check_mpi(MPI_Init(&argc, &argv));
    sim::mpi::check_mpi(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN));

    int rank = 0;
    int size = 0;
    sim::mpi::check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
    sim::mpi::check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size));
    if (size != 2) {
        if (rank == 0) std::cerr << "exchange test requires exactly two MPI ranks\n";
        sim::mpi::check_mpi(MPI_Finalize());
        return 1;
    }

    int failures = 0;
    sim::mpi::MpiExchange exchange(MPI_COMM_WORLD, 1 - rank, packet_bound);
    std::vector<std::byte> incoming;

    exchange.begin_step(7);

    // Negotiated packets have different lengths in the two directions.
    const auto negotiated_out = rank == 0 ? bytes({1, 2, 3}) : bytes({4, 5});
    exchange.swap(Stage::particles, negotiated_out, incoming);
    check(incoming == (rank == 0 ? bytes({4, 5}) : bytes({1, 2, 3})),
          "negotiated asymmetric payload", rank, failures);

    exchange.swap(Stage::pressure, {}, incoming);
    check(incoming.empty(), "negotiated zero payload", rank, failures);

    // The bounded path sends only payload bytes, with no size header.
    const auto bounded_out = rank == 0 ? bytes({6, 7, 8, 9}) : bytes({10});
    exchange.swap(Stage::velocity, bounded_out, incoming);
    check(incoming == (rank == 0 ? bytes({10}) : bytes({6, 7, 8, 9})),
          "bounded asymmetric payload", rank, failures);

    exchange.swap(Stage::velocity, {}, incoming);
    check(incoming.empty(), "bounded zero payload", rank, failures);

    const auto &traffic = exchange.traffic;
    check(traffic.exchanges == 4, "exchange count", rank, failures);
    check(traffic.payload_sent == (rank == 0 ? 7u : 3u), "sent payload bytes", rank, failures);
    check(traffic.payload_received == (rank == 0 ? 3u : 7u), "received payload bytes", rank,
          failures);
    check(traffic.header_bytes == 2 * 4 * sizeof(std::uint64_t), "swap header bytes", rank,
          failures);
    check(traffic.sendrecv_calls == 5, "swap sendrecv count", rank, failures);
    check(traffic.wait_seconds >= 0, "nonnegative MPI wait time", rank, failures);

    exchange.finish_step();
    check(traffic.exchanges == 4, "end step leaves exchange count unchanged", rank, failures);
    check(traffic.payload_sent == (rank == 0 ? 7u : 3u), "end step leaves sent bytes unchanged",
          rank, failures);
    check(traffic.payload_received == (rank == 0 ? 3u : 7u),
          "end step leaves received bytes unchanged", rank, failures);
    check(traffic.header_bytes == 3 * 4 * sizeof(std::uint64_t), "end step header bytes", rank,
          failures);
    check(traffic.sendrecv_calls == 6, "end step sendrecv count", rank, failures);

    exchange.begin_step(rank == 0 ? 8 : 9);
    expect_rejection([&] { exchange.swap(Stage::particles, {}, incoming); },
                     "mismatched timestep rejected on both ranks", rank, failures);

    exchange.begin_step(10);
    expect_rejection(
        [&] { exchange.swap(rank == 0 ? Stage::particles : Stage::pressure, {}, incoming); },
        "mismatched stage rejected on both ranks", rank, failures);

    exchange.begin_step(11);
    expect_rejection(
        [&] {
            const auto outgoing = bytes({11});
            exchange.swap(rank == 0 ? Stage::velocity : Stage::particles, outgoing, incoming);
        },
        "mismatched bounded and negotiated framing rejected on both ranks", rank, failures);

    exchange.begin_step(12);
    expect_rejection(
        [&] {
            if (rank == 0)
                exchange.finish_step();
            else
                exchange.swap(Stage::particles, {}, incoming);
        },
        "end step versus stage mismatch rejected on both ranks", rank, failures);

    sim::mpi::MpiExchange oversized_bound(MPI_COMM_WORLD, 1 - rank, [](Stage) -> std::size_t {
        return oversized_byte_count;
    });
    expect_error<std::length_error>([&] { oversized_bound.swap(Stage::velocity, {}, incoming); },
                                   "packet bound exceeds MPI byte count limit", rank, failures);
    const std::vector<std::byte> oversized_packet(packet_bound(Stage::velocity) + 1);
    expect_error<std::length_error>([&] { exchange.swap(Stage::velocity, oversized_packet, incoming); },
                                   "packet exceeds its MPI transport bound", rank, failures);

    test_malformed_peer(rank, failures);

    exchange.begin_step(14);
    inject_undefined_count = true;
    expect_error<std::runtime_error>([&] { exchange.swap(Stage::velocity, bounded_out, incoming); },
                                     "invalid MPI exchange byte count", rank, failures);
    check(!inject_undefined_count, "MPI_Get_count fault was consumed", rank, failures);
    inject_undefined_count = false;

    int total_failures = 0;
    sim::mpi::check_mpi(MPI_Allreduce(&failures, &total_failures, 1, MPI_INT, MPI_SUM,
                                      MPI_COMM_WORLD));
    if (rank == 0 && total_failures == 0) std::cout << "MPI exchange test passed\n";

    sim::mpi::check_mpi(MPI_Finalize());
    return total_failures == 0 ? 0 : 1;
}
