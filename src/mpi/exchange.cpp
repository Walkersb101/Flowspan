#include "mpi/exchange.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <stdexcept>
#include <string>

namespace sim::mpi {
namespace {

constexpr int header_tag = 0;
constexpr int payload_tag = 1;
constexpr int bounded_tag = 2;
using Header = std::array<std::uint64_t, 4>;

}  // namespace

void check_mpi(int status) {
  if (status == MPI_SUCCESS) return;
  char message[MPI_MAX_ERROR_STRING];
  int length = 0;
  MPI_Error_string(status, message, &length);
  throw std::runtime_error(std::string(message, length));
}

MpiExchange::MpiExchange(MPI_Comm communicator, int peer,
                         PacketBound packet_bound)
    : communicator_(communicator), peer_(peer), packet_bound_(packet_bound) {}

void MpiExchange::begin_step(std::uint64_t step) {
  step_ = step;
  sequence_ = 0;
}

void MpiExchange::swap(sync::Stage stage, std::span<const std::byte> outgoing,
                       std::vector<std::byte> &incoming) {
  const auto capacity = packet_bound_ ? packet_bound_(stage) : 0;
  if (capacity != 0) {
    if (capacity > std::numeric_limits<int>::max())
      throw std::length_error("packet bound exceeds MPI byte count limit");
    if (outgoing.size() > capacity)
      throw std::length_error("packet exceeds its MPI transport bound");
    // Keep the receive storage at its high-water size: shrinking it to
    // the packet length would zero-fill the unused tail on every swap.
    if (receive_storage_.size() < capacity) receive_storage_.resize(capacity);
    const auto received =
        sendrecv(outgoing, std::span(receive_storage_).first(capacity),
                 bounded_tag, MPI_ANY_TAG);
    incoming.assign(receive_storage_.begin(),
                    receive_storage_.begin() + received);
    ++sequence_;
  } else {
    const auto received_size =
        exchange_header(static_cast<std::uint64_t>(stage), outgoing.size());
    if (std::max<std::uint64_t>(outgoing.size(), received_size) >
        std::numeric_limits<int>::max())
      throw std::length_error("exchange exceeds MPI byte count limit");

    incoming.resize(received_size);
    if ((!outgoing.empty() || !incoming.empty()) &&
        sendrecv(outgoing, incoming, payload_tag, payload_tag) !=
            incoming.size())
      throw std::runtime_error(
          "exchange payload length differs from its header");
  }
  ++traffic.exchanges;
  traffic.payload_sent += outgoing.size();
  traffic.payload_received += incoming.size();
}

void MpiExchange::finish_step() {
  if (exchange_header(std::numeric_limits<std::uint64_t>::max(), 0) != 0)
    throw std::runtime_error("unexpected payload at end of MPI step");
}

std::size_t MpiExchange::sendrecv(std::span<const std::byte> outgoing,
                                  std::span<std::byte> incoming, int send_tag,
                                  int receive_tag) {
  MPI_Status status;
  const double start = MPI_Wtime();
  ++traffic.sendrecv_calls;
  check_mpi(MPI_Sendrecv(outgoing.data(), static_cast<int>(outgoing.size()),
                         MPI_BYTE, peer_, send_tag, incoming.data(),
                         static_cast<int>(incoming.size()), MPI_BYTE, peer_,
                         receive_tag, communicator_, &status));
  traffic.wait_seconds += MPI_Wtime() - start;
  if (status.MPI_TAG != send_tag)
    throw std::runtime_error("MPI peers disagree on exchange framing");
  int count = 0;
  check_mpi(MPI_Get_count(&status, MPI_BYTE, &count));
  if (count < 0 || static_cast<std::size_t>(count) > incoming.size())
    throw std::runtime_error("invalid MPI exchange byte count");
  return static_cast<std::size_t>(count);
}

std::uint64_t MpiExchange::exchange_header(std::uint64_t stage,
                                           std::uint64_t bytes) {
  const Header sent{step_, stage, sequence_, bytes};
  Header received{};
  // Both first messages accept either framing tag. A mismatch becomes
  // a tag or truncation error.
  if (sendrecv(std::as_bytes(std::span{sent}),
               std::as_writable_bytes(std::span{received}), header_tag,
               MPI_ANY_TAG) != sizeof(Header))
    throw std::runtime_error("invalid MPI exchange header length");
  traffic.header_bytes += sizeof(Header);
  if (!std::equal(sent.begin(), sent.end() - 1, received.begin()))
    throw std::runtime_error(
        "exchange step, stage or sequence differs from peer");
  ++sequence_;
  return received.back();
}

}  // namespace sim::mpi
