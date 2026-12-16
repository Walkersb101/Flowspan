#pragma once

#ifndef OMPI_SKIP_MPICXX
#define OMPI_SKIP_MPICXX 1
#endif
#ifndef MPICH_SKIP_MPICXX
#define MPICH_SKIP_MPICXX 1
#endif
#include <mpi.h>

#include <cstddef>
#include <cstdint>
#include <functional>
#include <span>
#include <vector>

#include "sync/exchange.hpp"

namespace sim::mpi {

void check_mpi(int status);

struct Traffic {
  std::uint64_t exchanges = 0;
  std::uint64_t payload_sent = 0;
  std::uint64_t payload_received = 0;
  std::uint64_t header_bytes = 0;
  std::uint64_t sendrecv_calls = 0;
  double wait_seconds = 0;
};

// Blocking byte exchange with one peer on a caller-owned communicator.
// Both peers must call the same stages in the same order and agree on
// which stages use bounded framing. The caller manages MPI error handling.
// Keep other messages from the peer off this communicator during a swap.
class MpiExchange final : public sync::Exchange {
 public:
  // Return the maximum packet size in bytes, or zero for size negotiation.
  using PacketBound = std::function<std::size_t(sync::Stage)>;
  MpiExchange(MPI_Comm communicator, int peer, PacketBound packet_bound = {});

  void begin_step(std::uint64_t step);
  void swap(sync::Stage stage, std::span<const std::byte> outgoing,
            std::vector<std::byte> &incoming) override;
  void finish_step();

  Traffic traffic;

 private:
  std::size_t sendrecv(std::span<const std::byte> outgoing,
                       std::span<std::byte> incoming, int send_tag,
                       int receive_tag);
  std::uint64_t exchange_header(std::uint64_t stage, std::uint64_t bytes);

  MPI_Comm communicator_;
  int peer_;
  PacketBound packet_bound_;
  std::vector<std::byte> receive_storage_;
  std::uint64_t step_ = 0;
  std::uint64_t sequence_ = 0;
};

}  // namespace sim::mpi
