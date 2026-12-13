#define OMPI_SKIP_MPICXX 1
#define MPICH_SKIP_MPICXX 1
#include <mpi.h>

#include "flip/exchange.hpp"
#include "flip/pressure_batch.hpp"
#include "flip/split.hpp"
#include "flip/wave.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/resource.h>
#include <vector>

namespace {

const MPI_Comm world = MPI_COMM_WORLD;

void check_mpi(int status) {
    if (status == MPI_SUCCESS) return;
    char message[MPI_MAX_ERROR_STRING];
    int length = 0;
    MPI_Error_string(status, message, &length);
    throw std::runtime_error(std::string(message, length));
}

struct Traffic {
    std::uint64_t exchanges = 0;
    std::uint64_t payload_sent = 0;
    std::uint64_t payload_received = 0;
    std::uint64_t header_bytes = 0;
    std::uint64_t sendrecv_calls = 0;
    double wait_seconds = 0;
};

class MpiExchange final : public flip::Exchange {
public:
    explicit MpiExchange(int peer) : peer_(peer) {}

    void begin_step(std::uint64_t step) {
        step_ = step;
        sequence_ = 0;
    }

    void swap(flip::Stage stage, std::span<const std::byte> outgoing,
              std::vector<std::byte> &incoming) override {
        const auto capacity = bounded_capacity(stage);
        if (capacity != 0) {
            // StepExchange validates the embedded protocol header and sample count.
            if (outgoing.size() > capacity)
                throw std::length_error("split packet exceeds its MPI transport bound");
            // Keep the receive storage at its high-water size: shrinking it to
            // the packet length would zero-fill the unused tail on every swap.
            if (receive_storage_.size() < capacity) receive_storage_.resize(capacity);
            const auto received = sendrecv(outgoing, std::span(receive_storage_).first(capacity),
                                           bounded_tag, MPI_ANY_TAG);
            incoming.assign(receive_storage_.begin(), receive_storage_.begin() + received);
            ++sequence_;
        } else {
            const auto received_size = exchange_header(static_cast<std::uint64_t>(stage), outgoing.size());
            if (std::max<std::uint64_t>(outgoing.size(), received_size) > std::numeric_limits<int>::max())
                throw std::length_error("exchange exceeds MPI byte count limit");

            incoming.resize(received_size);
            if ((!outgoing.empty() || !incoming.empty()) &&
                sendrecv(outgoing, incoming, payload_tag, payload_tag) != incoming.size())
                throw std::runtime_error("exchange payload length differs from its header");
        }
        ++traffic.exchanges;
        traffic.payload_sent += outgoing.size();
        traffic.payload_received += incoming.size();
    }

    void finish_step() {
        if (exchange_header(std::numeric_limits<std::uint64_t>::max(), 0) != 0)
            throw std::runtime_error("unexpected payload at end of MPI step");
    }

    Traffic traffic;

private:
    static constexpr int header_tag = 0;
    static constexpr int payload_tag = 1;
    static constexpr int bounded_tag = 2;
    using Header = std::array<std::uint64_t, 4>;

    static std::size_t bounded_capacity(flip::Stage stage) {
        // Each StepExchange packet starts with four uint64_t fields.
        constexpr std::size_t split_header_bytes = 4 * sizeof(std::uint64_t);
        constexpr std::size_t n = flip::MacGrid::resolution;
        switch (stage) {
        case flip::Stage::pressure:
            return split_header_bytes + 2 * flip::pressure_batch * n * n * (sizeof(float) + 1);
        case flip::Stage::convergence:
            return split_header_bytes + std::max(2 * sizeof(float), sizeof(std::uint32_t));
        case flip::Stage::diagnostics:
            return split_header_bytes + 7 * sizeof(double);
        default:
            return 0;
        }
    }

    std::size_t sendrecv(std::span<const std::byte> outgoing, std::span<std::byte> incoming,
                         int send_tag, int receive_tag) {
        MPI_Status status;
        const double start = MPI_Wtime();
        ++traffic.sendrecv_calls;
        check_mpi(MPI_Sendrecv(outgoing.data(), static_cast<int>(outgoing.size()), MPI_BYTE,
                               peer_, send_tag, incoming.data(), static_cast<int>(incoming.size()),
                               MPI_BYTE, peer_, receive_tag, world, &status));
        traffic.wait_seconds += MPI_Wtime() - start;
        if (status.MPI_TAG != send_tag)
            throw std::runtime_error("MPI peers disagree on exchange framing");
        int count = 0;
        check_mpi(MPI_Get_count(&status, MPI_BYTE, &count));
        if (count < 0 || static_cast<std::size_t>(count) > incoming.size())
            throw std::runtime_error("invalid MPI exchange byte count");
        return static_cast<std::size_t>(count);
    }

    std::uint64_t exchange_header(std::uint64_t stage, std::uint64_t bytes) {
        const Header sent{step_, stage, sequence_, bytes};
        Header received{};
        // Both first messages accept either framing tag. A mismatch becomes
        // a tag or truncation error and reaches MPI_Abort in main.
        if (sendrecv(std::as_bytes(std::span{sent}), std::as_writable_bytes(std::span{received}),
                     header_tag, MPI_ANY_TAG) != sizeof(Header))
            throw std::runtime_error("invalid MPI exchange header length");
        traffic.header_bytes += sizeof(Header);
        if (!std::equal(sent.begin(), sent.end() - 1, received.begin()))
            throw std::runtime_error("exchange step, stage or sequence differs from peer");
        ++sequence_;
        return received.back();
    }

    std::vector<std::byte> receive_storage_;
    int peer_;
    std::uint64_t step_ = 0;
    std::uint64_t sequence_ = 0;
};

using flip::wave::Case;
struct Scenario {
    Case id;
    std::string_view name;
};
constexpr std::array scenarios{Scenario{Case::left, "left"}, Scenario{Case::right, "right"},
                               Scenario{Case::rest, "rest"}};

struct Options {
    int scenario = -1;
    int steps = flip::wave::steps;
    int verify = 0;
};

Options parse(int argc, char **argv) {
    Options options;
    if (argc > 1 && std::string_view(argv[argc - 1]) == "--verify") {
        options.verify = 1;
        --argc;
    }
    if (argc > 3) throw std::invalid_argument("too many arguments");
    if (argc >= 2 && std::string_view(argv[1]) != "all") {
        const auto entry = std::ranges::find(scenarios, std::string_view(argv[1]), &Scenario::name);
        if (entry == scenarios.end()) throw std::invalid_argument("unknown wave case");
        options.scenario = static_cast<int>(entry - scenarios.begin());
    }
    if (argc == 3) {
        const std::string_view count = argv[2];
        const auto end = count.data() + count.size();
        const auto result = std::from_chars(count.data(), end, options.steps);
        if (result.ec != std::errc{} || result.ptr != end || options.steps < 1)
            throw std::invalid_argument("step_count must be a positive integer");
    }
    return options;
}

template<typename T>
bool same_bits(std::span<const T> a, std::span<const T> b) {
    return std::ranges::equal(std::as_bytes(a), std::as_bytes(b));
}

std::string_view difference(const flip::LocalDomain &local, const flip::LocalDomain &reference) {
    const auto &a = local.particles();
    const auto &b = reference.particles();
    if (local.ids() != reference.ids() || local.ids().size() != a.size()) return "particle IDs";
    if (!same_bits(std::span(a.x), std::span(b.x)) ||
        !same_bits(std::span(a.y), std::span(b.y)) ||
        !same_bits(std::span(a.z), std::span(b.z))) return "particle positions";
    if (!same_bits(std::span(a.vx), std::span(b.vx)) ||
        !same_bits(std::span(a.vy), std::span(b.vy)) ||
        !same_bits(std::span(a.vz), std::span(b.vz))) return "particle velocities";
    if (local.pressure_exchanges() != reference.pressure_exchanges()) return "pressure exchange count";
    const auto same_diagnostic = [](const double &x, const double &y) {
        return std::isfinite(x) && same_bits(std::span(&x, 1), std::span(&y, 1));
    };
    if (!same_diagnostic(local.flux_mismatch(), reference.flux_mismatch())) return "seam flux mismatch";
    if (!same_diagnostic(local.max_divergence(), reference.max_divergence())) return "max divergence";
    if (!same_diagnostic(local.volume_flux(), reference.volume_flux())) return "volume flux";
    if (!same_diagnostic(local.pressure_impulse(), reference.pressure_impulse())) return "pressure impulse";
    if (!std::ranges::equal(local.advected_momentum(), reference.advected_momentum(), same_diagnostic))
        return "advected momentum";
    return {};
}

bool verify_step(const flip::LocalDomain &local, const flip::SplitSimulation &reference,
                 std::vector<unsigned char> &seen,
                 Scenario scenario, int rank, std::uint64_t step) {
    auto mismatch = difference(local, reference.domain(rank == 0));
    // Once both local comparisons pass, the reference's combined ID set is
    // also the distributed ID set. Check its conservation independently.
    if (rank == 0 && mismatch.empty()) {
        std::ranges::fill(seen, 0);
        for (bool left : {true, false}) {
            for (auto id : reference.domain(left).ids()) {
                if (id >= seen.size() || seen[id]) {
                    mismatch = "invalid or duplicate particle ID";
                    break;
                }
                seen[id] = 1;
            }
        }
        if (std::ranges::find(seen, 0) != seen.end()) mismatch = "missing particle ID";
    }
    if (!mismatch.empty())
        std::cerr << scenario.name << " step " << step << " rank " << rank
                  << " differs in " << mismatch << '\n';
    const int failed = !mismatch.empty();
    int any_failed = 0;
    check_mpi(MPI_Allreduce(&failed, &any_failed, 1, MPI_INT, MPI_MAX, world));
    return any_failed == 0;
}

long peak_rss_kib() {
    rusage usage{};
    if (getrusage(RUSAGE_SELF, &usage) != 0) throw std::runtime_error("getrusage failed");
#ifdef __APPLE__
    return usage.ru_maxrss / 1024;
#else
    return usage.ru_maxrss;
#endif
}

bool run(Scenario scenario, const Options &options, int rank) {
    flip::LocalDomain local(rank == 0);
    std::optional<flip::SplitSimulation> reference;
    std::vector<unsigned char> seen;
    std::size_t marker_count = 0;
    {
        const auto initial = flip::wave::initial_particles(scenario.id);
        marker_count = initial.size();
        local.reset(initial);
        if (options.verify) {
            reference.emplace();
            reference->reset(initial);
            if (rank == 0) seen.resize(marker_count);
        }
    }
    if (reference && !verify_step(local, *reference, seen, scenario, rank, 0))
        return false;

    MpiExchange exchange(1 - rank);
    std::uint64_t pressure_exchanges = 0;
    double step_seconds = 0;
    check_mpi(MPI_Barrier(world));
    const double run_start = MPI_Wtime();
    for (std::uint64_t step = 1; step <= static_cast<std::uint64_t>(options.steps); ++step) {
        exchange.begin_step(step);
        const double step_start = MPI_Wtime();
        local.step(flip::wave::dt, exchange);
        exchange.finish_step();
        step_seconds += MPI_Wtime() - step_start;
        pressure_exchanges += local.pressure_exchanges();

        if (reference) {
            reference->step(flip::wave::dt);
            if (!verify_step(local, *reference, seen, scenario, rank, step))
                return false;
        }
    }
    const double run_seconds = MPI_Wtime() - run_start;

    const auto &traffic = exchange.traffic;
    // Payload bytes include StepExchange headers. Header bytes count only
    // the separate transport headers, including end-of-step validation.
    const std::array<std::uint64_t, 7> totals{traffic.exchanges, pressure_exchanges, traffic.payload_sent,
                            traffic.payload_received, traffic.header_bytes,
                            static_cast<std::uint64_t>(peak_rss_kib()), traffic.sendrecv_calls};
    const std::array seconds{traffic.wait_seconds, step_seconds, run_seconds};
    std::array<decltype(totals)::value_type, 2 * totals.size()> rank_totals{};
    std::array<double, 2 * seconds.size()> rank_seconds{};
    check_mpi(MPI_Gather(totals.data(), totals.size(), MPI_UINT64_T,
                         rank_totals.data(), totals.size(), MPI_UINT64_T, 0, world));
    check_mpi(MPI_Gather(seconds.data(), seconds.size(), MPI_DOUBLE,
                         rank_seconds.data(), seconds.size(), MPI_DOUBLE, 0, world));
    if (rank == 0) {
        std::cout << std::setprecision(8) << scenario.name << ' ' << marker_count << " markers, "
                  << options.steps << " steps, dt " << flip::wave::dt << " s\n"
                  << "  wall_seconds " << std::max(rank_seconds[2], rank_seconds[5]);
        if (reference) std::cout << " (includes verification)";
        std::cout << '\n';
        for (int i = 0; i < 2; ++i) {
            const auto *counts = rank_totals.data() + i * totals.size();
            const auto *times = rank_seconds.data() + i * seconds.size();
            std::cout << "  rank " << i << " exchanges " << counts[0]
                      << " pressure_exchanges " << counts[1]
                      << " payload_bytes_sent " << counts[2]
                      << " payload_bytes_received " << counts[3]
                      << " header_bytes_each_direction " << counts[4]
                      << " sendrecv_calls " << counts[6]
                      << " sendrecv_seconds " << times[0]
                      << " step_seconds " << times[1]
                      << " peak_rss_kib " << counts[5] << '\n';
        }
        std::cout << "  pressure_batch " << flip::pressure_batch << '\n';
        if (reference) std::cout << "  verification PASS\n";
    }
    return true;
}

int drive(int argc, char **argv, int rank) {
    int size = 0;
    check_mpi(MPI_Comm_size(world, &size));
    if (size != 2) {
        if (rank == 0) std::cerr << "flip_mpi_wave requires exactly two MPI ranks\n";
        return 2;
    }

    // Check the compiled protocol width before any rank enters the solver.
    const int batch = flip::pressure_batch;
    std::array<int, 2> batches{};
    check_mpi(MPI_Allgather(&batch, 1, MPI_INT, batches.data(), 1, MPI_INT, world));
    if (batches[0] != batches[1])
        throw std::runtime_error("MPI peers use incompatible pressure batch sizes");

    std::array<int, 3> args{};
    if (rank == 0) {
        try {
            const auto options = parse(argc, argv);
            args = {options.scenario, options.steps, options.verify};
        } catch (const std::invalid_argument &error) {
            std::cerr << error.what() << "\nusage: flip_mpi_wave [all|left|right|rest] [step_count] [--verify]\n";
        }
    }
    check_mpi(MPI_Bcast(args.data(), args.size(), MPI_INT, 0, world));
    if (args[1] == 0) return 2;
    const Options options{args[0], args[1], args[2]};
    for (std::size_t i = 0; i < scenarios.size(); ++i) {
        if (options.scenario >= 0 && static_cast<std::size_t>(options.scenario) != i) continue;
        if (!run(scenarios[i], options, rank)) return 1;
    }
    return 0;
}

} // namespace

int main(int argc, char **argv) {
    int provided = MPI_THREAD_SINGLE;
    if (MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided) != MPI_SUCCESS)
        return 2;
    int rank = -1;
    try {
        check_mpi(MPI_Comm_rank(world, &rank));
        check_mpi(MPI_Comm_set_errhandler(world, MPI_ERRORS_RETURN));
        if (provided < MPI_THREAD_FUNNELED)
            throw std::runtime_error("MPI_THREAD_FUNNELED is required");
        const int result = drive(argc, argv, rank);
        return MPI_Finalize() == MPI_SUCCESS ? result : 2;
    } catch (const std::exception &error) {
        std::cerr << "flip_mpi_wave rank " << rank << ": " << error.what() << '\n';
    } catch (...) {
        std::cerr << "flip_mpi_wave rank " << rank << ": unknown failure\n";
    }
    // A peer may already be blocked in Sendrecv when an exception occurs.
    MPI_Abort(world, 2);
    return 2;
}
