#include "mpi/exchange.hpp"

#include <array>
#include <initializer_list>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sys/resource.h>
#include <utility>
#include <vector>

namespace {

std::string_view fault;
int rank_under_test = -1;
int abort_code = 0;
int verification_calls = 0;
bool mpi_active = false;

int init_thread(int *argc, char ***argv, int required, int *provided) {
    if (fault == "init") return MPI_ERR_OTHER;
    const int status = MPI_Init_thread(argc, argv, required, provided);
    if (status == MPI_SUCCESS) {
        mpi_active = true;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank_under_test);
        if (fault == "thread") *provided = MPI_THREAD_SINGLE;
    }
    return status;
}

int comm_rank(MPI_Comm comm, int *rank) {
    if (fault == "rank") return MPI_ERR_OTHER;
    return MPI_Comm_rank(comm, rank);
}

int finalize() {
    const int status = MPI_Finalize();
    mpi_active = false;
    return fault == "finalize" ? MPI_ERR_OTHER : status;
}

int record_abort(MPI_Comm, int code) {
    // Every injected runtime failure reaches the same exit on both ranks.
    // Record the abort request and let the harness finalize MPI normally.
    abort_code = code;
    return MPI_SUCCESS;
}

int allgather(const void *send, int send_count, MPI_Datatype send_type,
              void *receive, int receive_count, MPI_Datatype receive_type, MPI_Comm comm) {
    const int status = MPI_Allgather(send, send_count, send_type, receive, receive_count,
                                     receive_type, comm);
    if (status == MPI_SUCCESS && fault == "batch") ++static_cast<int *>(receive)[1];
    return status;
}

int allreduce(const void *send, void *receive, int count, MPI_Datatype type,
              MPI_Op operation, MPI_Comm comm) {
    ++verification_calls;
    // Simulate a comparison failure on rank 1 and propagate it through MPI.
    const bool fail = (fault == "initial" && verification_calls == 1) ||
                      (fault == "step" && verification_calls == 2);
    const int mismatch = 1;
    return MPI_Allreduce(fail && rank_under_test == 1 ? &mismatch : send,
                         receive, count, type, operation, comm);
}

int barrier(MPI_Comm comm) {
    if (fault == "unknown") throw 42;
    return MPI_Barrier(comm);
}

int get_usage(int who, rusage *usage) {
    if (fault == "rss") return -1;
    return getrusage(who, usage);
}

} // namespace

// Compile the production entry point with test-local replacements. The
// transport library and all non-injected MPI operations use the real runtime.
#define main wave_main
#define MPI_Init_thread init_thread
#define MPI_Comm_rank comm_rank
#define MPI_Finalize finalize
#define MPI_Abort record_abort
#define MPI_Allgather allgather
#define MPI_Allreduce allreduce
#define MPI_Barrier barrier
#define getrusage get_usage
#include "../../apps/mpi_wave.cpp"
#undef getrusage
#undef MPI_Barrier
#undef MPI_Allreduce
#undef MPI_Allgather
#undef MPI_Abort
#undef MPI_Finalize
#undef MPI_Comm_rank
#undef MPI_Init_thread
#undef main

namespace {

void require(bool condition, std::string_view message) {
    if (!condition) throw std::runtime_error(std::string(message));
}

struct Capture {
    std::ostringstream output;
    std::ostringstream errors;
    std::streambuf *old_output = std::cout.rdbuf(output.rdbuf());
    std::streambuf *old_errors = std::cerr.rdbuf(errors.rdbuf());

    ~Capture() {
        std::cout.rdbuf(old_output);
        std::cerr.rdbuf(old_errors);
    }
};

std::string check_entry(std::initializer_list<const char *> arguments, int expected_result,
                        std::string_view expected_output = {}, std::string_view expected_error = {},
                        bool expect_abort = false) {
    std::vector<std::string> storage{"flip_mpi_wave"};
    storage.insert(storage.end(), arguments.begin(), arguments.end());
    std::vector<char *> argv;
    for (auto &arg : storage) argv.push_back(arg.data());
    argv.push_back(nullptr);

    Capture captured;
    const int result = wave_main(static_cast<int>(storage.size()), argv.data());
    require(result == expected_result, "unexpected exit status: " + std::to_string(result));
    require(abort_code == (expect_abort ? 2 : 0), "unexpected MPI_Abort status");
    require(mpi_active == expect_abort, "unexpected MPI lifecycle");
    if (rank_under_test == 0 || expect_abort) {
        require(captured.output.view().contains(expected_output), "missing expected wave output");
        require(captured.errors.view().contains(expected_error),
                "unexpected diagnostics: " + captured.errors.str());
    }
    if (expected_error.empty()) require(captured.errors.view().empty(), "unexpected error output");
    if (fault == "initial" || fault == "step") {
        require(verification_calls == (fault == "initial" ? 1 : 2),
                "driver continued past verification failure");
        require(captured.output.view().empty(), "failed verification emitted a summary");
    }
    return captured.output.str();
}

void check_parse() {
    char program[] = "flip_mpi_wave";
    char verify[] = "--verify";
    char *argv[]{program, verify, nullptr};
    const auto defaults = parse(1, argv);
    require(defaults.scenario == -1 && defaults.steps == flip::wave::steps && !defaults.verify,
            "wrong default options");
    const auto verified = parse(2, argv);
    require(verified.scenario == -1 && verified.steps == flip::wave::steps && verified.verify,
            "wrong options for --verify alone");

    for (const std::string_view invalid : {"", "-1", "0", "1x", "999999999999999999999"}) {
        char scenario[] = "left";
        std::string count(invalid);
        char *invalid_argv[]{program, scenario, count.data(), nullptr};
        try {
            (void)parse(3, invalid_argv);
        } catch (const std::invalid_argument &error) {
            require(std::string_view(error.what()) == "step_count must be a positive integer",
                    "wrong step-count diagnostic");
            continue;
        }
        throw std::runtime_error("accepted invalid step count");
    }
}

void check_differences() {
    sim::Particles particles;
    particles.resize(2);
    particles.x = {0.25f, 0.75f};
    flip::LocalDomain local(true);
    flip::LocalDomain reference(true);
    local.reset(particles);
    reference.reset(particles);
    require(difference(local, reference).empty(), "identical domains differ");

    // Alter only the quantity under test in an otherwise identical domain.
    auto &ids = const_cast<std::vector<std::uint64_t> &>(local.ids());
    ids.front() = 1;
    require(difference(local, reference) == "particle IDs", "ID mismatch went undetected");
    ids.front() = 0;
    auto &markers = const_cast<sim::Particles &>(local.particles());
    for (auto *component : {&markers.x, &markers.y, &markers.z}) {
        const auto original = component->front();
        component->front() = original + 0.125f;
        require(difference(local, reference) == "particle positions", "position mismatch went undetected");
        component->front() = original;
    }
    for (auto *component : {&markers.vx, &markers.vy, &markers.vz}) {
        component->front() = -0.0f;
        require(difference(local, reference) == "particle velocities", "velocity bits went unchecked");
        component->front() = 0;
    }

    const Diagnostics baseline{};
    auto changed = baseline;
    changed.pressure_exchanges = 1;
    require(difference(changed, baseline) == "pressure exchange count", "pressure count went unchecked");
    for (const auto &[field, label] : std::array{
             std::pair{&Diagnostics::flux_mismatch, "seam flux mismatch"},
             std::pair{&Diagnostics::max_divergence, "max divergence"},
             std::pair{&Diagnostics::volume_flux, "volume flux"},
             std::pair{&Diagnostics::pressure_impulse, "pressure impulse"}}) {
        changed = baseline;
        changed.*field = 1;
        require(difference(changed, baseline) == label, label);
        changed.*field = std::numeric_limits<double>::infinity();
        require(difference(changed, changed) == label, "accepted matching non-finite diagnostics");
    }
    changed = baseline;
    changed.advected_momentum[2] = 1;
    require(difference(changed, baseline) == "advected momentum", "momentum mismatch went undetected");

    flip::SplitSimulation split;
    split.reset(particles);
    flip::LocalDomain endpoint(rank_under_test == 0);
    endpoint.reset(particles);
    const bool root = rank_under_test == 0;
    std::vector<unsigned char> seen(root ? 2 : 0);
    require(verify_step(endpoint, split, seen, scenarios[0], rank_under_test, 0),
            "valid global ID set failed verification");

    Capture captured;
    if (root) seen.resize(3);
    require(!verify_step(endpoint, split, seen, scenarios[0], rank_under_test, 0),
            "missing global ID went undetected");
    if (root) require(captured.errors.view().contains("missing particle ID"), "wrong missing-ID diagnostic");

    // Keep the local comparison valid while corrupting global conservation.
    if (root) seen.resize(1);
    auto &right_ids = const_cast<std::vector<std::uint64_t> &>(split.domain(false).ids());
    right_ids.front() = 0;
    if (!root) const_cast<std::vector<std::uint64_t> &>(endpoint.ids()).front() = 0;
    require(!verify_step(endpoint, split, seen, scenarios[0], rank_under_test, 0),
            "duplicate global ID went undetected");
    if (root) {
        require(captured.errors.view().contains("invalid or duplicate particle ID"),
                "wrong duplicate-ID diagnostic");
    }
}

void run_test() {
    if (fault == "comparisons") {
        int provided = MPI_THREAD_SINGLE;
        require(init_thread(nullptr, nullptr, MPI_THREAD_FUNNELED, &provided) == MPI_SUCCESS,
                "could not initialize MPI");
        check_parse();
        check_differences();
    } else if (fault == "all") {
        const auto output = check_entry({"all", "1", "--verify"}, 0, "verification PASS");
        if (rank_under_test == 0) {
            auto remaining = std::string_view(output);
            for (const auto scenario : scenarios) {
                require(remaining.starts_with(scenario.name), "missing or misordered wave case");
                constexpr std::string_view pass = "  verification PASS\n";
                const auto end = remaining.find(pass);
                require(end != std::string_view::npos, "wave case did not verify");
                remaining.remove_prefix(end + pass.size());
            }
            require(remaining.empty(), "unexpected extra wave case");
        }
    } else if (fault == "single") {
        const auto output = check_entry({"right", "1"}, 0, "right ");
        if (rank_under_test == 0) {
            require(output.starts_with("right ") && !output.contains("\nleft ") &&
                        !output.contains("\nrest ") && !output.contains("verification"),
                    "single unverified case ran unexpected work");
        }
    } else if (fault == "arguments") {
        check_entry({"bogus"}, 2, {}, "unknown wave case\nusage:");
    } else if (fault == "extra") {
        check_entry({"left", "1", "extra", "--verify"}, 2, {}, "too many arguments\nusage:");
    } else if (fault == "size") {
        check_entry({}, 2, {}, "requires exactly two MPI ranks");
    } else if (fault == "initial" || fault == "step") {
        check_entry({"rest", "1", "--verify"}, 1);
    } else if (fault == "init") {
        check_entry({}, 2);
    } else if (fault == "finalize") {
        check_entry({"rest", "1"}, 2, "rest ");
    } else if (fault == "rank") {
        check_entry({}, 2, {}, "flip_mpi_wave rank -1:", true);
    } else if (fault == "thread") {
        check_entry({}, 2, {}, "MPI_THREAD_FUNNELED is required", true);
    } else if (fault == "batch") {
        check_entry({}, 2, {}, "MPI peers use incompatible pressure batch sizes", true);
    } else if (fault == "unknown") {
        check_entry({"rest", "1"}, 2, {}, "unknown failure", true);
    } else if (fault == "rss") {
        check_entry({"rest", "1"}, 2, {}, "getrusage failed", true);
    } else {
        throw std::runtime_error("unknown driver test");
    }
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    fault = argv[1];
    try {
        run_test();
    } catch (const std::exception &error) {
        std::cerr << fault << " rank " << rank_under_test << ": " << error.what() << '\n';
        if (mpi_active) MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    return mpi_active && finalize() != MPI_SUCCESS ? 1 : 0;
}
