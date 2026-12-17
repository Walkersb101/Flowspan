#include "lbm/peer.hpp"

#include <algorithm>
#include <barrier>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <thread>
#include <vector>

#include "lbm/solver.hpp"

namespace {

// In-process periodic 1D ring transport for testing M LbmPeer ranks on
// M threads with exact two-phase barrier synchronization.
class InProcessRingExchange {
 public:
  explicit InProcessRingExchange(int num_ranks)
      : num_ranks_(num_ranks),
        send_left_(num_ranks),
        send_right_(num_ranks),
        publish_barrier_(num_ranks),
        consume_barrier_(num_ranks) {}

  class Endpoint final : public lbm::LbmHaloExchange {
   public:
    Endpoint(InProcessRingExchange &ring, int rank)
        : ring_(ring), rank_(rank) {}

    void exchange(std::span<const double> send_left,
                  std::span<const double> send_right,
                  std::vector<double> &recv_left,
                  std::vector<double> &recv_right) override {
      ring_.send_left_[rank_].assign(send_left.begin(), send_left.end());
      ring_.send_right_[rank_].assign(send_right.begin(), send_right.end());
      ring_.publish_barrier_.arrive_and_wait();

      const int left_rank = (rank_ - 1 + ring_.num_ranks_) % ring_.num_ranks_;
      const int right_rank = (rank_ + 1) % ring_.num_ranks_;
      recv_left = ring_.send_right_[left_rank];
      recv_right = ring_.send_left_[right_rank];
      ring_.consume_barrier_.arrive_and_wait();
    }

   private:
    InProcessRingExchange &ring_;
    int rank_;
  };

  template <typename Fn>
  void run_ranks(Fn &&fn) {
    std::vector<Endpoint> endpoints;
    endpoints.reserve(num_ranks_);
    for (int r = 0; r < num_ranks_; ++r) endpoints.emplace_back(*this, r);

    std::vector<std::exception_ptr> errors(num_ranks_);
    std::vector<std::thread> workers;
    workers.reserve(num_ranks_);
    for (int r = 0; r < num_ranks_; ++r) {
      workers.emplace_back([&, r] {
        try {
          fn(r, endpoints[r]);
        } catch (...) {
          errors[r] = std::current_exception();
        }
      });
    }
    for (auto &t : workers) t.join();
    for (const auto &err : errors) {
      if (err) std::rethrow_exception(err);
    }
  }

 private:
  int num_ranks_;
  std::vector<std::vector<double>> send_left_;
  std::vector<std::vector<double>> send_right_;
  std::barrier<> publish_barrier_;
  std::barrier<> consume_barrier_;
};

double max_velocity_diff_against_reference(const lbm::LbmPeer &peer,
                                           const lbm::LbmSolver &ref) {
  const auto &lat = peer.global_lattice();
  double max_diff = 0.0;
  for (int k = 0; k < lat.nz; ++k) {
    for (int j = 0; j < lat.ny; ++j) {
      for (int li = 0; li < peer.nx_local(); ++li) {
        const int gi = peer.x_offset() + li;
        const auto u_peer = peer.velocity_ms(li, j, k);
        const auto u_ref = ref.velocity_ms(gi, j, k);
        for (int axis = 0; axis < 3; ++axis) {
          max_diff = std::max(max_diff, std::abs(u_peer[axis] - u_ref[axis]));
        }
      }
    }
  }
  return max_diff;
}

}  // namespace

TEST_CASE(
    "LbmPeer keeps resting fluid calm and conserves mass for 2 and 3 "
    "peers",
    "[lbm]") {
  constexpr int nx = 10, ny = 8, nz = 8;
  constexpr double dx = 0.05;
  constexpr double dt = 1.0e-3;
  constexpr double rho_ref = 1.225;
  constexpr double nu = 1.0e-3;
  constexpr int steps = 50;
  constexpr double rest_speed_tol_ms = 1.0e-12;
  constexpr double mass_tol = 1.0e-12;

  const sim::Lattice3D lattice(nx, ny, nz, static_cast<float>(dx));
  const lbm::LbmUnits units{dx, dt, rho_ref, nu};

  for (int num_ranks : {2, 3}) {
    InProcessRingExchange ring(num_ranks);
    std::vector<lbm::LbmDiagnostics> initial_diags(num_ranks);
    std::vector<lbm::LbmDiagnostics> final_diags(num_ranks);

    ring.run_ranks([&](int rank, lbm::LbmHaloExchange &exchange) {
      lbm::LbmPeer peer(rank, num_ranks, lattice, exchange, units);
      for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
          for (int i = 0; i < nx; ++i) {
            if (j == 0 || j == ny - 1 || k == 0 || k == nz - 1)
              peer.set_solid(i, j, k);
          }
        }
      }
      initial_diags[rank] = peer.diagnostics();
      for (int s = 0; s < steps; ++s) peer.step();
      final_diags[rank] = peer.diagnostics();
    });

    double initial_mass = 0.0;
    double final_mass = 0.0;
    double max_speed = 0.0;
    for (int r = 0; r < num_ranks; ++r) {
      initial_mass += initial_diags[r].total_mass_lb;
      final_mass += final_diags[r].total_mass_lb;
      max_speed = std::max(max_speed, final_diags[r].max_speed_ms);
    }
    CHECK(final_mass == Catch::Approx(initial_mass).margin(mass_tol));
    CHECK(max_speed < rest_speed_tol_ms);
  }
}

TEST_CASE(
    "LbmPeer Poiseuille channel matches single-rank LbmSolver for 2 and "
    "3 peers",
    "[lbm]") {
  constexpr int nx = 10, ny = 12, nz = 4;
  constexpr double dx = 0.05;
  constexpr double dt = 0.005;
  constexpr double rho_ref = 1.225;
  constexpr double nu = 0.02;
  constexpr double gx = 0.05;
  constexpr int steps = 100;
  constexpr double exact_vel_tol_ms = 1.0e-12;

  const sim::Lattice3D lattice(nx, ny, nz, static_cast<float>(dx));
  const lbm::LbmUnits units{dx, dt, rho_ref, nu};

  lbm::LbmSolver reference(lattice, units);
  for (int k = 0; k < nz; ++k) {
    for (int i = 0; i < nx; ++i) {
      reference.set_solid(i, 0, k);
      reference.set_solid(i, ny - 1, k);
    }
  }
  for (int s = 0; s < steps; ++s) reference.step({gx, 0.0, 0.0});
  REQUIRE(reference.diagnostics().max_speed_ms > 0.01);

  for (int num_ranks : {2, 3}) {
    InProcessRingExchange ring(num_ranks);
    std::vector<double> rank_max_diffs(num_ranks, 0.0);

    ring.run_ranks([&](int rank, lbm::LbmHaloExchange &exchange) {
      lbm::LbmPeer peer(rank, num_ranks, lattice, exchange, units);
      for (int k = 0; k < nz; ++k) {
        for (int i = 0; i < nx; ++i) {
          peer.set_solid(i, 0, k);
          peer.set_solid(i, ny - 1, k);
        }
      }
      for (int s = 0; s < steps; ++s) peer.step({gx, 0.0, 0.0});
      rank_max_diffs[rank] =
          max_velocity_diff_against_reference(peer, reference);
    });

    double global_max_diff = 0.0;
    for (double d : rank_max_diffs)
      global_max_diff = std::max(global_max_diff, d);
    CHECK(global_max_diff < exact_vel_tol_ms);
  }
}

TEST_CASE(
    "LbmPeer Smagorinsky LES around boundary-straddling bluff body "
    "matches single-rank LbmSolver",
    "[lbm]") {
  constexpr int nx = 24, ny = 14, nz = 10;
  constexpr double dx = 0.05;
  constexpr double dt = 0.002;
  constexpr double rho_ref = 1.225;
  constexpr double nu = 0.0005;
  constexpr double smagorinsky_cs = 0.15;
  constexpr double gx = 2.0;
  constexpr int steps = 200;
  constexpr int num_ranks = 2;
  constexpr double mach_limit = 0.3;
  constexpr double lattice_sound_speed = 0.57735026918962576;
  constexpr double exact_vel_tol_ms = 1.0e-12;

  const sim::Lattice3D lattice(nx, ny, nz, static_cast<float>(dx));
  const lbm::LbmUnits units{dx, dt, rho_ref, nu, smagorinsky_cs};
  const double speed_limit_ms =
      mach_limit * lattice_sound_speed * units.velocity_scale_ms();

  // Rank seam is between global i = 11 (rank 0) and i = 12 (rank 1).
  // Place the bluff body at i in [10, 14) so it straddles the rank boundary.
  auto is_solid = [&](int i, int j, int k) {
    const bool wall = (j == 0 || j == ny - 1 || k == 0 || k == nz - 1);
    const bool body = (i >= 10 && i < 14 && j >= 5 && j < 9 && k >= 3 && k < 7);
    return wall || body;
  };

  lbm::LbmSolver reference(lattice, units);
  for (int k = 0; k < nz; ++k)
    for (int j = 0; j < ny; ++j)
      for (int i = 0; i < nx; ++i)
        if (is_solid(i, j, k)) reference.set_solid(i, j, k);
  for (int s = 0; s < steps; ++s) reference.step({gx, 0.0, 0.0});

  InProcessRingExchange ring(num_ranks);
  std::vector<double> rank_max_diffs(num_ranks, 0.0);
  std::vector<double> rank_max_speed_ms(num_ranks, 0.0);
  std::vector<bool> rank_finite(num_ranks, true);

  ring.run_ranks([&](int rank, lbm::LbmHaloExchange &exchange) {
    lbm::LbmPeer peer(rank, num_ranks, lattice, exchange, units);
    for (int k = 0; k < nz; ++k)
      for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i)
          if (is_solid(i, j, k)) peer.set_solid(i, j, k);

    for (int s = 0; s < steps; ++s) {
      peer.step({gx, 0.0, 0.0});
      const auto d = peer.diagnostics();
      if (!std::isfinite(d.kinetic_energy_lb) ||
          !std::isfinite(d.max_speed_ms)) {
        rank_finite[rank] = false;
      }
      rank_max_speed_ms[rank] =
          std::max(rank_max_speed_ms[rank], d.max_speed_ms);
    }
    rank_max_diffs[rank] = max_velocity_diff_against_reference(peer, reference);
  });

  for (int r = 0; r < num_ranks; ++r) {
    CHECK(rank_finite[r]);
    CHECK(rank_max_speed_ms[r] < speed_limit_ms);
    CHECK(rank_max_diffs[r] < exact_vel_tol_ms);
  }
  CHECK(std::max(rank_max_speed_ms[0], rank_max_speed_ms[1]) > 0.05);
}

TEST_CASE("LbmPeer validates rank bounds, slab decomposition, and halo size",
          "[lbm]") {
  struct BadExchange final : lbm::LbmHaloExchange {
    void exchange(std::span<const double>, std::span<const double>,
                  std::vector<double> &recv_left,
                  std::vector<double> &recv_right) override {
      recv_left.clear();
      recv_right.clear();
    }
  };
  BadExchange bad_exchange;
  const sim::Lattice3D lat(4, 4, 4, 0.05f);

  CHECK_THROWS_AS(lbm::LbmPeer(0, 0, lat, bad_exchange), std::invalid_argument);
  CHECK_THROWS_AS(lbm::LbmPeer(-1, 2, lat, bad_exchange),
                  std::invalid_argument);
  CHECK_THROWS_AS(lbm::LbmPeer(2, 2, lat, bad_exchange), std::invalid_argument);
  CHECK_THROWS_AS(lbm::LbmPeer(0, 5, lat, bad_exchange), std::invalid_argument);

  lbm::LbmPeer peer(0, 2, lat, bad_exchange);
  CHECK_THROWS_AS(peer.step(), std::runtime_error);
}
