#include "coupling/world_coupler.hpp"

#include <algorithm>
#include <array>
#include <barrier>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <exception>
#include <thread>
#include <vector>

#include "coupling/adapters.hpp"
#include "flip/simulation.hpp"
#include "lbm/peer.hpp"
#include "lbm/solver.hpp"
#include "sim/transform.hpp"

namespace {

inline constexpr float half_cell = 0.5f;
inline constexpr double gravity_ms2 = 9.81;
inline constexpr double mach_limit = 0.3;

// In-process periodic 1D ring transport for testing M LbmPeer ranks on M
// threads with two-phase barrier synchronization.
class InProcessRingExchange {
 public:
  explicit InProcessRingExchange(int num_ranks)
      : num_ranks_(num_ranks),
        send_left_(static_cast<std::size_t>(num_ranks)),
        send_right_(static_cast<std::size_t>(num_ranks)),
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
      const auto r = static_cast<std::size_t>(rank_);
      ring_.send_left_[r].assign(send_left.begin(), send_left.end());
      ring_.send_right_[r].assign(send_right.begin(), send_right.end());
      ring_.publish_barrier_.arrive_and_wait();

      const auto left_rank = static_cast<std::size_t>(
          (rank_ - 1 + ring_.num_ranks_) % ring_.num_ranks_);
      const auto right_rank =
          static_cast<std::size_t>((rank_ + 1) % ring_.num_ranks_);
      recv_left = ring_.send_right_[left_rank];
      recv_right = ring_.send_left_[right_rank];
      ring_.consume_barrier_.arrive_and_wait();
    }

   private:
    InProcessRingExchange &ring_;
    int rank_;
  };

 private:
  int num_ranks_;
  std::vector<std::vector<double>> send_left_;
  std::vector<std::vector<double>> send_right_;
  std::barrier<> publish_barrier_;
  std::barrier<> consume_barrier_;
};

void seed_flip_block(flip::Simulation &sim, std::array<float, 3> origin,
                     std::array<float, 3> size, std::array<int, 3> samples) {
  auto &p = sim.particles;
  for (int k = 0; k < samples[2]; ++k) {
    for (int j = 0; j < samples[1]; ++j) {
      for (int i = 0; i < samples[0]; ++i) {
        p.x.push_back(origin[0] + (static_cast<float>(i) + half_cell) /
                                      static_cast<float>(samples[0]) * size[0]);
        p.y.push_back(origin[1] + (static_cast<float>(j) + half_cell) /
                                      static_cast<float>(samples[1]) * size[1]);
        p.z.push_back(origin[2] + (static_cast<float>(k) + half_cell) /
                                      static_cast<float>(samples[2]) * size[2]);
        p.vx.push_back(0.0f);
        p.vy.push_back(0.0f);
        p.vz.push_back(0.0f);
        for (auto *affine : {&p.c_ux, &p.c_uy, &p.c_uz, &p.c_vx, &p.c_vy,
                             &p.c_vz, &p.c_wx, &p.c_wy, &p.c_wz}) {
          affine->push_back(0.0f);
        }
      }
    }
  }
  sim.transfer_particles_to_grid();
}

void set_channel_walls(lbm::LbmPeer &peer) {
  const auto &lat = peer.global_lattice();
  for (int k = 0; k < lat.nz; ++k) {
    for (int j = 0; j < lat.ny; ++j) {
      if (j == 0 || j == lat.ny - 1 || k == 0 || k == lat.nz - 1) {
        for (int i = 0; i < lat.nx; ++i) peer.set_solid(i, j, k);
      }
    }
  }
}

void step_lbm_peers_parallel(std::vector<lbm::LbmPeer *> &peers, int substeps,
                             std::array<double, 3> body_accel_ms2) {
  std::vector<std::exception_ptr> errors(peers.size());
  std::vector<std::thread> workers;
  workers.reserve(peers.size());
  for (std::size_t idx = 0; idx < peers.size(); ++idx) {
    workers.emplace_back([&, idx] {
      try {
        for (int s = 0; s < substeps; ++s) {
          peers[idx]->step(body_accel_ms2);
        }
      } catch (...) {
        errors[idx] = std::current_exception();
      }
    });
  }
  for (auto &t : workers) t.join();
  for (const auto &err : errors) {
    if (err) std::rethrow_exception(err);
  }
}

double specific_mechanical_energy(const flip::Simulation &sim) {
  const auto &p = sim.particles;
  if (p.size() == 0) return 0.0;
  double total = 0.0;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const double v2 = static_cast<double>(p.vx[i]) * p.vx[i] +
                      static_cast<double>(p.vy[i]) * p.vy[i] +
                      static_cast<double>(p.vz[i]) * p.vz[i];
    total += 0.5 * v2 + gravity_ms2 * static_cast<double>(p.y[i]);
  }
  return total / static_cast<double>(p.size());
}

double mean_world_vx(const flip::Simulation &sim,
                     const sim::RigidTransform3D &transform) {
  const auto &p = sim.particles;
  if (p.size() == 0) return 0.0;
  double sum = 0.0;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const auto v_world = transform.vector_to_world({p.vx[i], p.vy[i], p.vz[i]});
    sum += static_cast<double>(v_world[0]);
  }
  return sum / static_cast<double>(p.size());
}

// Lightweight mock FieldParticipant for unit-testing WorldCoupler routing.
class ConstantFieldMock final : public coupling::FieldParticipant {
 public:
  ConstantFieldMock(coupling::WorldBox bounds, std::array<float, 3> velocity)
      : bounds_(bounds), velocity_(velocity) {}

  coupling::WorldBox world_bounds() const override { return bounds_; }

  void apply_coupled_obstacles(
      std::span<const coupling::ObstacleSample> obstacles) override {
    last_obstacle_count_ = obstacles.size();
  }

  void sample_world_velocities(
      std::span<const coupling::ForceQuery> queries,
      std::span<coupling::VelocityResponse> responses) const override {
    ++sample_calls_;
    for (std::size_t i = 0; i < queries.size(); ++i) {
      if (bounds_.contains(queries[i].position_m)) {
        responses[i] = coupling::VelocityResponse{velocity_, true};
      } else {
        responses[i] = coupling::VelocityResponse{};
      }
    }
  }

  std::size_t last_obstacle_count() const { return last_obstacle_count_; }
  int sample_calls() const { return sample_calls_; }

 private:
  coupling::WorldBox bounds_;
  std::array<float, 3> velocity_;
  std::size_t last_obstacle_count_ = 0;
  mutable int sample_calls_ = 0;
};

// Lightweight mock SurfaceParticipant representing a future SPH particle cloud.
class MockSphCloud final : public coupling::SurfaceParticipant {
 public:
  struct Particle {
    std::array<float, 3> pos{0.0f, 0.0f, 0.0f};
    std::array<float, 3> vel{0.0f, 0.0f, 0.0f};
    float radius_m = 0.03f;
  };

  explicit MockSphCloud(float drag_coefficient)
      : drag_coefficient_(drag_coefficient) {}

  void add_particle(std::array<float, 3> pos,
                    std::array<float, 3> vel = {0.0f, 0.0f, 0.0f},
                    float radius_m = 0.03f) {
    particles_.push_back(Particle{pos, vel, radius_m});
  }

  void clear_particles() { particles_.clear(); }

  const std::vector<Particle> &particles() const { return particles_; }

  coupling::WorldBox world_bounds() const override {
    if (particles_.empty()) {
      return coupling::WorldBox{{0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f}};
    }
    coupling::WorldBox box{particles_[0].pos, particles_[0].pos};
    for (const auto &pt : particles_) {
      for (int axis = 0; axis < 3; ++axis) {
        box.min[axis] = std::min(box.min[axis], pt.pos[axis] - pt.radius_m);
        box.max[axis] = std::max(box.max[axis], pt.pos[axis] + pt.radius_m);
      }
    }
    return box;
  }

  void export_obstacle_samples(
      std::vector<coupling::ObstacleSample> &out) override {
    out.clear();
    out.reserve(particles_.size());
    for (const auto &pt : particles_) {
      out.push_back(coupling::ObstacleSample{pt.pos, pt.vel, pt.radius_m});
    }
  }

  void export_force_queries(std::vector<coupling::ForceQuery> &out) override {
    out.clear();
    out.reserve(particles_.size());
    for (const auto &pt : particles_) {
      out.push_back(coupling::ForceQuery{pt.pos, pt.vel});
    }
  }

  void apply_velocity_responses(
      std::span<const coupling::VelocityResponse> responses,
      float dt) override {
    last_responses_.assign(responses.begin(), responses.end());
    for (std::size_t i = 0; i < responses.size() && i < particles_.size();
         ++i) {
      if (!responses[i].valid) continue;
      auto &v = particles_[i].vel;
      const float rx = responses[i].velocity_ms[0] - v[0];
      const float ry = responses[i].velocity_ms[1] - v[1];
      const float rz = responses[i].velocity_ms[2] - v[2];
      const float speed = std::sqrt(rx * rx + ry * ry + rz * rz);
      const float factor = drag_coefficient_ * speed * dt;
      const float alpha = factor / (1.0f + factor);
      v[0] += alpha * rx;
      v[1] += alpha * ry;
      v[2] += alpha * rz;
    }
  }

  const std::vector<coupling::VelocityResponse> &last_responses() const {
    return last_responses_;
  }

 private:
  float drag_coefficient_ = 1.0f;
  std::vector<Particle> particles_;
  std::vector<coupling::VelocityResponse> last_responses_;
};

}  // namespace

TEST_CASE("WorldCoupler filters by WorldBox overlap and averages multi-field",
          "[coupling][world_coupler]") {
  ConstantFieldMock field_left({{0.0f, 0.0f, 0.0f}, {1.0f, 1.0f, 1.0f}},
                               {2.0f, 0.0f, 0.0f});
  ConstantFieldMock field_overlap({{0.5f, 0.0f, 0.0f}, {1.5f, 1.0f, 1.0f}},
                                  {4.0f, 0.0f, 0.0f});
  ConstantFieldMock field_far({{5.0f, 0.0f, 0.0f}, {6.0f, 1.0f, 1.0f}},
                              {99.0f, 0.0f, 0.0f});

  MockSphCloud cloud(1.0f);
  cloud.add_particle({0.75f, 0.5f, 0.5f}, {0.0f, 0.0f, 0.0f}, 0.05f);

  coupling::WorldCoupler coupler;
  coupler.add_field(field_left);
  coupler.add_field(field_overlap);
  coupler.add_field(field_far);
  coupler.add_surface(cloud);

  coupler.exchange_obstacles();
  CHECK(field_left.last_obstacle_count() == 1);
  CHECK(field_overlap.last_obstacle_count() == 1);
  CHECK(field_far.last_obstacle_count() == 0);

  coupler.exchange_forces(0.01f);
  CHECK(field_left.sample_calls() == 1);
  CHECK(field_overlap.sample_calls() == 1);
  CHECK(field_far.sample_calls() == 0);
  REQUIRE(cloud.last_responses().size() == 1);
  REQUIRE(cloud.last_responses()[0].valid);
  // Mean of 2.0 and 4.0 from the two overlapping fields.
  CHECK(cloud.last_responses()[0].velocity_ms[0] == Catch::Approx(3.0f));
}

TEST_CASE("WorldCoupler M x N hydrostatic rest with rotated FLIP domain",
          "[coupling][world_coupler][lbm][flip]") {
  constexpr float h = 0.05f;
  constexpr float flip_dt = 0.008f;
  constexpr int lbm_substeps = 4;
  constexpr int num_lbm_ranks = 2;
  constexpr float rotation_angle_rad = 0.15f;

  const sim::Lattice3D air_lattice(16, 10, 8, h);
  const lbm::LbmUnits air_units{
      static_cast<double>(h),
      static_cast<double>(flip_dt) / static_cast<double>(lbm_substeps),
      1.225,
      0.0015,
      0.15,
  };

  InProcessRingExchange ring(num_lbm_ranks);
  InProcessRingExchange::Endpoint ep0(ring, 0);
  InProcessRingExchange::Endpoint ep1(ring, 1);
  lbm::LbmPeer air0(0, num_lbm_ranks, air_lattice, ep0, air_units);
  lbm::LbmPeer air1(1, num_lbm_ranks, air_lattice, ep1, air_units);
  set_channel_walls(air0);
  set_channel_walls(air1);

  coupling::LbmFieldAdapter air_adapter0(air0);
  coupling::LbmFieldAdapter air_adapter1(air1);

  flip::Simulation water0(sim::Lattice3D(6, 7, 6, h));
  flip::Simulation water1(sim::Lattice3D(6, 7, 6, h));
  seed_flip_block(water0, {0.0f, 0.0f, 0.0f}, {0.30f, 0.15f, 0.30f},
                  {12, 6, 12});
  seed_flip_block(water1, {0.0f, 0.0f, 0.0f}, {0.30f, 0.15f, 0.30f},
                  {12, 6, 12});

  const auto xform0 = sim::RigidTransform3D::translation({0.05f, 0.05f, 0.05f});
  const auto xform1 = sim::RigidTransform3D::rotation_z(rotation_angle_rad,
                                                        {0.42f, 0.06f, 0.05f});
  coupling::FlipSurfaceAdapter water_adapter0(water0, xform0, 0.4f);
  coupling::FlipSurfaceAdapter water_adapter1(water1, xform1, 0.4f);

  coupling::WorldCoupler coupler;
  coupler.add_field(air_adapter0);
  coupler.add_field(air_adapter1);
  coupler.add_surface(water_adapter0);
  coupler.add_surface(water_adapter1);

  std::vector<lbm::LbmPeer *> peers{&air0, &air1};
  const std::size_t n0 = water0.particles.size();
  const std::size_t n1 = water1.particles.size();

  for (int step = 0; step < 20; ++step) {
    coupler.exchange_obstacles();
    step_lbm_peers_parallel(peers, lbm_substeps, {0.0, 0.0, 0.0});
    coupler.exchange_forces(flip_dt);
    water0.step(flip_dt);
    water1.step(flip_dt);

    REQUIRE(water0.particles.size() == n0);
    REQUIRE(water1.particles.size() == n1);
    const auto w0 = water0.diagnostics();
    const auto w1 = water1.diagnostics();
    const auto a0 = air0.diagnostics();
    const auto a1 = air1.diagnostics();
    CHECK(w0.max_speed < 0.05f);
    CHECK(w1.max_speed < 0.05f);
    CHECK(w0.max_abs_divergence < 5e-3f);
    CHECK(w1.max_abs_divergence < 5e-3f);
    CHECK(a0.max_speed_ms < 0.05);
    CHECK(a1.max_speed_ms < 0.05);
  }
}

TEST_CASE(
    "WorldCoupler M x N crosswind deflects axis-aligned and rotated FLIP "
    "domains stably",
    "[coupling][world_coupler][lbm][flip]") {
  constexpr float h = 0.05f;
  constexpr float flip_dt = 0.008f;
  constexpr int lbm_substeps = 4;
  constexpr int num_lbm_ranks = 2;
  constexpr int coupled_steps = 30;
  constexpr float rotation_angle_rad = 0.15f;
  constexpr float drag_coeff = 0.6f;
  constexpr std::array<double, 3> wind_accel_ms2{2.5, 0.0, 0.0};

  const sim::Lattice3D air_lattice(16, 10, 8, h);
  const lbm::LbmUnits air_units{
      static_cast<double>(h),
      static_cast<double>(flip_dt) / static_cast<double>(lbm_substeps),
      1.225,
      0.0015,
      0.15,
  };

  InProcessRingExchange ring(num_lbm_ranks);
  InProcessRingExchange::Endpoint ep0(ring, 0);
  InProcessRingExchange::Endpoint ep1(ring, 1);
  lbm::LbmPeer air0(0, num_lbm_ranks, air_lattice, ep0, air_units);
  lbm::LbmPeer air1(1, num_lbm_ranks, air_lattice, ep1, air_units);
  set_channel_walls(air0);
  set_channel_walls(air1);

  coupling::LbmFieldAdapter air_adapter0(air0);
  coupling::LbmFieldAdapter air_adapter1(air1);

  flip::Simulation water0(sim::Lattice3D(6, 7, 6, h));
  flip::Simulation water1(sim::Lattice3D(6, 7, 6, h));
  seed_flip_block(water0, {0.0f, 0.0f, 0.0f}, {0.30f, 0.15f, 0.30f},
                  {12, 6, 12});
  seed_flip_block(water1, {0.0f, 0.0f, 0.0f}, {0.30f, 0.15f, 0.30f},
                  {12, 6, 12});

  const auto xform0 = sim::RigidTransform3D::translation({0.05f, 0.05f, 0.05f});
  const auto xform1 = sim::RigidTransform3D::rotation_z(rotation_angle_rad,
                                                        {0.42f, 0.06f, 0.05f});
  coupling::FlipSurfaceAdapter water_adapter0(water0, xform0, drag_coeff);
  coupling::FlipSurfaceAdapter water_adapter1(water1, xform1, drag_coeff);

  coupling::WorldCoupler coupler;
  coupler.add_field(air_adapter0);
  coupler.add_field(air_adapter1);
  coupler.add_surface(water_adapter0);
  coupler.add_surface(water_adapter1);

  std::vector<lbm::LbmPeer *> peers{&air0, &air1};
  const double initial_energy0 = specific_mechanical_energy(water0);
  const double initial_energy1 = specific_mechanical_energy(water1);

  for (int step = 0; step < coupled_steps; ++step) {
    coupler.exchange_obstacles();
    step_lbm_peers_parallel(peers, lbm_substeps, wind_accel_ms2);
    coupler.exchange_forces(flip_dt);
    water0.step(flip_dt);
    water1.step(flip_dt);

    const auto w0 = water0.diagnostics();
    const auto w1 = water1.diagnostics();
    const auto a0 = air0.diagnostics();
    const auto a1 = air1.diagnostics();
    const double mach0 = a0.max_speed_lb * std::sqrt(lbm::inv_cs_squared);
    const double mach1 = a1.max_speed_lb * std::sqrt(lbm::inv_cs_squared);

    REQUIRE(std::isfinite(w0.max_speed));
    REQUIRE(std::isfinite(w1.max_speed));
    REQUIRE(std::isfinite(a0.max_speed_ms));
    REQUIRE(std::isfinite(a1.max_speed_ms));
    CHECK(w0.max_speed < 4.0f);
    CHECK(w1.max_speed < 4.0f);
    CHECK(w0.max_abs_divergence < 5e-3f);
    CHECK(w1.max_abs_divergence < 5e-3f);
    CHECK(mach0 < mach_limit);
    CHECK(mach1 < mach_limit);
    // Mechanical energy remains bounded (no exponential blow-up).
    CHECK(specific_mechanical_energy(water0) < initial_energy0 + 5.0);
    CHECK(specific_mechanical_energy(water1) < initial_energy1 + 5.0);
  }

  CHECK(air0.diagnostics().max_speed_ms > 0.2);
  CHECK(air1.diagnostics().max_speed_ms > 0.2);
  CHECK(mean_world_vx(water0, xform0) > 1e-4);
  CHECK(mean_world_vx(water1, xform1) > 1e-4);
}

TEST_CASE("WorldCoupler extensibility with mock SPH particle cloud",
          "[coupling][world_coupler][lbm]") {
  constexpr float h = 0.05f;
  constexpr float dt = 0.008f;
  constexpr int lbm_substeps = 4;
  constexpr int num_lbm_ranks = 2;
  constexpr std::array<double, 3> wind_accel_ms2{3.0, 0.0, 0.0};

  const sim::Lattice3D air_lattice(16, 10, 8, h);
  const lbm::LbmUnits air_units{
      static_cast<double>(h),
      static_cast<double>(dt) / static_cast<double>(lbm_substeps),
      1.225,
      0.0015,
      0.15,
  };

  InProcessRingExchange ring(num_lbm_ranks);
  InProcessRingExchange::Endpoint ep0(ring, 0);
  InProcessRingExchange::Endpoint ep1(ring, 1);
  lbm::LbmPeer air0(0, num_lbm_ranks, air_lattice, ep0, air_units);
  lbm::LbmPeer air1(1, num_lbm_ranks, air_lattice, ep1, air_units);
  set_channel_walls(air0);
  set_channel_walls(air1);

  coupling::LbmFieldAdapter air_adapter0(air0);
  coupling::LbmFieldAdapter air_adapter1(air1);

  MockSphCloud sph_cloud(2.0f);
  // Place a small obstacle cluster spanning across the x = 0.40 m rank seam.
  sph_cloud.add_particle({0.375f, 0.225f, 0.175f}, {0.0f, 0.0f, 0.0f}, 0.04f);
  sph_cloud.add_particle({0.425f, 0.225f, 0.175f}, {0.0f, 0.0f, 0.0f}, 0.04f);
  sph_cloud.add_particle({0.375f, 0.275f, 0.225f}, {0.0f, 0.0f, 0.0f}, 0.04f);
  sph_cloud.add_particle({0.425f, 0.275f, 0.225f}, {0.0f, 0.0f, 0.0f}, 0.04f);

  coupling::WorldCoupler coupler;
  coupler.add_field(air_adapter0);
  coupler.add_field(air_adapter1);
  coupler.add_surface(sph_cloud);

  std::vector<lbm::LbmPeer *> peers{&air0, &air1};

  for (int step = 0; step < 20; ++step) {
    coupler.exchange_obstacles();
    if (step == 0) {
      // Obstacles from the mock SPH cloud block air cells on both LBM slabs.
      CHECK(air_adapter0.coupled_solid_count() > 0);
      CHECK(air_adapter1.coupled_solid_count() > 0);
    }
    step_lbm_peers_parallel(peers, lbm_substeps, wind_accel_ms2);
    coupler.exchange_forces(dt);

    const double mach0 =
        air0.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
    const double mach1 =
        air1.diagnostics().max_speed_lb * std::sqrt(lbm::inv_cs_squared);
    CHECK(mach0 < mach_limit);
    CHECK(mach1 < mach_limit);
  }

  // Verify wind accelerates all mock SPH particles in +x with bounded speed.
  double mean_vx = 0.0;
  for (const auto &pt : sph_cloud.particles()) {
    CHECK(std::isfinite(pt.vel[0]));
    CHECK(pt.vel[0] > 0.01f);
    CHECK(pt.vel[0] < 10.0f);
    mean_vx += static_cast<double>(pt.vel[0]);
  }
  mean_vx /= static_cast<double>(sph_cloud.particles().size());
  CHECK(mean_vx > 0.01);

  // Removing obstacles refills previously blocked LBM cells back to fluid.
  sph_cloud.clear_particles();
  coupler.exchange_obstacles();
  CHECK(air_adapter0.coupled_solid_count() == 0);
  CHECK(air_adapter1.coupled_solid_count() == 0);
}

TEST_CASE("Distributed LBM velocity sampling matches the full seam stencil",
          "[coupling][lbm]") {
  constexpr float h = 0.0625f;
  const sim::Lattice3D lattice(8, 6, 6, h);
  const lbm::LbmUnits units{h, 0.002, 1.225, 0.0015, 0.15};
  lbm::LbmSolver single(lattice, units);
  InProcessRingExchange ring(2);
  InProcessRingExchange::Endpoint left_endpoint(ring, 0);
  InProcessRingExchange::Endpoint right_endpoint(ring, 1);
  lbm::LbmPeer left(0, 2, lattice, left_endpoint, units);
  lbm::LbmPeer right(1, 2, lattice, right_endpoint, units);
  single.reset(1.0, {0.25, 0.0, 0.0});
  left.reset(1.0, {0.25, 0.0, 0.0});
  right.reset(1.0, {0.25, 0.0, 0.0});

  // A moving solid drops unequal trilinear weights from the slabs and
  // generates a nonuniform velocity stencil.
  single.set_solid(3, 2, 2, {0.0, 0.3, 0.0});
  left.set_solid(3, 2, 2, {0.0, 0.3, 0.0});
  right.set_solid(3, 2, 2, {0.0, 0.3, 0.0});
  single.set_solid(0, 2, 2, {0.0, -0.3, 0.0});
  left.set_solid(0, 2, 2, {0.0, -0.3, 0.0});
  right.set_solid(0, 2, 2, {0.0, -0.3, 0.0});
  single.step();
  std::vector<lbm::LbmPeer *> peers{&left, &right};
  step_lbm_peers_parallel(peers, 1, {});

  coupling::LbmFieldAdapter single_field(single);
  coupling::LbmFieldAdapter left_field(left);
  coupling::LbmFieldAdapter right_field(right);
  MockSphCloud reference(0.0f);
  MockSphCloud distributed(0.0f);
  coupling::WorldCoupler single_coupler;
  single_coupler.add_field(single_field);
  single_coupler.add_surface(reference);
  coupling::WorldCoupler distributed_coupler;
  distributed_coupler.add_field(left_field);
  distributed_coupler.add_field(right_field);
  distributed_coupler.add_surface(distributed);

  // Independently route each point with a zero-radius box, including points
  // either side of the seam and the fallback at a solid cell center.
  for (const auto point : {std::array{4.0f * h, 2.75f * h, 2.875f * h},
                           std::array{3.875f * h, 2.75f * h, 2.875f * h},
                           std::array{4.125f * h, 2.75f * h, 2.875f * h},
                           std::array{0.125f * h, 2.75f * h, 2.875f * h},
                           std::array{7.875f * h, 2.75f * h, 2.875f * h},
                           std::array{3.5f * h, 2.5f * h, 2.5f * h}}) {
    CAPTURE(point);
    reference.clear_particles();
    distributed.clear_particles();
    reference.add_particle(point, {}, 0.0f);
    distributed.add_particle(point, {}, 0.0f);
    single_coupler.exchange_forces(0.002f);
    distributed_coupler.exchange_forces(0.002f);
    const auto &expected = reference.last_responses().front();
    const auto &actual = distributed.last_responses().front();
    REQUIRE(expected.valid);
    REQUIRE(actual.valid);
    for (int axis = 0; axis < 3; ++axis) {
      CHECK(std::abs(actual.velocity_ms[axis] - expected.velocity_ms[axis]) <
            1.0e-6f);
    }
  }
}
