#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "flip/chimera.hpp"
#include "flip/simulation.hpp"
#include "invariants.hpp"

namespace {

// Angular momentum about the z-axis through `center`:
//   L_z = sum_p ((x_p - cx) * vy_p - (y_p - cy) * vx_p).
double angular_momentum_z(const flip::Particles &particles,
                          std::array<float, 3> center) {
  double total = 0.0;
  for (std::size_t p = 0; p < particles.size(); ++p) {
    const double rx = double(particles.x[p]) - center[0];
    const double ry = double(particles.y[p]) - center[1];
    total += rx * double(particles.vy[p]) - ry * double(particles.vx[p]);
  }
  return total;
}

void seed_rigid_rotation(flip::Particles &particles,
                         std::array<float, 3> center, float half_extent,
                         int samples_per_axis, float omega) {
  const std::size_t count =
      std::size_t(samples_per_axis) * samples_per_axis * samples_per_axis;
  particles.resize(count);
  constexpr float half = 0.5f;
  const float span = 2.0f * half_extent;
  std::size_t idx = 0;
  for (int k = 0; k < samples_per_axis; ++k) {
    for (int j = 0; j < samples_per_axis; ++j) {
      for (int i = 0; i < samples_per_axis; ++i, ++idx) {
        const float x = center[0] - half_extent +
                        (float(i) + half) / float(samples_per_axis) * span;
        const float y = center[1] - half_extent +
                        (float(j) + half) / float(samples_per_axis) * span;
        const float z = center[2] - half_extent +
                        (float(k) + half) / float(samples_per_axis) * span;
        particles.x[idx] = x;
        particles.y[idx] = y;
        particles.z[idx] = z;
        // Rigid-body rotation v = omega x (x - center) with omega = (0, 0, w):
        //   vx = -w * (y - cy), vy = w * (x - cx), vz = 0.
        particles.vx[idx] = -omega * (y - center[1]);
        particles.vy[idx] = omega * (x - center[0]);
        particles.vz[idx] = 0.0f;
        // Exact velocity-gradient matrix C = grad v:
        //   c_u = (0, -w, 0), c_v = (w, 0, 0), c_w = (0, 0, 0).
        particles.c_uy[idx] = -omega;
        particles.c_vx[idx] = omega;
      }
    }
  }
}

void seed_shifted_block(flip::Particles &particles, std::array<float, 3> origin,
                        std::array<float, 3> size, std::array<int, 3> samples,
                        std::array<float, 3> velocity) {
  const std::size_t count = std::size_t(samples[0]) * samples[1] * samples[2];
  particles.resize(count);
  constexpr float half = 0.5f;
  std::size_t idx = 0;
  for (int k = 0; k < samples[2]; ++k) {
    for (int j = 0; j < samples[1]; ++j) {
      for (int i = 0; i < samples[0]; ++i, ++idx) {
        particles.x[idx] =
            origin[0] + (float(i) + half) / float(samples[0]) * size[0];
        particles.y[idx] =
            origin[1] + (float(j) + half) / float(samples[1]) * size[1];
        particles.z[idx] =
            origin[2] + (float(k) + half) / float(samples[2]) * size[2];
        particles.vx[idx] = velocity[0];
        particles.vy[idx] = velocity[1];
        particles.vz[idx] = velocity[2];
      }
    }
  }
}

}  // namespace

TEST_CASE("Particles affine storage supports clear, reserve, resize, validate",
          "[flip][apic]") {
  flip::Particles particles;
  particles.reserve(16);
  CHECK(particles.size() == 0);
  particles.resize(8);
  CHECK(particles.size() == 8);
  CHECK(particles.c_ux.size() == 8);
  CHECK(particles.c_wz.size() == 8);
  for (std::size_t i = 0; i < particles.size(); ++i) {
    CHECK(particles.c_ux[i] == 0.0f);
    CHECK(particles.c_vy[i] == 0.0f);
    CHECK(particles.c_wz[i] == 0.0f);
  }
  CHECK_NOTHROW(particles.validate());

  particles.c_vy.pop_back();
  CHECK_THROWS_AS(particles.validate(), std::invalid_argument);

  particles.clear();
  CHECK(particles.size() == 0);
  CHECK(particles.c_ux.empty());
  CHECK(particles.c_vy.empty());
  CHECK_NOTHROW(particles.validate());

  // Non-finite affine entries are rejected by APIC P2G transfer.
  flip::Simulation sim(16);
  sim.transfer_mode = flip::TransferMode::apic;
  sim.particles.resize(1);
  sim.particles.x[0] = 0.5f;
  sim.particles.y[0] = 0.5f;
  sim.particles.z[0] = 0.5f;
  sim.particles.c_ux[0] = std::numeric_limits<float>::quiet_NaN();
  CHECK_THROWS_AS(sim.transfer_particles_to_grid(), std::invalid_argument);
}

TEST_CASE("APIC preserves rigid-body angular momentum far better than PIC",
          "[flip][apic]") {
  constexpr int resolution = 24;
  constexpr std::array<float, 3> center{0.5f, 0.5f, 0.5f};
  constexpr float half_extent = 0.25f;
  // Two particles per cell per axis (standard FLIP/APIC seeding) so PIC
  // diffuses the linear velocity gradient across neighboring faces.
  constexpr int samples_per_axis = 24;
  constexpr float omega = 2.5f;
  constexpr int transfer_cycles = 20;

  flip::Simulation apic_sim(resolution);
  apic_sim.transfer_mode = flip::TransferMode::apic;
  seed_rigid_rotation(apic_sim.particles, center, half_extent, samples_per_axis,
                      omega);

  flip::Simulation pic_sim(resolution);
  pic_sim.transfer_mode = flip::TransferMode::flip;
  pic_sim.flip_ratio = 0.0f;
  seed_rigid_rotation(pic_sim.particles, center, half_extent, samples_per_axis,
                      omega);

  const double initial_lz = angular_momentum_z(apic_sim.particles, center);
  REQUIRE(initial_lz > 0.0);

  for (int cycle = 0; cycle < transfer_cycles; ++cycle) {
    apic_sim.transfer_particles_to_grid();
    apic_sim.transfer_grid_to_particles(0.0f);

    pic_sim.transfer_particles_to_grid();
    pic_sim.grid.previous.u.values = pic_sim.grid.velocity.u.values;
    pic_sim.grid.previous.v.values = pic_sim.grid.velocity.v.values;
    pic_sim.grid.previous.w.values = pic_sim.grid.velocity.w.values;
    pic_sim.transfer_grid_to_particles(0.0f);
  }

  const double apic_lz = angular_momentum_z(apic_sim.particles, center);
  const double pic_lz = angular_momentum_z(pic_sim.particles, center);
  const double apic_rel_err = std::abs(apic_lz - initial_lz) / initial_lz;
  const double pic_rel_err = std::abs(pic_lz - initial_lz) / initial_lz;

  // Trilinear APIC reproduces linear velocity fields exactly on interior faces.
  CHECK(apic_rel_err < 1e-4);
  // Pure PIC dissipates angular momentum substantially over 20 cycles.
  CHECK(pic_rel_err > 0.15);
  CHECK(apic_rel_err < pic_rel_err * 1e-3);
}

TEST_CASE("APIC keeps a hydrostatic pool at rest", "[flip][apic]") {
  constexpr int resolution = 32;
  constexpr float dt = 1.0f / 240.0f;
  constexpr int steps = 8;

  flip::Simulation sim(resolution);
  sim.transfer_mode = flip::TransferMode::apic;
  flip::Scenario pool;
  pool.origin = {0.0f, 0.0f, 0.0f};
  pool.size = {1.0f, 0.25f, 1.0f};
  pool.samples = {64, 16, 64};
  pool.velocity = {0.0f, 0.0f, 0.0f};
  sim.reset(pool);

  for (int step = 0; step < steps; ++step) sim.step(dt);

  const auto diag = sim.diagnostics();
  CHECK(diag.max_abs_divergence < 1e-4f);
  CHECK(diag.max_speed < 1e-4f);
}

TEST_CASE("APIC dam-break obeys physical energy and speed bounds",
          "[flip][apic]") {
  constexpr int resolution = 24;
  constexpr float dt = 1.0f / 120.0f;
  constexpr int steps = 40;
  // Block top starts at y = 0.85 m (free-fall speed ~4.1 m/s; floor-impact
  // splash jets reach ~5.8 m/s). Guard against unphysical blow-up.
  constexpr float max_physical_speed = 6.5f;
  constexpr double energy_growth_tolerance = 1.05;
  constexpr float divergence_tolerance = 5e-3f;

  flip::Simulation sim(resolution);
  sim.transfer_mode = flip::TransferMode::apic;
  flip::Scenario block;
  block.origin = {0.1f, 0.35f, 0.25f};
  block.size = {0.5f, 0.5f, 0.5f};
  block.samples = {16, 16, 16};
  block.velocity = {0.15f, 0.0f, 0.0f};
  sim.reset(block);

  const auto identity = sim::RigidTransform3D::identity();
  const double initial_energy =
      flip::test::specific_mechanical_energy(sim.particles, identity);
  REQUIRE(initial_energy > 0.0);

  for (int step = 0; step < steps; ++step) {
    sim.step(dt);
    const auto diag = sim.diagnostics();
    CHECK(std::isfinite(diag.max_speed));
    CHECK(std::isfinite(diag.max_abs_divergence));
    CHECK(diag.max_speed < max_physical_speed);
    CHECK(diag.max_abs_divergence < divergence_tolerance);
    const double energy =
        flip::test::specific_mechanical_energy(sim.particles, identity);
    CHECK(energy <= initial_energy * energy_growth_tolerance);
  }

  for (std::size_t p = 0; p < sim.particles.size(); ++p) {
    CHECK(std::isfinite(sim.particles.c_ux[p]));
    CHECK(std::isfinite(sim.particles.c_vy[p]));
    CHECK(std::isfinite(sim.particles.c_wz[p]));
  }
}

TEST_CASE("Rotated Chimera handoff transforms APIC affine matrix by R C R^T",
          "[flip][apic][chimera]") {
  // 1. Direct tensor transform verification on a non-symmetric 3x3 matrix.
  constexpr float angle = -std::numbers::pi_v<float> / 4.0f;
  const auto transform =
      sim::RigidTransform3D::rotation_z(angle, {1.25f, 0.29f, 0.0f});
  const std::array<std::array<float, 3>, 3> c_world{
      std::array<float, 3>{0.2f, 1.5f, -0.4f},
      std::array<float, 3>{-0.7f, -0.2f, 0.3f},
      std::array<float, 3>{0.5f, -0.6f, 0.0f},
  };
  const auto c_local = transform.tensor_to_local(c_world);
  const auto round_trip = transform.tensor_to_world(c_local);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      CHECK(round_trip[i][j] == Catch::Approx(c_world[i][j]).margin(1e-5f));

  // 2. End-to-end Chimera handoff across a 45-degree rotated overlap:
  // Domain 0 is axis-aligned; Domain 1 is rotated -45 deg around z.
  // Seed a divergence-free world shear field v_w(x) = (u0 + gamma * y, 0, 0)
  // in Domain 1 right next to the overlap so markers flow into Domain 0.
  constexpr float h = 0.05f;
  const flip::ChimeraDomainSpec domain0{
      sim::Lattice3D(16, 16, 8, h, {0.0f, 0.0f, 0.0f}),
      sim::RigidTransform3D::identity(),
      1,
  };
  const flip::ChimeraDomainSpec domain1{
      sim::Lattice3D(16, 16, 8, h, {0.0f, 0.0f, 0.0f}),
      sim::RigidTransform3D::rotation_z(angle, {0.55f, 0.40f, 0.0f}),
      1,
  };
  flip::ChimeraOptions options;
  options.world_gravity = {0.0f, 0.0f, 0.0f};
  options.transfer_mode = flip::TransferMode::apic;
  options.max_iterations = 2;

  flip::ChimeraSimulation chimera(domain0, domain1, options);

  constexpr float u0 = -1.5f;
  constexpr float shear_gamma = 2.0f;
  const std::array<std::array<float, 3>, 3> shear_world{
      std::array<float, 3>{0.0f, shear_gamma, 0.0f},
      std::array<float, 3>{0.0f, 0.0f, 0.0f},
      std::array<float, 3>{0.0f, 0.0f, 0.0f},
  };
  const auto shear_local1 = domain1.transform.tensor_to_local(shear_world);

  // Seed a block of particles in Domain 1 near its overlap with Domain 0
  // (world x in [0.76, 1.04], y in [0.25, 0.55], z in [0.08, 0.32]).
  // Particles with world x > 0.80 start owned by Domain 1; with u_w < 0 they
  // advect leftward across x = 0.80 into Domain 0.
  auto &p1 = chimera.domain(1).particles;
  constexpr int nx_s = 12, ny_s = 12, nz_s = 6;
  for (int k = 0; k < nz_s; ++k) {
    for (int j = 0; j < ny_s; ++j) {
      for (int i = 0; i < nx_s; ++i) {
        const std::array<float, 3> wp{
            0.805f + 0.02f * float(i),
            0.25f + 0.025f * float(j),
            0.08f + 0.04f * float(k),
        };
        const auto lp = domain1.transform.point_to_local(wp);
        if (lp[0] < 0.05f || lp[0] > 0.75f || lp[1] < 0.05f || lp[1] > 0.75f ||
            lp[2] < 0.05f || lp[2] > 0.35f)
          continue;
        const std::array<float, 3> wv{u0 + shear_gamma * (wp[1] - 0.40f), 0.0f,
                                      0.0f};
        const auto lv = domain1.transform.vector_to_local(wv);
        p1.x.push_back(lp[0]);
        p1.y.push_back(lp[1]);
        p1.z.push_back(lp[2]);
        p1.vx.push_back(lv[0]);
        p1.vy.push_back(lv[1]);
        p1.vz.push_back(lv[2]);
        p1.c_ux.push_back(shear_local1[0][0]);
        p1.c_uy.push_back(shear_local1[0][1]);
        p1.c_uz.push_back(shear_local1[0][2]);
        p1.c_vx.push_back(shear_local1[1][0]);
        p1.c_vy.push_back(shear_local1[1][1]);
        p1.c_vz.push_back(shear_local1[1][2]);
        p1.c_wx.push_back(shear_local1[2][0]);
        p1.c_wy.push_back(shear_local1[2][1]);
        p1.c_wz.push_back(shear_local1[2][2]);
      }
    }
  }
  REQUIRE(chimera.domain(0).particles.size() == 0);
  REQUIRE(chimera.domain(1).particles.size() > 100);

  constexpr float window_dt = 0.02f;
  const auto stats = chimera.step_window(window_dt);
  REQUIRE(stats.markers_received[0] > 0);
  REQUIRE(chimera.domain(0).particles.size() == stats.markers_received[0]);

  // Average the affine matrix of received markers in Domain 0 (identity frame).
  // If R C R^T was applied properly, the received tensor matches `shear_world`
  // (c_uy ~ shear_gamma, c_ux ~ 0, c_vx ~ 0, c_vy ~ 0). Without rotation,
  // c_ux would be -shear_gamma/2 = -1.0 and c_vx would be +shear_gamma/2 = 1.0.
  const auto &p0 = chimera.domain(0).particles;
  double mean_c_ux = 0.0, mean_c_uy = 0.0, mean_c_vx = 0.0, mean_c_vy = 0.0;
  for (std::size_t p = 0; p < p0.size(); ++p) {
    mean_c_ux += p0.c_ux[p];
    mean_c_uy += p0.c_uy[p];
    mean_c_vx += p0.c_vx[p];
    mean_c_vy += p0.c_vy[p];
  }
  const double inv_n = 1.0 / double(p0.size());
  mean_c_ux *= inv_n;
  mean_c_uy *= inv_n;
  mean_c_vx *= inv_n;
  mean_c_vy *= inv_n;

  CHECK(mean_c_uy == Catch::Approx(shear_gamma).margin(0.35));
  CHECK(std::abs(mean_c_ux) < 0.35);
  CHECK(std::abs(mean_c_vx) < 0.35);
  CHECK(std::abs(mean_c_vy) < 0.35);
}

TEST_CASE("Non-zero 3D Lattice3D origin works identically for FLIP and APIC",
          "[flip][apic]") {
  constexpr int n = 16;
  constexpr float h = 1.0f / float(n);
  constexpr std::array<float, 3> shift{0.2f, 0.3f, 0.4f};
  constexpr std::array<float, 3> block_origin{0.15f, 0.30f, 0.20f};
  constexpr std::array<float, 3> block_size{0.40f, 0.35f, 0.40f};
  constexpr std::array<int, 3> block_samples{8, 8, 8};
  constexpr std::array<float, 3> initial_vel{0.25f, -0.10f, 0.15f};
  constexpr float dt = 1.0f / 120.0f;
  constexpr int steps = 8;

  for (const auto mode : {flip::TransferMode::flip, flip::TransferMode::apic}) {
    flip::Simulation base(sim::Lattice3D(n, n, n, h, {0.0f, 0.0f, 0.0f}));
    flip::Simulation shifted(sim::Lattice3D(n, n, n, h, shift));
    base.transfer_mode = mode;
    shifted.transfer_mode = mode;

    seed_shifted_block(base.particles, block_origin, block_size, block_samples,
                       initial_vel);
    seed_shifted_block(shifted.particles,
                       {block_origin[0] + shift[0], block_origin[1] + shift[1],
                        block_origin[2] + shift[2]},
                       block_size, block_samples, initial_vel);

    for (int step = 0; step < steps; ++step) {
      base.step(dt);
      shifted.step(dt);
    }

    REQUIRE(base.particles.size() == shifted.particles.size());
    for (std::size_t p = 0; p < base.particles.size(); ++p) {
      CHECK(shifted.particles.x[p] - shift[0] ==
            Catch::Approx(base.particles.x[p]).margin(1e-5f));
      CHECK(shifted.particles.y[p] - shift[1] ==
            Catch::Approx(base.particles.y[p]).margin(1e-5f));
      CHECK(shifted.particles.z[p] - shift[2] ==
            Catch::Approx(base.particles.z[p]).margin(1e-5f));
      CHECK(shifted.particles.vx[p] ==
            Catch::Approx(base.particles.vx[p]).margin(1e-5f));
      CHECK(shifted.particles.vy[p] ==
            Catch::Approx(base.particles.vy[p]).margin(1e-5f));
      CHECK(shifted.particles.vz[p] ==
            Catch::Approx(base.particles.vz[p]).margin(1e-5f));
      if (mode == flip::TransferMode::apic) {
        CHECK(shifted.particles.c_ux[p] ==
              Catch::Approx(base.particles.c_ux[p]).margin(1e-4f));
        CHECK(shifted.particles.c_uy[p] ==
              Catch::Approx(base.particles.c_uy[p]).margin(1e-4f));
        CHECK(shifted.particles.c_uz[p] ==
              Catch::Approx(base.particles.c_uz[p]).margin(1e-4f));
        CHECK(shifted.particles.c_vx[p] ==
              Catch::Approx(base.particles.c_vx[p]).margin(1e-4f));
        CHECK(shifted.particles.c_vy[p] ==
              Catch::Approx(base.particles.c_vy[p]).margin(1e-4f));
        CHECK(shifted.particles.c_vz[p] ==
              Catch::Approx(base.particles.c_vz[p]).margin(1e-4f));
        CHECK(shifted.particles.c_wx[p] ==
              Catch::Approx(base.particles.c_wx[p]).margin(1e-4f));
        CHECK(shifted.particles.c_wy[p] ==
              Catch::Approx(base.particles.c_wy[p]).margin(1e-4f));
        CHECK(shifted.particles.c_wz[p] ==
              Catch::Approx(base.particles.c_wz[p]).margin(1e-4f));
      }
    }
  }
}

TEST_CASE("APIC hydrostatic rest is independent of unequal marker support",
          "[flip][apic]") {
  constexpr float spacing = 0.5f;
  constexpr float dt = 0.025f;
  constexpr int steps = 40;
  constexpr float speed_limit = 1e-4f;
  flip::Simulation water(sim::Lattice3D(4, 4, 4, spacing));
  water.transfer_mode = flip::TransferMode::apic;
  flip::Scenario pool;
  pool.origin = {0, 0, 0};
  pool.size = {2, spacing, 2};
  pool.samples = {8, 2, 8};
  pool.velocity = {};
  water.reset(pool);

  // Double the marker support on the left without changing the geometry,
  // initial velocity, or physical density of the flat water column.
  auto &p = water.particles;
  const auto initial_count = p.size();
  for (std::size_t i = 0; i < initial_count; ++i) {
    if (p.x[i] >= 1.0f) continue;
    const auto position = std::array{p.x[i], p.y[i], p.z[i]};
    const auto next = p.size();
    p.resize(next + 1);
    p.x[next] = position[0];
    p.y[next] = position[1];
    p.z[next] = position[2];
  }
  for (int step = 0; step < steps; ++step) {
    water.step(dt);
    REQUIRE(water.diagnostics().max_speed < speed_limit);
  }
}

TEST_CASE("APIC pressure resolves different subcell surface elevations",
          "[flip][apic]") {
  const sim::Lattice3D lattice{2, 2, 1, 1.0f};
  flip::MacGrid grid(lattice);
  constexpr float left_fraction = 0.6f;
  constexpr float right_fraction = 0.4f;
  grid.cell_types[lattice.index(0, 0, 0)] = flip::CellType::fluid;
  grid.cell_types[lattice.index(1, 0, 0)] = flip::CellType::fluid;
  grid.phi(0, 0, 0) = -left_fraction;
  grid.phi(0, 1, 0) = 1 - left_fraction;
  grid.phi(1, 0, 0) = -right_fraction;
  grid.phi(1, 1, 0) = 1 - right_fraction;
  constexpr float dt = 0.0125f;
  const float gravity_impulse = -flip::earth_gravity_ms2[1] * dt;
  grid.velocity.v(0, 1, 0) = -gravity_impulse;
  grid.velocity.v(1, 1, 0) = -gravity_impulse;
  grid.project(dt, flip::TransferMode::apic);
  // Eliminate the two wet-cell pressures from their zero-divergence rows.
  const float flow = gravity_impulse * (left_fraction - right_fraction) /
                     (1 + left_fraction + right_fraction);
  CHECK(grid.velocity.u(1, 0, 0) == Catch::Approx(flow).margin(0.000001));
}

TEST_CASE("APIC preserves a near-ceiling air gap and handles a full sealed box",
          "[flip][apic]") {
  constexpr float spacing = 1.0f;
  constexpr float dt = 0.05f;
  constexpr int steps = 40;
  constexpr float speed_limit = 1e-4f;
  constexpr float mean_pressure_limit = 1e-4f;
  constexpr int open_pool_wet_cells = 48;
  constexpr int full_box_wet_cells = 64;

  {
    flip::Simulation water(sim::Lattice3D(4, 4, 4, spacing));
    water.transfer_mode = flip::TransferMode::apic;
    water.reset({{0, 0, 0}, {4, 3, 4}, {}, {8, 6, 8}});
    for (int step = 0; step < steps; ++step) {
      water.step(dt);
      const auto wet =
          std::ranges::count(water.grid.cell_types, flip::CellType::fluid);
      REQUIRE(wet == open_pool_wet_cells);
      REQUIRE(water.diagnostics().max_speed < speed_limit);
    }
  }

  {
    flip::Simulation full(sim::Lattice3D(4, 4, 4, spacing));
    full.transfer_mode = flip::TransferMode::apic;
    full.reset({{0, 0, 0}, {4, 4, 4}, {}, {8, 8, 8}});
    for (int step = 0; step < steps; ++step) {
      full.step(dt);
      const auto wet =
          std::ranges::count(full.grid.cell_types, flip::CellType::fluid);
      REQUIRE(wet == full_box_wet_cells);
      REQUIRE(full.diagnostics().max_speed < speed_limit);
    }
    double pressure_sum = 0.0;
    for (float p : full.grid.pressure.values) pressure_sum += double(p);
    const double mean_pressure =
        pressure_sum / double(full.grid.pressure.values.size());
    REQUIRE(std::abs(mean_pressure) < mean_pressure_limit);
  }
}

TEST_CASE("APIC sparse marker translation and free fall stay bounded",
          "[flip][apic]") {
  constexpr float dt = 0.05f;
  constexpr int steps = 40;
  constexpr float min_step1_speed = 0.985f;
  constexpr float min_step40_speed = 0.96f;
  constexpr float max_speed = 1.01f;

  // Single corner marker translating under zero gravity must not bleed large
  // velocities into unsupported faces or suffer heavy drag.
  {
    flip::Simulation sim(sim::Lattice3D(10, 10, 10, 1.0f));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.gravity = {};
    sim.reset({{3.875f, 3.875f, 3.875f},
               {0.25f, 0.25f, 0.25f},
               {1, 0, 0},
               {1, 1, 1}});
    sim.step(dt);
    REQUIRE(std::isfinite(sim.particles.vx[0]));
    REQUIRE(sim.particles.vx[0] > min_step1_speed);
    REQUIRE(sim.particles.vx[0] <= max_speed);

    for (int step = 1; step < steps; ++step) sim.step(dt);
    REQUIRE(std::isfinite(sim.particles.vx[0]));
    REQUIRE(sim.particles.vx[0] > min_step40_speed);
    REQUIRE(sim.particles.vx[0] <= max_speed);
  }

  // Isolated marker in free fall receives full -g*dt across all subcell offsets
  // (including cell corners where surrounding faces have deposited weight).
  const float expected_dv = flip::earth_gravity_ms2[1] * dt;
  const float expected_dy = expected_dv * dt;
  constexpr float velocity_tol = 1e-4f;
  // During RK4 advection from a cell corner, substeps cross slightly into the
  // adjacent cell whose far face had zero initial weight (~1.2% displacement
  // lag without air extrapolation), while gathered vy is exact to 1e-4.
  constexpr float position_tol = 5e-4f;
  for (float center : {4.0f, 4.25f, 4.49f, 4.5f, 4.75f}) {
    flip::Simulation sim(sim::Lattice3D(10, 10, 10, 1.0f));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.reset({{center - 0.125f, center - 0.125f, center - 0.125f},
               {0.25f, 0.25f, 0.25f},
               {},
               {1, 1, 1}});
    const float y0 = sim.particles.y[0];
    sim.step(dt);

    REQUIRE(std::isfinite(sim.particles.y[0]));
    REQUIRE(std::isfinite(sim.particles.vy[0]));
    REQUIRE(sim.particles.vy[0] ==
            Catch::Approx(expected_dv).margin(velocity_tol));
    REQUIRE(sim.particles.y[0] - y0 ==
            Catch::Approx(expected_dy).margin(position_tol));
  }
}

TEST_CASE(
    "APIC zero-gravity block impact with strong vorticity confinement stays "
    "bounded",
    "[flip][apic]") {
  constexpr float spacing = 4.0f;
  constexpr float velocity_scale = 8.0f;
  constexpr float strong_confinement = 10.0f;
  constexpr double cutoff = 18.0 * spacing / velocity_scale;
  constexpr int max_steps = 256;
  constexpr double max_peak_energy_ratio = 2.0;

  const auto kinetic_energy = [](const flip::Simulation &sim) {
    double e = 0.0;
    const auto &p = sim.particles;
    for (std::size_t i = 0; i < p.size(); ++i)
      e += 0.5 * (double(p.vx[i]) * p.vx[i] + double(p.vy[i]) * p.vy[i] +
                  double(p.vz[i]) * p.vz[i]);
    return e;
  };

  const auto run_case = [&](float confinement, float target_cfl) {
    flip::Simulation sim(sim::Lattice3D(18, 12, 8, spacing));
    sim.transfer_mode = flip::TransferMode::apic;
    sim.gravity = {};
    sim.vorticity_confinement = confinement;
    sim.reset({{spacing, 0, 0},
               {6 * spacing, 8 * spacing, 8 * spacing},
               {velocity_scale, 0, 0},
               {12, 16, 16}});

    const double e0 = kinetic_energy(sim);
    double time = 0.0;
    double peak_ratio = 1.0;
    for (int step = 0; time < cutoff && step < max_steps; ++step) {
      const float dt = std::min(sim.cfl_dt(target_cfl), float(cutoff - time));
      sim.step(dt);
      const auto &p = sim.particles;
      for (const auto *values :
           {&p.x, &p.y, &p.z, &p.vx, &p.vy, &p.vz, &p.c_ux, &p.c_uy, &p.c_uz,
            &p.c_vx, &p.c_vy, &p.c_vz, &p.c_wx, &p.c_wy, &p.c_wz})
        REQUIRE(std::ranges::all_of(*values,
                                    [](float v) { return std::isfinite(v); }));
      time += dt;
      peak_ratio = std::max(peak_ratio, kinetic_energy(sim) / e0);
    }
    REQUIRE(time >= cutoff);
    return std::pair{peak_ratio, kinetic_energy(sim) / e0};
  };

  for (float target_cfl : {0.95f, 0.225f}) {
    const auto [baseline_peak, baseline_final] = run_case(0.0f, target_cfl);
    const auto [confined_peak, confined_final] =
        run_case(strong_confinement, target_cfl);
    REQUIRE(baseline_peak <= max_peak_energy_ratio);
    REQUIRE(confined_peak <= max_peak_energy_ratio);
    REQUIRE(baseline_final <= 1.01);
    REQUIRE(confined_final <= 1.01);
  }
}
