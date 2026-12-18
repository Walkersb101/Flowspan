#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <vector>

#include "coupling/adapters.hpp"
#include "coupling/world_coupler.hpp"
#include "flip/simulation.hpp"
#include "lbm/peer.hpp"
#include "mpi/exchange.hpp"
#include "sim/transform.hpp"

namespace {

inline constexpr int role_field = 0;
inline constexpr int role_surface = 1;

inline constexpr int tag_lbm_neg_x = 0;
inline constexpr int tag_lbm_pos_x = 1;
inline constexpr int tag_obs_count = 10;
inline constexpr int tag_obs_data = 11;
inline constexpr int tag_query_count = 12;
inline constexpr int tag_query_data = 13;
inline constexpr int tag_resp_data = 14;

inline constexpr int box_floats = 6;
inline constexpr int obs_floats = 7;
inline constexpr int query_floats = 6;
inline constexpr int resp_floats = 8;
inline constexpr float half_cell = 0.5f;

class MpiLbmHaloExchange final : public lbm::LbmHaloExchange {
 public:
  MpiLbmHaloExchange(MPI_Comm comm, int rank, int num_ranks)
      : comm_(comm),
        left_rank_((rank - 1 + num_ranks) % num_ranks),
        right_rank_((rank + 1) % num_ranks) {}

  void exchange(std::span<const double> send_left,
                std::span<const double> send_right,
                std::vector<double> &recv_left,
                std::vector<double> &recv_right) override {
    if (send_left.size() != send_right.size() ||
        send_left.size() >
            static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      throw std::length_error("Invalid MPI LBM halo payload size");
    }
    const int count = static_cast<int>(send_left.size());
    recv_left.resize(send_right.size());
    recv_right.resize(send_left.size());

    sim::mpi::check_mpi(
        MPI_Sendrecv(send_left.data(), count, MPI_DOUBLE, left_rank_,
                     tag_lbm_neg_x, recv_right.data(), count, MPI_DOUBLE,
                     right_rank_, tag_lbm_neg_x, comm_, MPI_STATUS_IGNORE));

    sim::mpi::check_mpi(
        MPI_Sendrecv(send_right.data(), count, MPI_DOUBLE, right_rank_,
                     tag_lbm_pos_x, recv_left.data(), count, MPI_DOUBLE,
                     left_rank_, tag_lbm_pos_x, comm_, MPI_STATUS_IGNORE));
  }

 private:
  MPI_Comm comm_;
  int left_rank_;
  int right_rank_;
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

void exchange_obstacles_mpi(MPI_Comm world_comm, int my_role,
                            const std::vector<int> &overlapping_peers,
                            coupling::FieldParticipant *field,
                            coupling::SurfaceParticipant *surface) {
  if (my_role == role_surface) {
    std::vector<coupling::ObstacleSample> samples;
    surface->export_obstacle_samples(samples);
    const int count = static_cast<int>(samples.size());
    std::vector<float> payload(static_cast<std::size_t>(count) * obs_floats);
    for (int i = 0; i < count; ++i) {
      const std::size_t base = static_cast<std::size_t>(i) * obs_floats;
      payload[base + 0] = samples[static_cast<std::size_t>(i)].position_m[0];
      payload[base + 1] = samples[static_cast<std::size_t>(i)].position_m[1];
      payload[base + 2] = samples[static_cast<std::size_t>(i)].position_m[2];
      payload[base + 3] = samples[static_cast<std::size_t>(i)].velocity_ms[0];
      payload[base + 4] = samples[static_cast<std::size_t>(i)].velocity_ms[1];
      payload[base + 5] = samples[static_cast<std::size_t>(i)].velocity_ms[2];
      payload[base + 6] = samples[static_cast<std::size_t>(i)].radius_m;
    }

    std::vector<MPI_Request> reqs;
    reqs.reserve(overlapping_peers.size() * 2);
    for (int peer : overlapping_peers) {
      MPI_Request count_req = MPI_REQUEST_NULL;
      sim::mpi::check_mpi(MPI_Isend(&count, 1, MPI_INT, peer, tag_obs_count,
                                    world_comm, &count_req));
      reqs.push_back(count_req);
      if (count > 0) {
        MPI_Request data_req = MPI_REQUEST_NULL;
        sim::mpi::check_mpi(MPI_Isend(payload.data(), count * obs_floats,
                                      MPI_FLOAT, peer, tag_obs_data, world_comm,
                                      &data_req));
        reqs.push_back(data_req);
      }
    }
    if (!reqs.empty()) {
      sim::mpi::check_mpi(MPI_Waitall(static_cast<int>(reqs.size()),
                                      reqs.data(), MPI_STATUSES_IGNORE));
    }
  } else {
    std::vector<coupling::ObstacleSample> gathered;
    std::vector<float> payload;
    for (int peer : overlapping_peers) {
      int count = 0;
      sim::mpi::check_mpi(MPI_Recv(&count, 1, MPI_INT, peer, tag_obs_count,
                                   world_comm, MPI_STATUS_IGNORE));
      if (count <= 0) continue;
      payload.resize(static_cast<std::size_t>(count) * obs_floats);
      sim::mpi::check_mpi(MPI_Recv(payload.data(), count * obs_floats,
                                   MPI_FLOAT, peer, tag_obs_data, world_comm,
                                   MPI_STATUS_IGNORE));
      for (int i = 0; i < count; ++i) {
        const std::size_t base = static_cast<std::size_t>(i) * obs_floats;
        gathered.push_back(coupling::ObstacleSample{
            {payload[base + 0], payload[base + 1], payload[base + 2]},
            {payload[base + 3], payload[base + 4], payload[base + 5]},
            payload[base + 6],
        });
      }
    }
    field->apply_coupled_obstacles(gathered);
  }
}

void exchange_forces_mpi(MPI_Comm world_comm, int my_role,
                         const std::vector<int> &overlapping_peers,
                         coupling::FieldParticipant *field,
                         coupling::SurfaceParticipant *surface, float dt) {
  if (my_role == role_surface) {
    std::vector<coupling::ForceQuery> queries;
    surface->export_force_queries(queries);
    const int count = static_cast<int>(queries.size());
    std::vector<float> query_payload(static_cast<std::size_t>(count) *
                                     query_floats);
    for (int i = 0; i < count; ++i) {
      const std::size_t base = static_cast<std::size_t>(i) * query_floats;
      query_payload[base + 0] =
          queries[static_cast<std::size_t>(i)].position_m[0];
      query_payload[base + 1] =
          queries[static_cast<std::size_t>(i)].position_m[1];
      query_payload[base + 2] =
          queries[static_cast<std::size_t>(i)].position_m[2];
      query_payload[base + 3] =
          queries[static_cast<std::size_t>(i)].velocity_ms[0];
      query_payload[base + 4] =
          queries[static_cast<std::size_t>(i)].velocity_ms[1];
      query_payload[base + 5] =
          queries[static_cast<std::size_t>(i)].velocity_ms[2];
    }

    std::vector<MPI_Request> send_reqs;
    send_reqs.reserve(overlapping_peers.size() * 2);
    for (int peer : overlapping_peers) {
      MPI_Request count_req = MPI_REQUEST_NULL;
      sim::mpi::check_mpi(MPI_Isend(&count, 1, MPI_INT, peer, tag_query_count,
                                    world_comm, &count_req));
      send_reqs.push_back(count_req);
      if (count > 0) {
        MPI_Request data_req = MPI_REQUEST_NULL;
        sim::mpi::check_mpi(MPI_Isend(query_payload.data(),
                                      count * query_floats, MPI_FLOAT, peer,
                                      tag_query_data, world_comm, &data_req));
        send_reqs.push_back(data_req);
      }
    }

    std::vector<coupling::VelocityAccumulator> accum(
        static_cast<std::size_t>(count));
    std::vector<float> resp_payload(static_cast<std::size_t>(count) *
                                    resp_floats);

    if (count > 0) {
      for (int peer : overlapping_peers) {
        sim::mpi::check_mpi(MPI_Recv(resp_payload.data(), count * resp_floats,
                                     MPI_FLOAT, peer, tag_resp_data, world_comm,
                                     MPI_STATUS_IGNORE));
        for (int i = 0; i < count; ++i) {
          const std::size_t base = static_cast<std::size_t>(i) * resp_floats;
          const float weight = resp_payload[base + 3];
          const float fallback_weight = resp_payload[base + 7];
          accum[static_cast<std::size_t>(i)].add({
              .velocity_ms = {resp_payload[base + 0], resp_payload[base + 1],
                              resp_payload[base + 2]},
              .valid = weight > 0.0f || fallback_weight > 0.0f,
              .weight = weight,
              .fallback_sum_ms = {resp_payload[base + 4],
                                  resp_payload[base + 5],
                                  resp_payload[base + 6]},
              .fallback_weight = fallback_weight,
          });
        }
      }
    }

    if (!send_reqs.empty()) {
      sim::mpi::check_mpi(MPI_Waitall(static_cast<int>(send_reqs.size()),
                                      send_reqs.data(), MPI_STATUSES_IGNORE));
    }

    std::vector<coupling::VelocityResponse> combined(
        static_cast<std::size_t>(count));
    for (std::size_t i = 0; i < combined.size(); ++i) {
      combined[i] = accum[i].response();
    }
    surface->apply_velocity_responses(combined, dt);
  } else {
    std::vector<std::vector<float>> resp_buffers;
    std::vector<MPI_Request> resp_reqs;
    resp_buffers.reserve(overlapping_peers.size());
    resp_reqs.reserve(overlapping_peers.size());

    std::vector<float> query_payload;
    std::vector<coupling::ForceQuery> queries;
    std::vector<coupling::VelocityResponse> responses;

    for (int peer : overlapping_peers) {
      int count = 0;
      sim::mpi::check_mpi(MPI_Recv(&count, 1, MPI_INT, peer, tag_query_count,
                                   world_comm, MPI_STATUS_IGNORE));
      if (count <= 0) continue;

      query_payload.resize(static_cast<std::size_t>(count) * query_floats);
      sim::mpi::check_mpi(MPI_Recv(query_payload.data(), count * query_floats,
                                   MPI_FLOAT, peer, tag_query_data, world_comm,
                                   MPI_STATUS_IGNORE));

      queries.resize(static_cast<std::size_t>(count));
      for (int i = 0; i < count; ++i) {
        const std::size_t base = static_cast<std::size_t>(i) * query_floats;
        queries[static_cast<std::size_t>(i)] = coupling::ForceQuery{
            {query_payload[base + 0], query_payload[base + 1],
             query_payload[base + 2]},
            {query_payload[base + 3], query_payload[base + 4],
             query_payload[base + 5]},
        };
      }

      responses.assign(static_cast<std::size_t>(count),
                       coupling::VelocityResponse{});
      field->sample_world_velocities(queries, responses);

      resp_buffers.emplace_back(static_cast<std::size_t>(count) * resp_floats);
      auto &buf = resp_buffers.back();
      for (int i = 0; i < count; ++i) {
        const std::size_t base = static_cast<std::size_t>(i) * resp_floats;
        const auto &r = responses[static_cast<std::size_t>(i)];
        buf[base + 0] = r.velocity_ms[0];
        buf[base + 1] = r.velocity_ms[1];
        buf[base + 2] = r.velocity_ms[2];
        buf[base + 3] = r.valid ? r.weight : 0.0f;
        buf[base + 4] = r.fallback_sum_ms[0];
        buf[base + 5] = r.fallback_sum_ms[1];
        buf[base + 6] = r.fallback_sum_ms[2];
        buf[base + 7] = r.valid ? r.fallback_weight : 0.0f;
      }

      MPI_Request req = MPI_REQUEST_NULL;
      sim::mpi::check_mpi(MPI_Isend(buf.data(), count * resp_floats, MPI_FLOAT,
                                    peer, tag_resp_data, world_comm, &req));
      resp_reqs.push_back(req);
    }

    if (!resp_reqs.empty()) {
      sim::mpi::check_mpi(MPI_Waitall(static_cast<int>(resp_reqs.size()),
                                      resp_reqs.data(), MPI_STATUSES_IGNORE));
    }
  }
}

}  // namespace

int main(int argc, char **argv) {
  sim::mpi::check_mpi(MPI_Init(&argc, &argv));
  int rank = 0;
  int size = 0;
  sim::mpi::check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank));
  sim::mpi::check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size));

  constexpr int expected_ranks = 4;
  constexpr int field_ranks = 2;
  constexpr float h = 0.05f;
  constexpr float flip_dt = 0.008f;
  constexpr int lbm_substeps = 4;
  constexpr int rest_steps = 5;
  constexpr int default_steps = 20;
  constexpr float drag_coeff = 0.6f;
  constexpr float rotation_angle_rad = 0.12f;
  constexpr double mach_limit = 0.3;
  constexpr double rest_speed_tol_ms = 0.05;
  constexpr double max_water_speed_limit = 4.0;
  constexpr double min_wind_deflection_vx = 1.0e-4;
  constexpr std::array<double, 3> wind_accel_ms2{2.5, 0.0, 0.0};

  int coupled_steps = default_steps;
  if (argc > 1) coupled_steps = std::atoi(argv[1]);
  if (size != expected_ranks || coupled_steps <= 0) {
    if (rank == 0) {
      std::cerr << "world_coupler_mpi requires exactly " << expected_ranks
                << " ranks and positive steps\n";
    }
    sim::mpi::check_mpi(MPI_Finalize());
    return 1;
  }

  const int my_role = rank < field_ranks ? role_field : role_surface;
  MPI_Comm role_comm = MPI_COMM_NULL;
  sim::mpi::check_mpi(
      MPI_Comm_split(MPI_COMM_WORLD, my_role, rank, &role_comm));
  int role_rank = 0;
  int role_size = 0;
  sim::mpi::check_mpi(MPI_Comm_rank(role_comm, &role_rank));
  sim::mpi::check_mpi(MPI_Comm_size(role_comm, &role_size));

  // Field ranks (0-1) own distributed LBM air slabs; surface ranks (2-3) own
  // independent FLIP water domains (rank 3 rotated in world space).
  std::unique_ptr<MpiLbmHaloExchange> lbm_exchange;
  std::unique_ptr<lbm::LbmPeer> lbm_peer;
  std::unique_ptr<coupling::LbmFieldAdapter> lbm_adapter;

  std::unique_ptr<flip::Simulation> flip_sim;
  std::unique_ptr<coupling::FlipSurfaceAdapter> flip_adapter;
  sim::RigidTransform3D flip_transform = sim::RigidTransform3D::identity();

  if (my_role == role_field) {
    const sim::Lattice3D air_lattice(16, 10, 8, h);
    const lbm::LbmUnits air_units{
        static_cast<double>(h),
        static_cast<double>(flip_dt) / static_cast<double>(lbm_substeps),
        1.225,
        0.0015,
        0.15,
    };
    lbm_exchange =
        std::make_unique<MpiLbmHaloExchange>(role_comm, role_rank, role_size);
    lbm_peer = std::make_unique<lbm::LbmPeer>(role_rank, role_size, air_lattice,
                                              *lbm_exchange, air_units);
    for (int k = 0; k < air_lattice.nz; ++k) {
      for (int j = 0; j < air_lattice.ny; ++j) {
        if (j == 0 || j == air_lattice.ny - 1 || k == 0 ||
            k == air_lattice.nz - 1) {
          for (int i = 0; i < air_lattice.nx; ++i) {
            lbm_peer->set_solid(i, j, k);
          }
        }
      }
    }
    lbm_adapter = std::make_unique<coupling::LbmFieldAdapter>(*lbm_peer);
  } else {
    flip_sim = std::make_unique<flip::Simulation>(sim::Lattice3D(6, 7, 6, h));
    seed_flip_block(*flip_sim, {0.0f, 0.0f, 0.0f}, {0.30f, 0.15f, 0.30f},
                    {12, 6, 12});
    flip_transform =
        role_rank == 0
            ? sim::RigidTransform3D::translation({0.05f, 0.05f, 0.05f})
            : sim::RigidTransform3D::rotation_z(rotation_angle_rad,
                                                {0.42f, 0.06f, 0.05f});
    flip_adapter = std::make_unique<coupling::FlipSurfaceAdapter>(
        *flip_sim, flip_transform, drag_coeff);
  }

  // Exchange roles and WorldBox bounds across all ranks via MPI_Allgather.
  std::vector<int> all_roles(static_cast<std::size_t>(size), 0);
  sim::mpi::check_mpi(MPI_Allgather(&my_role, 1, MPI_INT, all_roles.data(), 1,
                                    MPI_INT, MPI_COMM_WORLD));

  const auto find_overlapping_peers = [&](const coupling::WorldBox &my_box) {
    const std::array<float, box_floats> my_box_buf{
        my_box.min[0], my_box.min[1], my_box.min[2],
        my_box.max[0], my_box.max[1], my_box.max[2],
    };
    std::vector<float> all_box_buf(static_cast<std::size_t>(size) * box_floats,
                                   0.0f);
    sim::mpi::check_mpi(MPI_Allgather(my_box_buf.data(), box_floats, MPI_FLOAT,
                                      all_box_buf.data(), box_floats, MPI_FLOAT,
                                      MPI_COMM_WORLD));

    std::vector<int> overlapping_peers;
    for (int r = 0; r < size; ++r) {
      if (all_roles[static_cast<std::size_t>(r)] == my_role) continue;
      const std::size_t base = static_cast<std::size_t>(r) * box_floats;
      const coupling::WorldBox peer_box{
          {all_box_buf[base + 0], all_box_buf[base + 1], all_box_buf[base + 2]},
          {all_box_buf[base + 3], all_box_buf[base + 4], all_box_buf[base + 5]},
      };
      if (my_box.overlaps(peer_box)) overlapping_peers.push_back(r);
    }
    return overlapping_peers;
  };
  const auto obstacle_peers = find_overlapping_peers(
      my_role == role_field ? lbm_adapter->world_bounds()
                            : flip_adapter->world_bounds());
  const auto velocity_peers = find_overlapping_peers(
      my_role == role_field ? lbm_adapter->velocity_bounds()
                            : flip_adapter->world_bounds());

  int local_exit = 0;
  double local_rest_max_speed = 0.0;

  // 1. Hydrostatic rest check (zero wind).
  for (int step = 0; step < rest_steps; ++step) {
    exchange_obstacles_mpi(MPI_COMM_WORLD, my_role, obstacle_peers,
                           lbm_adapter.get(), flip_adapter.get());
    if (my_role == role_field) {
      for (int s = 0; s < lbm_substeps; ++s) lbm_peer->step({0.0, 0.0, 0.0});
    }
    exchange_forces_mpi(MPI_COMM_WORLD, my_role, velocity_peers,
                        lbm_adapter.get(), flip_adapter.get(), flip_dt);
    if (my_role == role_surface) {
      flip_sim->step(flip_dt);
      const auto d = flip_sim->diagnostics();
      local_rest_max_speed =
          std::max(local_rest_max_speed, static_cast<double>(d.max_speed));
    } else {
      const auto d = lbm_peer->diagnostics();
      local_rest_max_speed = std::max(local_rest_max_speed, d.max_speed_ms);
    }
  }
  if (!std::isfinite(local_rest_max_speed) ||
      !(local_rest_max_speed < rest_speed_tol_ms)) {
    local_exit = 1;
  }

  // 2. Coupled crosswind run for `coupled_steps` steps.
  double local_max_mach = 0.0;
  double local_max_water_speed = 0.0;
  for (int step = 0; step < coupled_steps; ++step) {
    exchange_obstacles_mpi(MPI_COMM_WORLD, my_role, obstacle_peers,
                           lbm_adapter.get(), flip_adapter.get());
    if (my_role == role_field) {
      for (int s = 0; s < lbm_substeps; ++s) lbm_peer->step(wind_accel_ms2);
    }
    exchange_forces_mpi(MPI_COMM_WORLD, my_role, velocity_peers,
                        lbm_adapter.get(), flip_adapter.get(), flip_dt);
    if (my_role == role_surface) {
      flip_sim->step(flip_dt);
      const auto d = flip_sim->diagnostics();
      if (!std::isfinite(d.max_speed) ||
          !(static_cast<double>(d.max_speed) < max_water_speed_limit)) {
        local_exit = 1;
      }
      local_max_water_speed =
          std::max(local_max_water_speed, static_cast<double>(d.max_speed));
    } else {
      const auto d = lbm_peer->diagnostics();
      const double mach = d.max_speed_lb * std::sqrt(lbm::inv_cs_squared);
      if (!std::isfinite(d.max_speed_ms) || !std::isfinite(mach) ||
          !(mach < mach_limit)) {
        local_exit = 1;
      }
      local_max_mach = std::max(local_max_mach, mach);
    }
  }

  double local_surface_min_vx = std::numeric_limits<double>::infinity();
  if (my_role == role_surface) {
    const auto &p = flip_sim->particles;
    double sum_vx = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      const auto vw =
          flip_transform.vector_to_world({p.vx[i], p.vy[i], p.vz[i]});
      sum_vx += static_cast<double>(vw[0]);
    }
    const double mean_vx =
        p.size() > 0 ? sum_vx / static_cast<double>(p.size()) : 0.0;
    local_surface_min_vx = mean_vx;
    if (!std::isfinite(mean_vx) || !(mean_vx > min_wind_deflection_vx)) {
      local_exit = 1;
    }
  }

  double global_rest_max_speed = 0.0;
  double global_max_mach = 0.0;
  double global_max_water_speed = 0.0;
  double global_min_surface_vx = 0.0;
  int global_exit = 0;
  sim::mpi::check_mpi(MPI_Allreduce(&local_rest_max_speed,
                                    &global_rest_max_speed, 1, MPI_DOUBLE,
                                    MPI_MAX, MPI_COMM_WORLD));
  sim::mpi::check_mpi(MPI_Allreduce(&local_max_mach, &global_max_mach, 1,
                                    MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD));
  sim::mpi::check_mpi(MPI_Allreduce(&local_max_water_speed,
                                    &global_max_water_speed, 1, MPI_DOUBLE,
                                    MPI_MAX, MPI_COMM_WORLD));
  sim::mpi::check_mpi(MPI_Allreduce(&local_surface_min_vx,
                                    &global_min_surface_vx, 1, MPI_DOUBLE,
                                    MPI_MIN, MPI_COMM_WORLD));
  sim::mpi::check_mpi(MPI_Allreduce(&local_exit, &global_exit, 1, MPI_INT,
                                    MPI_MAX, MPI_COMM_WORLD));

  if (rank == 0) {
    std::cout << "MPI WorldCoupler (2 LBM + 2 FLIP ranks, " << coupled_steps
              << " steps) | rest_max_u=" << std::scientific
              << std::setprecision(2) << global_rest_max_speed
              << " | max_mach=" << global_max_mach
              << " | max_water_u=" << global_max_water_speed
              << " | min_mean_world_vx=" << global_min_surface_vx
              << (global_exit == 0 ? " | PASS\n" : " | FAIL\n");
  }

  sim::mpi::check_mpi(MPI_Comm_free(&role_comm));
  sim::mpi::check_mpi(MPI_Finalize());
  return global_exit;
}
