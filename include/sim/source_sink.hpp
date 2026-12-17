#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>

#include "sim/particles.hpp"

namespace sim {

struct ParticleSource {
  std::array<float, 3> origin{0.0f, 0.0f, 0.0f};
  std::array<float, 3> size{0.1f, 0.1f, 0.1f};
  std::array<int, 3> samples{4, 2, 4};
  std::array<float, 3> velocity{0.0f, -0.5f, 0.0f};
  std::size_t max_particles = 20000;
};

struct ParticleSink {
  std::array<float, 3> origin{0.0f, 0.0f, 0.0f};
  std::array<float, 3> size{0.1f, 0.1f, 0.1f};

  bool contains(float x, float y, float z) const {
    return x >= origin[0] && x <= origin[0] + size[0] && y >= origin[1] &&
           y <= origin[1] + size[1] && z >= origin[2] &&
           z <= origin[2] + size[2];
  }
};

// Appends one batch of markers from `source` into `particles` if below
// `source.max_particles`. Returns the number of emitted markers.
inline std::size_t emit_particles(Particles &particles,
                                  const ParticleSource &source) {
  for (int axis = 0; axis < 3; ++axis) {
    if (source.samples[axis] <= 0)
      throw std::invalid_argument(
          "ParticleSource sample counts must be positive");
  }
  const std::size_t batch =
      std::size_t(source.samples[0]) * source.samples[1] * source.samples[2];
  if (particles.size() + batch > source.max_particles) return 0;
  constexpr float half = 0.5f;
  for (int k = 0; k < source.samples[2]; ++k) {
    for (int j = 0; j < source.samples[1]; ++j) {
      for (int i = 0; i < source.samples[0]; ++i) {
        particles.x.push_back(source.origin[0] + (float(i) + half) /
                                                     float(source.samples[0]) *
                                                     source.size[0]);
        particles.y.push_back(source.origin[1] + (float(j) + half) /
                                                     float(source.samples[1]) *
                                                     source.size[1]);
        particles.z.push_back(source.origin[2] + (float(k) + half) /
                                                     float(source.samples[2]) *
                                                     source.size[2]);
        particles.vx.push_back(source.velocity[0]);
        particles.vy.push_back(source.velocity[1]);
        particles.vz.push_back(source.velocity[2]);
        for (auto *affine : {&particles.c_ux, &particles.c_uy, &particles.c_uz,
                             &particles.c_vx, &particles.c_vy, &particles.c_vz,
                             &particles.c_wx, &particles.c_wy, &particles.c_wz})
          affine->push_back(0.0f);
      }
    }
  }
  return batch;
}

// Removes all markers inside `sink` from `particles`. Returns the number of
// drained markers.
inline std::size_t drain_particles(Particles &particles,
                                   const ParticleSink &sink) {
  std::size_t write = 0;
  std::size_t drained = 0;
  for (std::size_t read = 0; read < particles.size(); ++read) {
    if (sink.contains(particles.x[read], particles.y[read],
                      particles.z[read])) {
      ++drained;
      continue;
    }
    if (write != read) {
      particles.x[write] = particles.x[read];
      particles.y[write] = particles.y[read];
      particles.z[write] = particles.z[read];
      particles.vx[write] = particles.vx[read];
      particles.vy[write] = particles.vy[read];
      particles.vz[write] = particles.vz[read];
      if (!particles.c_ux.empty()) {
        particles.c_ux[write] = particles.c_ux[read];
        particles.c_uy[write] = particles.c_uy[read];
        particles.c_uz[write] = particles.c_uz[read];
        particles.c_vx[write] = particles.c_vx[read];
        particles.c_vy[write] = particles.c_vy[read];
        particles.c_vz[write] = particles.c_vz[read];
        particles.c_wx[write] = particles.c_wx[read];
        particles.c_wy[write] = particles.c_wy[read];
        particles.c_wz[write] = particles.c_wz[read];
      }
    }
    ++write;
  }
  if (drained > 0) particles.resize(write);
  return drained;
}

}  // namespace sim
