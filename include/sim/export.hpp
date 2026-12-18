#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "sim/particles.hpp"

namespace sim {

// Minimal indexed triangle mesh container for future liquid surface
// reconstruction (e.g., Marching Cubes / narrow-band level-set meshing) and
// Blender/DCC export.
struct SurfaceMesh {
  std::vector<std::array<float, 3>> vertices;
  std::vector<std::array<std::uint32_t, 3>> triangles;

  bool empty() const { return vertices.empty() || triangles.empty(); }
};

// Writes particle positions (x, y, z) and velocities (vx, vy, vz) to a
// standard ASCII PLY point cloud that Blender imports natively.
inline void write_particles_ply(const std::filesystem::path &path,
                                const Particles &particles) {
  particles.validate();
  if (path.has_parent_path())
    std::filesystem::create_directories(path.parent_path());
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out)
    throw std::runtime_error("Failed to open PLY output: " + path.string());

  out << "ply\n"
      << "format ascii 1.0\n"
      << "comment Flowspan particle cache\n"
      << "element vertex " << particles.size() << "\n"
      << "property float x\n"
      << "property float y\n"
      << "property float z\n"
      << "property float vx\n"
      << "property float vy\n"
      << "property float vz\n"
      << "end_header\n";

  for (std::size_t i = 0; i < particles.size(); ++i) {
    out << particles.x[i] << ' ' << particles.y[i] << ' ' << particles.z[i]
        << ' ' << particles.vx[i] << ' ' << particles.vy[i] << ' '
        << particles.vz[i] << '\n';
  }
  if (!out.good())
    throw std::runtime_error("Failed while writing PLY output: " +
                             path.string());
}

// Writes particle positions (x, y, z) to a compact binary little-endian PLY
// point cloud (12 bytes/particle) for multi-million-particle Blender caches.
inline void write_particles_ply_binary(const std::filesystem::path &path,
                                       const Particles &particles) {
  particles.validate();
  if (path.has_parent_path())
    std::filesystem::create_directories(path.parent_path());
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out)
    throw std::runtime_error("Failed to open PLY output: " + path.string());

  out << "ply\n"
      << "format binary_little_endian 1.0\n"
      << "comment Flowspan binary particle cache\n"
      << "element vertex " << particles.size() << "\n"
      << "property float x\n"
      << "property float y\n"
      << "property float z\n"
      << "end_header\n";

  constexpr std::size_t kChunk = 65536;
  std::vector<float> buf;
  buf.reserve(kChunk * 3);
  for (std::size_t base = 0; base < particles.size(); base += kChunk) {
    const std::size_t count = std::min(kChunk, particles.size() - base);
    buf.resize(count * 3);
    for (std::size_t k = 0; k < count; ++k) {
      buf[3 * k + 0] = particles.x[base + k];
      buf[3 * k + 1] = particles.y[base + k];
      buf[3 * k + 2] = particles.z[base + k];
    }
    out.write(reinterpret_cast<const char *>(buf.data()),
              static_cast<std::streamsize>(buf.size() * sizeof(float)));
  }
  if (!out.good())
    throw std::runtime_error("Failed while writing binary PLY output: " +
                             path.string());
}

// Writes a SurfaceMesh to a standard Wavefront OBJ file for Blender/DCC import.
inline void write_mesh_obj(const std::filesystem::path &path,
                           const SurfaceMesh &mesh) {
  if (path.has_parent_path())
    std::filesystem::create_directories(path.parent_path());
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  if (!out)
    throw std::runtime_error("Failed to open OBJ output: " + path.string());

  out << "# Flowspan surface mesh\n";
  for (const auto &v : mesh.vertices) {
    out << "v " << v[0] << ' ' << v[1] << ' ' << v[2] << '\n';
  }
  for (const auto &t : mesh.triangles) {
    if (t[0] >= mesh.vertices.size() || t[1] >= mesh.vertices.size() ||
        t[2] >= mesh.vertices.size()) {
      throw std::out_of_range("SurfaceMesh triangle index out of range");
    }
    // OBJ vertex indices are 1-based.
    out << "f " << (t[0] + 1) << ' ' << (t[1] + 1) << ' ' << (t[2] + 1) << '\n';
  }
  if (!out.good())
    throw std::runtime_error("Failed while writing OBJ output: " +
                             path.string());
}

}  // namespace sim
