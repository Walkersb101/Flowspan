#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "sim/export.hpp"
#include "sim/lattice.hpp"

namespace sim {

// Loads a Wavefront OBJ file (supporting v and f with triangles or n-gon fan
// triangulation, and v/vt/vn index formats) into a SurfaceMesh.
inline SurfaceMesh load_mesh_obj(const std::filesystem::path &path) {
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("Failed to open OBJ file: " + path.string());

  SurfaceMesh mesh;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream iss(line);
    std::string tag;
    iss >> tag;
    if (tag == "v") {
      float x = 0.0f, y = 0.0f, z = 0.0f;
      if (!(iss >> x >> y >> z) || !std::isfinite(x) || !std::isfinite(y) ||
          !std::isfinite(z)) {
        throw std::invalid_argument("Invalid vertex in OBJ: " + path.string());
      }
      mesh.vertices.push_back({x, y, z});
    } else if (tag == "f") {
      std::vector<std::uint32_t> face_verts;
      std::string token;
      while (iss >> token) {
        const auto slash = token.find('/');
        const std::string idx_str =
            slash == std::string::npos ? token : token.substr(0, slash);
        const long long raw = std::stoll(idx_str);
        long long zero_based = 0;
        if (raw > 0) {
          zero_based = raw - 1;
        } else if (raw < 0) {
          zero_based = static_cast<long long>(mesh.vertices.size()) + raw;
        } else {
          throw std::invalid_argument("Zero OBJ vertex index in: " +
                                      path.string());
        }
        if (zero_based < 0 ||
            static_cast<std::size_t>(zero_based) >= mesh.vertices.size()) {
          throw std::out_of_range("OBJ face index out of range in: " +
                                  path.string());
        }
        face_verts.push_back(static_cast<std::uint32_t>(zero_based));
      }
      if (face_verts.size() < 3) continue;
      for (std::size_t k = 1; k + 1 < face_verts.size(); ++k) {
        mesh.triangles.push_back(
            {face_verts[0], face_verts[k], face_verts[k + 1]});
      }
    }
  }
  if (mesh.empty())
    throw std::invalid_argument("OBJ mesh has no triangles: " + path.string());
  return mesh;
}

namespace mesh_detail {

inline std::array<float, 3> sub(std::array<float, 3> a,
                                std::array<float, 3> b) {
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline float dot(std::array<float, 3> a, std::array<float, 3> b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline std::array<float, 3> cross(std::array<float, 3> a,
                                  std::array<float, 3> b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

// Closest point on triangle (a, b, c) to query point p (Ericson, Real-Time
// Collision Detection).
inline std::array<float, 3> closest_point_on_triangle(std::array<float, 3> p,
                                                      std::array<float, 3> a,
                                                      std::array<float, 3> b,
                                                      std::array<float, 3> c) {
  const auto ab = sub(b, a);
  const auto ac = sub(c, a);
  const auto ap = sub(p, a);
  const float d1 = dot(ab, ap);
  const float d2 = dot(ac, ap);
  if (d1 <= 0.0f && d2 <= 0.0f) return a;

  const auto bp = sub(p, b);
  const float d3 = dot(ab, bp);
  const float d4 = dot(ac, bp);
  if (d3 >= 0.0f && d4 <= d3) return b;

  const float vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
    const float v = d1 / (d1 - d3);
    return {a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]};
  }

  const auto cp = sub(p, c);
  const float d5 = dot(ab, cp);
  const float d6 = dot(ac, cp);
  if (d6 >= 0.0f && d5 <= d6) return c;

  const float vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
    const float w = d2 / (d2 - d6);
    return {a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]};
  }

  const float va = d3 * d6 - d5 * d4;
  if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
    const float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    return {b[0] + w * (c[0] - b[0]), b[1] + w * (c[1] - b[1]),
            b[2] + w * (c[2] - b[2])};
  }

  const float denom = 1.0f / (va + vb + vc);
  const float v = vb * denom;
  const float w = vc * denom;
  return {a[0] + ab[0] * v + ac[0] * w, a[1] + ab[1] * v + ac[1] * w,
          a[2] + ab[2] * v + ac[2] * w};
}

// Ray-triangle intersection along +Y ray from p (Moller-Trumbore) for robust
// parity inside/outside classification on watertight meshes.
inline bool ray_hits_triangle_pos_y(std::array<float, 3> p,
                                    std::array<float, 3> a,
                                    std::array<float, 3> b,
                                    std::array<float, 3> c) {
  constexpr float kEps = 1.0e-7f;
  const std::array<float, 3> orig{p[0] + 1.37e-6f, p[1], p[2] + 2.91e-6f};
  const auto e1 = sub(b, a);
  const auto e2 = sub(c, a);
  const std::array<float, 3> h{e2[2], 0.0f, -e2[0]};
  const float det = dot(e1, h);
  if (std::abs(det) < kEps) return false;
  const float inv_det = 1.0f / det;
  const auto s = sub(orig, a);
  const float u = inv_det * dot(s, h);
  if (u < 0.0f || u > 1.0f) return false;
  const auto q = cross(s, e1);
  const float v = inv_det * q[1];
  if (v < 0.0f || u + v > 1.0f) return false;
  const float t = inv_det * dot(e2, q);
  return t > kEps;
}

}  // namespace mesh_detail

// Precomputed 3D Signed Distance Field (SDF) built from an imported SurfaceMesh
// (e.g. a Blender cliff face OBJ). Provides O(1) trilinear signed-distance and
// outward normal queries for FLIP/APIC water particles, LBM solid cells, and
// ballistic spray droplets.
class MeshCollider {
 public:
  MeshCollider(const SurfaceMesh &mesh, Lattice3D lattice)
      : lattice_(lattice), phi_(lattice.size(), 0.0f) {
    if (mesh.empty())
      throw std::invalid_argument("MeshCollider requires a non-empty mesh");
    // Precompute face normals.
    std::vector<std::array<float, 3>> normals(mesh.triangles.size());
    for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
      const auto &tri = mesh.triangles[t];
      const auto &a = mesh.vertices[tri[0]];
      const auto &b = mesh.vertices[tri[1]];
      const auto &c = mesh.vertices[tri[2]];
      auto n =
          mesh_detail::cross(mesh_detail::sub(b, a), mesh_detail::sub(c, a));
      const float len = std::sqrt(mesh_detail::dot(n, n));
      if (len > 1.0e-12f) {
        n = {n[0] / len, n[1] / len, n[2] / len};
      }
      normals[t] = n;
    }

    const float h = lattice_.spacing;
    for (int k = 0; k < lattice_.nz; ++k) {
      for (int j = 0; j < lattice_.ny; ++j) {
        for (int i = 0; i < lattice_.nx; ++i) {
          const std::array<float, 3> p{
              lattice_.origin[0] + (static_cast<float>(i) + 0.5f) * h,
              lattice_.origin[1] + (static_cast<float>(j) + 0.5f) * h,
              lattice_.origin[2] + (static_cast<float>(k) + 0.5f) * h,
          };
          float best_d2 = std::numeric_limits<float>::infinity();
          int parity = 0;
          for (std::size_t t = 0; t < mesh.triangles.size(); ++t) {
            const auto &tri = mesh.triangles[t];
            const auto &va = mesh.vertices[tri[0]];
            const auto &vb = mesh.vertices[tri[1]];
            const auto &vc = mesh.vertices[tri[2]];
            const auto q =
                mesh_detail::closest_point_on_triangle(p, va, vb, vc);
            const auto diff = mesh_detail::sub(p, q);
            const float d2 = mesh_detail::dot(diff, diff);
            if (d2 < best_d2) best_d2 = d2;
            if (mesh_detail::ray_hits_triangle_pos_y(p, va, vb, vc))
              parity ^= 1;
          }
          const float sign = parity ? -1.0f : 1.0f;
          phi_[lattice_.index(i, j, k)] = sign * std::sqrt(best_d2);
        }
      }
    }
  }

  const Lattice3D &lattice() const { return lattice_; }

  // Trilinear signed distance (negative inside solid, positive outside).
  float signed_distance(std::array<float, 3> pos) const {
    const float h = lattice_.spacing;
    const float max_x =
        lattice_.origin[0] + static_cast<float>(lattice_.nx) * h;
    const float max_y =
        lattice_.origin[1] + static_cast<float>(lattice_.ny) * h;
    const float max_z =
        lattice_.origin[2] + static_cast<float>(lattice_.nz) * h;
    if (pos[0] < lattice_.origin[0] || pos[0] > max_x ||
        pos[1] < lattice_.origin[1] || pos[1] > max_y ||
        pos[2] < lattice_.origin[2] || pos[2] > max_z) {
      const float dx =
          std::max({lattice_.origin[0] - pos[0], 0.0f, pos[0] - max_x});
      const float dy =
          std::max({lattice_.origin[1] - pos[1], 0.0f, pos[1] - max_y});
      const float dz =
          std::max({lattice_.origin[2] - pos[2], 0.0f, pos[2] - max_z});
      return std::sqrt(dx * dx + dy * dy + dz * dz) + 0.5f * h;
    }
    const float fx = std::clamp(
        (pos[0] - lattice_.origin[0]) / h - 0.5f, 0.0f,
        std::max(0.0f, static_cast<float>(lattice_.nx - 1) - 1.0e-5f));
    const float fy = std::clamp(
        (pos[1] - lattice_.origin[1]) / h - 0.5f, 0.0f,
        std::max(0.0f, static_cast<float>(lattice_.ny - 1) - 1.0e-5f));
    const float fz = std::clamp(
        (pos[2] - lattice_.origin[2]) / h - 0.5f, 0.0f,
        std::max(0.0f, static_cast<float>(lattice_.nz - 1) - 1.0e-5f));
    const int i0 = static_cast<int>(fx);
    const int j0 = static_cast<int>(fy);
    const int k0 = static_cast<int>(fz);
    const int i1 = std::min(i0 + 1, lattice_.nx - 1);
    const int j1 = std::min(j0 + 1, lattice_.ny - 1);
    const int k1 = std::min(k0 + 1, lattice_.nz - 1);
    const float tx = fx - static_cast<float>(i0);
    const float ty = fy - static_cast<float>(j0);
    const float tz = fz - static_cast<float>(k0);

    const auto at = [&](int i, int j, int k) {
      return phi_[lattice_.index(i, j, k)];
    };
    const float c00 = std::lerp(at(i0, j0, k0), at(i1, j0, k0), tx);
    const float c10 = std::lerp(at(i0, j1, k0), at(i1, j1, k0), tx);
    const float c01 = std::lerp(at(i0, j0, k1), at(i1, j0, k1), tx);
    const float c11 = std::lerp(at(i0, j1, k1), at(i1, j1, k1), tx);
    const float c0 = std::lerp(c00, c10, ty);
    const float c1 = std::lerp(c01, c11, ty);
    return std::lerp(c0, c1, tz);
  }

  bool is_inside(std::array<float, 3> pos) const {
    return signed_distance(pos) <= 0.0f;
  }

  // Central-difference unit outward normal of the SDF.
  std::array<float, 3> normal(std::array<float, 3> pos) const {
    const float eps = 0.5f * lattice_.spacing;
    const float gx = signed_distance({pos[0] + eps, pos[1], pos[2]}) -
                     signed_distance({pos[0] - eps, pos[1], pos[2]});
    const float gy = signed_distance({pos[0], pos[1] + eps, pos[2]}) -
                     signed_distance({pos[0], pos[1] - eps, pos[2]});
    const float gz = signed_distance({pos[0], pos[1], pos[2] + eps}) -
                     signed_distance({pos[0], pos[1], pos[2] - eps});
    const float len = std::sqrt(gx * gx + gy * gy + gz * gz);
    if (len <= 1.0e-8f) return {0.0f, 1.0f, 0.0f};
    return {gx / len, gy / len, gz / len};
  }

  // Projects a penetrating particle back to the surface and reflects/cancels
  // inward normal velocity with restitution e in [0, 1].
  bool collide_particle(float &x, float &y, float &z, float &vx, float &vy,
                        float &vz, float restitution = 0.0f,
                        float friction = 0.05f) const {
    const float phi = signed_distance({x, y, z});
    if (phi > 0.0f) return false;
    const auto n = normal({x, y, z});
    const float push = -phi + 1.0e-4f;
    x += push * n[0];
    y += push * n[1];
    z += push * n[2];
    const float vn = vx * n[0] + vy * n[1] + vz * n[2];
    if (vn < 0.0f) {
      const float vt_x = vx - vn * n[0];
      const float vt_y = vy - vn * n[1];
      const float vt_z = vz - vn * n[2];
      const float keep_t = std::clamp(1.0f - friction, 0.0f, 1.0f);
      vx = keep_t * vt_x - restitution * vn * n[0];
      vy = keep_t * vt_y - restitution * vn * n[1];
      vz = keep_t * vt_z - restitution * vn * n[2];
    }
    return true;
  }

 private:
  Lattice3D lattice_;
  std::vector<float> phi_;
};

}  // namespace sim
