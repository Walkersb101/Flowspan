#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace sim {

// Rigid 3D transform mapping local coordinates to world coordinates:
//   p_world = origin + rotation * p_local
//   p_local = rotation^T * (p_world - origin)
// Columns of `rotation` are the local x, y, z unit axes expressed in world
// coordinates (row-major storage: rotation[row][col]).
struct RigidTransform3D {
  static constexpr float orthonormality_tolerance = 1e-4f;

  std::array<float, 3> origin{0, 0, 0};
  std::array<std::array<float, 3>, 3> rotation{
      std::array<float, 3>{1, 0, 0},
      std::array<float, 3>{0, 1, 0},
      std::array<float, 3>{0, 0, 1},
  };

  RigidTransform3D() = default;
  RigidTransform3D(std::array<float, 3> translation,
                   std::array<std::array<float, 3>, 3> basis)
      : origin(translation), rotation(basis) {
    validate();
  }

  static RigidTransform3D identity() { return {}; }

  static RigidTransform3D translation(std::array<float, 3> lower) {
    return RigidTransform3D(lower, identity().rotation);
  }

  // Rotation around the world z-axis by `angle_rad` (right-hand rule,
  // counter-clockwise in the xy-plane), with local origin placed at `lower`.
  static RigidTransform3D rotation_z(float angle_rad,
                                     std::array<float, 3> lower = {0, 0, 0}) {
    if (!std::isfinite(angle_rad))
      throw std::invalid_argument("Rotation angle must be finite");
    const float c = std::cos(angle_rad);
    const float s = std::sin(angle_rad);
    return RigidTransform3D(lower, {
                                       std::array<float, 3>{c, -s, 0},
                                       std::array<float, 3>{s, c, 0},
                                       std::array<float, 3>{0, 0, 1},
                                   });
  }

  std::array<float, 3> point_to_world(std::array<float, 3> local) const {
    const auto rotated = vector_to_world(local);
    return {origin[0] + rotated[0], origin[1] + rotated[1],
            origin[2] + rotated[2]};
  }

  std::array<float, 3> point_to_local(std::array<float, 3> world) const {
    return vector_to_local(
        {world[0] - origin[0], world[1] - origin[1], world[2] - origin[2]});
  }

  std::array<float, 3> vector_to_world(std::array<float, 3> local) const {
    return {
        rotation[0][0] * local[0] + rotation[0][1] * local[1] +
            rotation[0][2] * local[2],
        rotation[1][0] * local[0] + rotation[1][1] * local[1] +
            rotation[1][2] * local[2],
        rotation[2][0] * local[0] + rotation[2][1] * local[1] +
            rotation[2][2] * local[2],
    };
  }

  std::array<float, 3> vector_to_local(std::array<float, 3> world) const {
    return {
        rotation[0][0] * world[0] + rotation[1][0] * world[1] +
            rotation[2][0] * world[2],
        rotation[0][1] * world[0] + rotation[1][1] * world[1] +
            rotation[2][1] * world[2],
        rotation[0][2] * world[0] + rotation[1][2] * world[1] +
            rotation[2][2] * world[2],
    };
  }

  // Transforms a 3x3 rank-2 velocity-gradient tensor C from local frame to
  // world frame: C_world = R * C_local * R^T.
  std::array<std::array<float, 3>, 3> tensor_to_world(
      const std::array<std::array<float, 3>, 3> &local) const {
    std::array<std::array<float, 3>, 3> temp{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        temp[i][j] = rotation[i][0] * local[0][j] +
                     rotation[i][1] * local[1][j] +
                     rotation[i][2] * local[2][j];
    std::array<std::array<float, 3>, 3> world{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        world[i][j] = temp[i][0] * rotation[j][0] +
                      temp[i][1] * rotation[j][1] + temp[i][2] * rotation[j][2];
    return world;
  }

  // Transforms a 3x3 rank-2 velocity-gradient tensor C from world frame to
  // local frame: C_local = R^T * C_world * R.
  std::array<std::array<float, 3>, 3> tensor_to_local(
      const std::array<std::array<float, 3>, 3> &world) const {
    std::array<std::array<float, 3>, 3> temp{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        temp[i][j] = rotation[0][i] * world[0][j] +
                     rotation[1][i] * world[1][j] +
                     rotation[2][i] * world[2][j];
    std::array<std::array<float, 3>, 3> local{};
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        local[i][j] = temp[i][0] * rotation[0][j] +
                      temp[i][1] * rotation[1][j] + temp[i][2] * rotation[2][j];
    return local;
  }

 private:
  void validate() const {
    for (float coordinate : origin)
      if (!std::isfinite(coordinate))
        throw std::invalid_argument("Transform origin must be finite");
    for (int row = 0; row < 3; ++row)
      for (int col = 0; col < 3; ++col)
        if (!std::isfinite(rotation[row][col]))
          throw std::invalid_argument("Transform rotation must be finite");
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) {
        const float dot = rotation[0][i] * rotation[0][j] +
                          rotation[1][i] * rotation[1][j] +
                          rotation[2][i] * rotation[2][j];
        const float expected = (i == j) ? 1.0f : 0.0f;
        if (std::abs(dot - expected) > orthonormality_tolerance)
          throw std::invalid_argument("Transform rotation must be orthonormal");
      }
    }
    const float det = rotation[0][0] * (rotation[1][1] * rotation[2][2] -
                                        rotation[1][2] * rotation[2][1]) -
                      rotation[0][1] * (rotation[1][0] * rotation[2][2] -
                                        rotation[1][2] * rotation[2][0]) +
                      rotation[0][2] * (rotation[1][0] * rotation[2][1] -
                                        rotation[1][1] * rotation[2][0]);
    if (std::abs(det - 1.0f) > orthonormality_tolerance)
      throw std::invalid_argument("Transform rotation must be right-handed");
  }
};

}  // namespace sim
