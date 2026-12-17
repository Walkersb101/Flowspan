#pragma once

#include <array>
#include <cstddef>

namespace lbm {

inline constexpr std::size_t d3q19_directions = 19;
inline constexpr double cs_squared = 1.0 / 3.0;
inline constexpr double inv_cs_squared = 3.0;
inline constexpr double inv_two_cs_fourth = 4.5;
// TRT magic parameter Lambda = (tau+ - 0.5) * (tau- - 0.5) = 3/16 gives exact
// halfway bounce-back wall placement for Poiseuille flow.
inline constexpr double trt_magic_lambda = 3.0 / 16.0;

// Discrete velocity vectors c_q in lattice units (x, y, z).
inline constexpr std::array<std::array<int, 3>, d3q19_directions> d3q19_c{{
    {0, 0, 0},    // 0: rest
    {1, 0, 0},    // 1: +x
    {-1, 0, 0},   // 2: -x
    {0, 1, 0},    // 3: +y
    {0, -1, 0},   // 4: -y
    {0, 0, 1},    // 5: +z
    {0, 0, -1},   // 6: -z
    {1, 1, 0},    // 7: +x +y
    {-1, -1, 0},  // 8: -x -y
    {1, -1, 0},   // 9: +x -y
    {-1, 1, 0},   // 10: -x +y
    {1, 0, 1},    // 11: +x +z
    {-1, 0, -1},  // 12: -x -z
    {1, 0, -1},   // 13: +x -z
    {-1, 0, 1},   // 14: -x +z
    {0, 1, 1},    // 15: +y +z
    {0, -1, -1},  // 16: -y -z
    {0, 1, -1},   // 17: +y -z
    {0, -1, 1},   // 18: -y +z
}};

// Opposite direction index for each q in [0, 19).
inline constexpr std::array<std::size_t, d3q19_directions> d3q19_opposite{
    0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17};

// Quadrature weights w_q (sum = 1).
inline constexpr std::array<double, d3q19_directions> d3q19_w{
    1.0 / 3.0,  1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0,
    1.0 / 18.0, 1.0 / 18.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
};

inline double d3q19_equilibrium(std::size_t q, double rho,
                                const std::array<double, 3> &u) {
  const double cu =
      d3q19_c[q][0] * u[0] + d3q19_c[q][1] * u[1] + d3q19_c[q][2] * u[2];
  const double u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
  return d3q19_w[q] * rho *
         (1.0 + inv_cs_squared * cu + inv_two_cs_fourth * cu * cu -
          0.5 * inv_cs_squared * u2);
}

}  // namespace lbm
