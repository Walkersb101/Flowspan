#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace flip::pressure_cg {

// Solve A p = rhs with a diagonal preconditioner. When warm_start is true,
// pressure holds an initial guess and CG starts from residual = rhs - A p.
// The direction vector includes one trailing zero sentinel so the caller can
// evaluate sparse stencils without branching on empty neighbors. When sealed is
// true, project_gauge removes the constant mode on Neumann pressure components.
template <class Apply, class InverseDiagonal, class ProjectGauge>
bool solve(std::vector<double> &pressure, std::vector<double> residual,
           Apply apply, InverseDiagonal inverse_diagonal, bool sealed,
           ProjectGauge project_gauge, double tolerance, int max_iterations,
           bool warm_start = false) {
  const auto count = residual.size();
  std::vector<double> direction(count + 1, 0.0), product(count),
      preconditioned(count);
  const auto dot = [&](const auto &a, const auto &b) {
    return std::inner_product(a.begin(), a.begin() + count, b.begin(), 0.);
  };
  if (warm_start) {
    if (sealed) project_gauge(pressure);
    std::copy(pressure.begin(), pressure.end(), direction.begin());
    direction[count] = 0.0;
    apply(direction, product);
    for (std::size_t cell = 0; cell < count; ++cell)
      residual[cell] -= product[cell];
  }
  if (sealed) project_gauge(residual);
  double max_residual = 0;
  for (std::size_t cell = 0; cell < count; ++cell)
    max_residual = std::max(max_residual, std::abs(residual[cell]));
  if (max_residual <= tolerance) return true;

  double residual_dot = 0;
  for (std::size_t cell = 0; cell < count; ++cell) {
    const double z = residual[cell] * inverse_diagonal(cell);
    direction[cell] = z;
    residual_dot += residual[cell] * z;
  }
  if (sealed) {
    project_gauge(direction);
    residual_dot = dot(residual, direction);
  }
  for (int iteration = 0; iteration < max_iterations; ++iteration) {
    const double denominator = apply(direction, product);
    if (!(denominator > 0) || !std::isfinite(denominator)) return false;
    const double alpha = residual_dot / denominator;
    max_residual = 0;
    double next_dot = 0;
    for (std::size_t cell = 0; cell < count; ++cell) {
      pressure[cell] += alpha * direction[cell];
      const double r = residual[cell] - alpha * product[cell];
      residual[cell] = r;
      max_residual = std::max(max_residual, std::abs(r));
      const double z = r * inverse_diagonal(cell);
      preconditioned[cell] = z;
      next_dot += r * z;
    }
    if (max_residual <= tolerance) {
      if (sealed) project_gauge(pressure);
      return true;
    }
    if (sealed) {
      project_gauge(preconditioned);
      next_dot = dot(residual, preconditioned);
    }
    if (!(residual_dot > 0.0) || !std::isfinite(residual_dot)) return false;
    const double beta = next_dot / residual_dot;
    for (std::size_t cell = 0; cell < count; ++cell)
      direction[cell] = preconditioned[cell] + beta * direction[cell];
    residual_dot = next_dot;
  }
  return false;
}

}  // namespace flip::pressure_cg
