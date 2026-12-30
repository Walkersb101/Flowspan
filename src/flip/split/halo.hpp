#pragma once

#include "geometry.hpp"
#include "sync/step_exchange.hpp"

namespace flip::split_detail {

template <class Visit>
void visit_columns(int first, int count, const sim::Lattice3D &lattice,
                   Visit visit) {
  for (int k = 0; k < lattice.nz; ++k)
    for (int j = 0; j < lattice.ny; ++j)
      for (int i = first; i < first + count; ++i) visit(i, j, k);
}

void exchange_masks(MacGrid &grid, bool left,
                    sim::sync::StepExchange &exchange);
void exchange_volume_fraction(MacGrid &grid, bool left,
                              sim::sync::StepExchange &exchange);
double exchange_velocity(MacGrid &grid, bool left,
                         sim::sync::StepExchange &exchange);

}  // namespace flip::split_detail
