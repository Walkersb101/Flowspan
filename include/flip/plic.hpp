#pragma once

#include <array>
#include <functional>
#include <span>
#include <vector>

#include "flip/simulation.hpp"

namespace flip {

// Reconstructed Piecewise-Linear Interface Calculation (PLIC) plane inside a
// unit cell [0, 1]^3: liquid occupies {x in [0, 1]^3 : n . x <= alpha}, where
// `normal` is a unit outward vector pointing from liquid into air.
struct PlicPlane {
  std::array<double, 3> normal{0.0, 1.0, 0.0};
  double alpha = 0.0;
  bool valid = false;  // True for mixed cells (0 < F < 1).
};

// Exact liquid volume fraction F in [0, 1] for {x in [0, 1]^3 : n . x <= alpha}
// (Scardovelli & Zaleski 2000). `normal` need not be unit length, but must be
// nonzero; `alpha` is measured in the same scale as `normal`.
double plic_volume_from_alpha(std::array<double, 3> normal, double alpha);

// Exact plane offset alpha such that plic_volume_from_alpha(normal, alpha) == F
// for unit-normalized `normal` and F in [0, 1].
double plic_alpha_from_volume(std::array<double, 3> normal, double volume);

// Dimensionless signed distance from `point_unit` in [0, 1]^3 to a valid PLIC
// plane (negative on the liquid side, positive on the air side).
double plic_signed_distance(const PlicPlane &plane,
                            std::array<double, 3> point_unit);

// Fractional wet distance theta in [theta_min, 1] along the cell-center-to-
// center segment from a wet cell to an adjacent air neighbor along `axis`
// (0=x, 1=y, 2=z) in `direction` (-1 or +1). Uses the wet cell's PLIC plane if
// mixed, the air cell's PLIC plane if the wet cell is full and the air cell is
// mixed, or 0.5 when a full wet cell borders an empty air cell.
double plic_face_theta(const PlicPlane &wet_plane, float wet_fraction,
                       const PlicPlane &air_plane, float air_fraction, int axis,
                       int direction, double theta_min);

// Reconstruct PLIC planes, narrow-band cell-centered signed distance `phi` (in
// meters, clamped to [-3h, +3h] so deep interior cells stay <= -3h for surface
// drag bands), and cell classification (`phi < 0 ? fluid : air`) from `F`.
void reconstruct_plic(const Field3D &volume_fraction,
                      std::vector<PlicPlane> &planes, Field3D &phi,
                      std::vector<CellType> &cell_types);

// Initialize `volume_fraction` to the exact geometric intersection of each cell
// with the axis-aligned box [box_min, box_max].
void initialize_volume_fraction(Field3D &volume_fraction,
                                std::array<float, 3> box_min,
                                std::array<float, 3> box_max);

// Add the exact geometric intersection of [box_min, box_max] into an existing
// `volume_fraction` field, clamping each cell to [0, 1].
void add_volume_fraction_block(Field3D &volume_fraction,
                               std::array<float, 3> box_min,
                               std::array<float, 3> box_max);

// Initialize `volume_fraction` for a single-valued free surface y <=
// surface_y(x, z) sampled at each column center (x, z).
void initialize_volume_fraction(
    Field3D &volume_fraction,
    const std::function<double(double, double)> &surface_y);

// Rebuild `volume_fraction` from current `particles` positions (preserving
// `target_total_cells` liquid cell volume when > 0, e.g. on a live FLIP->APIC
// transfer mode switch so VOF stays synchronized with moved markers).
void sync_volume_fraction_from_particles(Field3D &volume_fraction,
                                         const Particles &particles,
                                         double target_total_cells = 0.0);

// Fill any interior active MAC faces (adjacent to at least one fluid cell) that
// received zero deposited particle weight by averaging neighboring weighted
// faces (up to `layers` breadth-first passes).
void fill_unsupported_active_faces(MacGrid &grid, int layers = 2);

// Free-surface pressure projection using reconstructed PLIC planes for exact
// wet-to-air cut fractions theta. Always uses uniform liquid density.
void project_with_plic(MacGrid &grid, float dt,
                       std::span<const PlicPlane> planes);

// Conservative geometric PLIC-VOF advection (Weymouth & Yue 2010 directional
// split with dilation correction). Substeps automatically so the per-substep
// face CFL stays <= 0.25. `step_index` cycles the sweep axis order. When
// `owned_x_end > owned_x_begin`, restricts conservative BFS redistribution to
// owned x-columns [owned_x_begin, owned_x_end) and runs the x-sweep first so
// split-domain peers with a 2-cell halo compute identical antisymmetric seam
// fluxes. A positive `forced_substeps` uses the caller's shared substep
// count without recomputing the CFL. The caller must respect the CFL bound.
void advect_volume_fraction_plic(Field3D &volume_fraction,
                                 const sim::StaggeredFaces &velocity, float dt,
                                 int step_index = 0, int owned_x_begin = 0,
                                 int owned_x_end = -1, int forced_substeps = 0);

// Breadth-first nearest-neighbor velocity extrapolation into `layers` air
// faces while holding all fluid-adjacent and solid-wall faces fixed. Obeys the
// discrete maximum principle (cannot create squashed-air-pocket jets).
void extrapolate_air_velocity(MacGrid &grid, int layers = 2);

// Extrapolate projected MAC velocities into a narrow air band (2 layers) and
// project the band to zero divergence while holding all fluid-adjacent and
// solid-wall faces fixed. Handles enclosed air pockets (e.g. ceiling gaps) via
// per-component Neumann gauge projection.
void extend_air_velocity_divergence_free(MacGrid &grid, int band_layers = 2);

}  // namespace flip
