# Shared simulation primitives

`include/sim` is independent of FLIP and rendering. A lattice defines
x-fastest indexing, spacing, and the lower corner in world coordinates.
A scalar field owns its samples. Its consumer defines their physical meaning
and centering. Staggered face storage supplies the offsets for x-, y-, and
z-normal face samples. Particle columns own their data and borrowed views
are invalidated on resize. Sampling uses clamped index-space coordinates.

The FLIP grid composes these types and owns its pressure, fluid markers,
transfer weights, previous velocity, and transient stencils. Coordinate
scales, walls, gravity, FLIP blending, and the pressure solve remain solver
choices. The scenario editor and renderer stay in the viewer.
