# Physical quantities at the coupling interface

F1c establishes the physical quantities that independent solvers can
exchange. Use SI at this interface once the scene has a declared scale.
A solver adapter owns the mapping from its internal representation.
For the hydrostatic verification tank, one world length unit is one metre
and the reference liquid density is one kilogram per cubic metre.

| Quantity | Unit | Meaning |
| --- | --- | --- |
| Position | m | Shared world frame, with sample centering specified by the producer |
| Time | s | Shared simulation clock |
| Velocity | m/s | Vector in the shared frame at the stated sample time |
| Density | kg/m³ | Reference density for constant-density FLIP |
| Pressure | Pa | Relative to a declared reference pressure |
| Volume transfer | m³ | Signed integral of normal volume flow over an interval |
| Advected momentum | kg·m/s | Signed transported momentum over that interval |
| Pressure impulse | N·s | Time integral of pressure traction over the interface |

Record a sample's time and location. For transfer totals, agree on the
interval and orient the interface normal once, from sender to receiver
for positive volume flow. For the fixed split tank the normal points
along positive x. An interval average divides the integral by its
duration. A sample at the end of an interval can differ from this average.
Keep advected momentum and pressure impulse distinct so each contribution
appears once in the balance.

## Pressure convention

Use the ambient pressure as the datum for the free-surface tank.
Independent closed projections need an agreed datum before they compare
pressures across a seam. Their velocity corrections only fix pressure
differences. Any solver supplying a different reference must map to the
agreed datum before exchange.

FLIP uses kinematic pressure $P/\rho$. Its projection iteration uses
$q=\Delta t(P/\rho)/h^2$, so the residual has divergence units and the
face correction uses $h\Delta q$. For a physical pressure sample,
recover $P=\rho q h^2/\Delta t$ and apply the agreed pressure datum.
Pass a separate output field to the piston projection overload
`MacGrid::project(dt, boundary, pressure_pa)`. That field contains pascals
using the prescribed outlet reference. The equal-timestep F1 pressure
halo belongs to the distributed projection iteration, which shares a stencil scale across
both peers. An F2 physical sample can cross different timestep scales.

## Direct exchange between compatible solvers

Two instances of the same solver may exchange native buffers directly when
they agree on the field layout, units and scaling, pressure datum, sample
time and numerical stage. In process, borrow a read-only view when its
lifetime covers the consumer. Across processes, send the native payload with
the existing transport checks. F1 already exchanges the scaled FLIP pressure
iterates this way because both peers use the same timestep and grid spacing.

When timestep or spacing differs, the same stored pressure number can
represent a different physical value. Carry the sender's scale with native
samples and map directly to the receiving solver's scale when needed.
For scaled FLIP pressure at the same density and datum, this is
$q_B=q_A(\Delta t_B/\Delta t_A)(h_A/h_B)^2$.
Shared physical quantities remain the contract for exchanges between
different representations.

The shared C++ types are defined in
[interface quantities](../../include/sim/interface_quantities.hpp).
They describe physical data for coupling. The F1 MPI pressure packets
carry the projection's internal iterates. F2 will use a separate
exchange of time-stamped physical data.

See [F2 overlap research](../research/f2-overlap-coupling.md) for how
these quantities are used in subcycling and what still needs validation.
