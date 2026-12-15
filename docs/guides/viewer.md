# Viewer

The viewer starts paused:

| Input | Action |
| --- | --- |
| Space | Play / pause |
| N | Advance one step while paused |
| R | Reset particles and grid |
| G | Toggle the floor reference grid |
| Right mouse drag | Orbit camera |
| Mouse wheel | Zoom |
| Escape | Quit |

The unit cube is the simulation domain, with Y pointing up. The ImGui panel has
play/pause, step, reset, timestep, CPU thread count, FLIP ratio, particle size,
and floor grid controls. The default blend is 95% FLIP and 5% PIC. Set the ratio
to zero for pure PIC or one for pure FLIP. Diagnostics show maximum particle
speed, maximum absolute divergence in fluid cells after projection, and stage timings.
Diagnostics are sampled before advancing the next frame. Collapse that section
to skip the diagnostic scans; their cost is excluded from step timings. Turn on **ImGui widget examples** to browse sliders,
inputs, plots, and other widgets. Camera input and simulation shortcuts respect
ImGui's mouse and keyboard capture. Escape quits globally. The floor grid is a
visual reference, not the MAC cell grid.

### Scenario editor

Open **Scenario editor** to preview a block in orange. Origin sets its lower
corner in the unit cube. Size sets its extent along each axis, and Velocity
sets its initial motion in units per second. Samples sets the number of
particles on each axis, from 1 to 80 (512,000 total at the maximum).
The simulation grid stays at 32³. **Apply and pause** makes the draft the new
starting state. **Reset** replays that state, **Revert** restores its settings
in the editor, and **Defaults** loads the original draft. Edits last for the
viewer session.

## Adding ImGui options

Add widgets inside the `ImGui::Begin("Simulation", ...)` block in
[the viewer entry point](../../apps/viewer/main.cpp). Bind them directly to viewer state or to fields you add to
`Simulation`; the simulation runs after the panel, so changes take effect in
the next step. For example, the existing display size control is:

```cpp
ImGui::SliderFloat("Particle size", &particle_radius, 0.001f, 0.012f, "%.3f");
```

Use `ImGui::Begin` / `ImGui::End` to add another panel before `rlImGuiEnd()`.
The bundled demo window includes source examples in `imgui_demo.cpp`. UI layout
is kept in memory for the session; no settings file is written. The headless
build has no ImGui or raylib dependency.
