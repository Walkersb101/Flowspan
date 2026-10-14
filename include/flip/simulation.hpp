#pragma once

#include <cassert>
#include <cstddef>
#include <vector>

namespace flip {

// Separate component arrays keep the inner loops contiguous for SIMD.
struct Particles {
    std::vector<float> x, y, z;
    std::vector<float> vx, vy, vz;
    std::size_t size() const { return x.size(); }
    void resize(std::size_t count);
};

struct Field3D {
    const int nx, ny, nz;
    std::vector<float> values;

    Field3D(int nx, int ny, int nz);
    std::size_t index(int i, int j, int k) const {
        assert(i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz);
        return (static_cast<std::size_t>(k) * ny + j) * nx + i;
    }
    float& operator()(int i, int j, int k) { return values[index(i, j, k)]; }
    float operator()(int i, int j, int k) const { return values[index(i, j, k)]; }
};

struct MacGrid {
    // Unit cube, x-fastest indexing. Face velocities and cell-centered pressure.
    static constexpr int resolution = 32;
    static constexpr float spacing = 1.0f / resolution;
    Field3D u{resolution + 1, resolution, resolution};
    Field3D v{resolution, resolution + 1, resolution};
    Field3D w{resolution, resolution, resolution + 1};
    Field3D pressure{resolution, resolution, resolution};
    Field3D divergence{resolution, resolution, resolution};
    Field3D u_previous{resolution + 1, resolution, resolution};
    Field3D v_previous{resolution, resolution + 1, resolution};
    Field3D w_previous{resolution, resolution, resolution + 1};
    void clear();
};

class Simulation {
public:
    Particles particles;
    MacGrid grid;
    Simulation();
    void reset();
    void step(float dt);

private:
    void apply_gravity(float dt);
    void advect_particles(float dt);
    void collide_with_box();
};

} // namespace flip
