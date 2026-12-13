#pragma once

#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ranges>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace sim {

// Origin is the lower corner of cell (0, 0, 0). Spacing and origin use the same length unit.
struct Lattice3D {
    const int nx, ny, nz;
    const float spacing;
    const std::array<float, 3> origin;

    Lattice3D(int x, int y, int z, float h = 1, std::array<float, 3> lower = {})
        : nx(x), ny(y), nz(z), spacing(h), origin(lower) {
        if (nx <= 0 || ny <= 0 || nz <= 0 || !std::isfinite(h) || h <= 0)
            throw std::invalid_argument("Lattice dimensions and spacing must be positive");
        for (float coordinate : origin)
            if (!std::isfinite(coordinate)) throw std::invalid_argument("Invalid lattice origin");
        if (std::size_t(nx) > std::numeric_limits<std::size_t>::max() / ny / nz)
            throw std::length_error("Lattice dimensions are too large");
    }

    std::size_t size() const { return std::size_t(nx) * ny * nz; }
    std::size_t index(int i, int j, int k) const {
        assert(i >= 0 && i < nx && j >= 0 && j < ny && k >= 0 && k < nz);
        return (std::size_t(k) * ny + j) * nx + i;
    }
    auto cells() const {
        return std::views::cartesian_product(std::views::iota(0, nz), std::views::iota(0, ny),
                                             std::views::iota(0, nx)) |
               std::views::transform([](auto cell) {
                   auto [k, j, i] = cell;
                   return std::tuple{i, j, k};
               });
    }
    std::array<float, 3> position(int i, int j, int k, std::array<float, 3> offset) const {
        return {origin[0] + (i + offset[0]) * spacing, origin[1] + (j + offset[1]) * spacing,
                origin[2] + (k + offset[2]) * spacing};
    }
};

struct Field3D {
    const Lattice3D lattice;
    std::vector<float> values;

    explicit Field3D(Lattice3D geometry) : lattice(geometry), values(lattice.size()) {}
    Field3D(int nx, int ny, int nz) : Field3D(Lattice3D(nx, ny, nz)) {}
    auto cells() const { return lattice.cells(); }
    std::size_t index(int i, int j, int k) const { return lattice.index(i, j, k); }
    float &operator()(int i, int j, int k) { return values[index(i, j, k)]; }
    float operator()(int i, int j, int k) const { return values[index(i, j, k)]; }
};

struct StaggeredFaces {
    static constexpr std::array<float, 3> x_offset{0, 0.5f, 0.5f};
    static constexpr std::array<float, 3> y_offset{0.5f, 0, 0.5f};
    static constexpr std::array<float, 3> z_offset{0.5f, 0.5f, 0};

    Field3D u, v, w;

    explicit StaggeredFaces(const Lattice3D &cells)
        : u(face_lattice(cells, 0)), v(face_lattice(cells, 1)), w(face_lattice(cells, 2)) {}

private:
    static Lattice3D face_lattice(const Lattice3D &cells, int axis) {
        const std::array extents{cells.nx, cells.ny, cells.nz};
        if (extents[axis] == std::numeric_limits<int>::max())
            throw std::length_error("Face dimension is too large");
        return {cells.nx + (axis == 0), cells.ny + (axis == 1), cells.nz + (axis == 2),
                cells.spacing, cells.origin};
    }
};

} // namespace sim
