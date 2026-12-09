#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "vec3.hpp"

namespace physim {

/// Cache-friendly Structure-of-Arrays (SoA) particle container for N-body / SPH / MD.
struct SoAParticles {
    std::vector<double> x, y, z;
    std::vector<double> vx, vy, vz;
    std::vector<double> ax, ay, az;
    std::vector<double> mass;

    [[nodiscard]] std::size_t size() const noexcept { return mass.size(); }

    void resize(std::size_t n) {
        x.resize(n, 0.0);  y.resize(n, 0.0);  z.resize(n, 0.0);
        vx.resize(n, 0.0); vy.resize(n, 0.0); vz.resize(n, 0.0);
        ax.resize(n, 0.0); ay.resize(n, 0.0); az.resize(n, 0.0);
        mass.resize(n, 1.0);
    }

    void push_back(const Vec3& pos, const Vec3& vel, double m = 1.0) {
        x.push_back(pos.x);   y.push_back(pos.y);   z.push_back(pos.z);
        vx.push_back(vel.x);  vy.push_back(vel.y);  vz.push_back(vel.z);
        ax.push_back(0.0);    ay.push_back(0.0);    az.push_back(0.0);
        mass.push_back(m);
    }

    void clear_accelerations() noexcept {
        std::fill(ax.begin(), ax.end(), 0.0);
        std::fill(ay.begin(), ay.end(), 0.0);
        std::fill(az.begin(), az.end(), 0.0);
    }

    [[nodiscard]] double kinetic_energy() const noexcept {
        double ke = 0.0;
        for (std::size_t i = 0; i < size(); ++i) {
            const double v2 = vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i];
            ke += 0.5 * mass[i] * v2;
        }
        return ke;
    }

    [[nodiscard]] Vec3 total_angular_momentum() const noexcept {
        Vec3 L{0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < size(); ++i) {
            const Vec3 r{x[i], y[i], z[i]};
            const Vec3 p{mass[i] * vx[i], mass[i] * vy[i], mass[i] * vz[i]};
            L += r.cross(p);
        }
        return L;
    }
};

/// O(N) Uniform Spatial Hash Grid for short-range particle neighbor queries (SPH / DEM / MD).
class SpatialHashGrid3D {
public:
    explicit SpatialHashGrid3D(double cell_size) : inv_cell_(1.0 / cell_size) {}

    void build(const SoAParticles& p) {
        cells_.clear();
        for (std::size_t i = 0; i < p.size(); ++i) {
            const auto key = cell_key(p.x[i], p.y[i], p.z[i]);
            cells_[key].push_back(i);
        }
    }

    template <typename Callback>
    void for_each_neighbor(const SoAParticles& p, std::size_t idx, double radius, Callback&& cb) const {
        const double r2 = radius * radius;
        const std::int64_t cx = to_cell(p.x[idx]);
        const std::int64_t cy = to_cell(p.y[idx]);
        const std::int64_t cz = to_cell(p.z[idx]);

        for (std::int64_t dx = -1; dx <= 1; ++dx) {
            for (std::int64_t dy = -1; dy <= 1; ++dy) {
                for (std::int64_t dz = -1; dz <= 1; ++dz) {
                    const auto it = cells_.find(pack(cx + dx, cy + dy, cz + dz));
                    if (it == cells_.end()) continue;
                    for (std::size_t j : it->second) {
                        if (j == idx) continue;
                        const double rx = p.x[j] - p.x[idx];
                        const double ry = p.y[j] - p.y[idx];
                        const double rz = p.z[j] - p.z[idx];
                        const double d2 = rx * rx + ry * ry + rz * rz;
                        if (d2 <= r2) cb(j, d2);
                    }
                }
            }
        }
    }

private:
    double inv_cell_;
    std::unordered_map<std::uint64_t, std::vector<std::size_t>> cells_;

    [[nodiscard]] std::int64_t to_cell(double v) const noexcept {
        return static_cast<std::int64_t>(std::floor(v * inv_cell_));
    }

    [[nodiscard]] static std::uint64_t pack(std::int64_t x, std::int64_t y, std::int64_t z) noexcept {
        const std::uint64_t ux = static_cast<std::uint64_t>(x) * 73856093ULL;
        const std::uint64_t uy = static_cast<std::uint64_t>(y) * 19349663ULL;
        const std::uint64_t uz = static_cast<std::uint64_t>(z) * 83492791ULL;
        return ux ^ uy ^ uz;
    }

    [[nodiscard]] std::uint64_t cell_key(double x, double y, double z) const noexcept {
        return pack(to_cell(x), to_cell(y), to_cell(z));
    }
};

}  // namespace physim
