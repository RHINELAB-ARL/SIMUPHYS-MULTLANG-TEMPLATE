#include <cmath>
#include <iomanip>
#include <iostream>

#include "physim/field_grid.hpp"
#include "physim/integrators.hpp"
#include "physim/soa_particles.hpp"

int main() {
    // 1. Two-body Keplerian orbit with Velocity Verlet
    physim::SoAParticles sys;
    sys.push_back({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0);
    sys.push_back({1.0, 0.0, 0.0}, {0.0, 0.8, 0.0}, 1e-3);

    auto kepler_accel = [](physim::SoAParticles& p) {
        p.clear_accelerations();
        const double dx = p.x[1] - p.x[0];
        const double dy = p.y[1] - p.y[0];
        const double dz = p.z[1] - p.z[0];
        const double r2 = dx * dx + dy * dy + dz * dz + 1e-12;
        const double inv_r3 = 1.0 / (r2 * std::sqrt(r2));
        p.ax[0] += p.mass[1] * dx * inv_r3;
        p.ay[0] += p.mass[1] * dy * inv_r3;
        p.az[0] += p.mass[1] * dz * inv_r3;
        p.ax[1] -= p.mass[0] * dx * inv_r3;
        p.ay[1] -= p.mass[0] * dy * inv_r3;
        p.az[1] -= p.mass[0] * dz * inv_r3;
    };

    auto total_energy = [](const physim::SoAParticles& p) {
        const double dx = p.x[1] - p.x[0];
        const double dy = p.y[1] - p.y[0];
        const double dz = p.z[1] - p.z[0];
        const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
        return p.kinetic_energy() - (p.mass[0] * p.mass[1]) / r;
    };

    kepler_accel(sys);
    const double E0 = total_energy(sys);
    for (int step = 0; step < 5000; ++step) {
        physim::velocity_verlet_step(sys, 0.002, kepler_accel);
    }
    const double E1 = total_energy(sys);
    std::cout << std::setprecision(10)
              << "Keplerian 2-body | Rel Energy Drift = "
              << std::abs(E1 - E0) / std::abs(E0) << "\n";

    // 2. 2D Heat diffusion check
    physim::FieldGrid2D u(32, 32, 0.1, 0.1, physim::BoundaryCondition::DirichletZero);
    u(16, 16) = 100.0;
    std::cout << "Center Laplacian = " << u.laplacian(16, 16) << "\n";
    return 0;
}
