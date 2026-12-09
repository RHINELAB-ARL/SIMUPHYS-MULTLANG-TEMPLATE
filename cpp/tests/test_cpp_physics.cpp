#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

#include "physim/field_grid.hpp"
#include "physim/integrators.hpp"
#include "physim/soa_particles.hpp"

int main() {
    // 1. Test SoAParticles + SpatialHashGrid3D
    physim::SoAParticles particles;
    particles.push_back({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0);
    particles.push_back({0.2, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0);
    particles.push_back({5.0, 5.0, 5.0}, {0.0, 0.0, 0.0}, 1.0);

    physim::SpatialHashGrid3D grid(0.5);
    grid.build(particles);
    std::size_t neighbor_count = 0;
    grid.for_each_neighbor(particles, 0, 0.3, [&](std::size_t j, double) {
        assert(j == 1);
        ++neighbor_count;
    });
    assert(neighbor_count == 1);

    // 2. Test Forest-Ruth 4th-order symplectic energy conservation on harmonic oscillator
    physim::SoAParticles osc;
    osc.push_back({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0);
    auto harmonic = [](physim::SoAParticles& p) {
        p.ax[0] = -p.x[0];
        p.ay[0] = 0.0;
        p.az[0] = 0.0;
    };
    harmonic(osc);
    const double E0 = 0.5 * (osc.vx[0] * osc.vx[0] + osc.x[0] * osc.x[0]);
    for (int i = 0; i < 2000; ++i) {
        physim::forest_ruth_step(osc, 0.01, harmonic);
    }
    const double E1 = 0.5 * (osc.vx[0] * osc.vx[0] + osc.x[0] * osc.x[0]);
    assert(std::abs(E1 - E0) < 1e-8);

    // 3. Test RK4 convergence on dy/dt = -y
    std::vector<double> y = {1.0};
    const double dt = 0.01;
    for (int i = 0; i < 100; ++i) {
        y = physim::rk4_step(i * dt, y, dt, [](double, const std::vector<double>& s) {
            return std::vector<double>{-s[0]};
        });
    }
    assert(std::abs(y[0] - std::exp(-1.0)) < 1e-9);

    // 4. Test FieldGrid2D periodic Laplacian
    physim::FieldGrid2D fg(10, 10, 1.0, 1.0, physim::BoundaryCondition::Periodic);
    fg(0, 0) = 4.0;
    assert(std::abs(fg.laplacian(0, 0) - (-16.0)) < 1e-12);

    std::cout << "All C++20 physics tests passed!\n";
    return 0;
}
