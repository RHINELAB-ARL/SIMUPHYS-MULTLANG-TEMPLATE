#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "soa_particles.hpp"

namespace physim {

/// Symplectic 2nd-order Velocity Verlet step for SoAParticles.
/// `compute_accel(SoAParticles&)` must populate ax, ay, az from x, y, z.
template <typename AccelFn>
void velocity_verlet_step(SoAParticles& p, double dt, AccelFn&& compute_accel) {
    const std::size_t n = p.size();
    const double half_dt = 0.5 * dt;

    for (std::size_t i = 0; i < n; ++i) {
        p.vx[i] += half_dt * p.ax[i];
        p.vy[i] += half_dt * p.ay[i];
        p.vz[i] += half_dt * p.az[i];

        p.x[i] += dt * p.vx[i];
        p.y[i] += dt * p.vy[i];
        p.z[i] += dt * p.vz[i];
    }

    compute_accel(p);

    for (std::size_t i = 0; i < n; ++i) {
        p.vx[i] += half_dt * p.ax[i];
        p.vy[i] += half_dt * p.ay[i];
        p.vz[i] += half_dt * p.az[i];
    }
}

/// Symplectic 4th-order Forest-Ruth integrator for Hamiltonian systems.
template <typename AccelFn>
void forest_ruth_step(SoAParticles& p, double dt, AccelFn&& compute_accel) {
    constexpr double theta = 1.3512071919596578;  // 1 / (2 - 2^(1/3))
    constexpr std::array<double, 4> c = {
        0.5 * theta,
        0.5 * (1.0 - theta),
        0.5 * (1.0 - theta),
        0.5 * theta
    };
    constexpr std::array<double, 3> d = {
        theta,
        1.0 - 2.0 * theta,
        theta
    };

    const std::size_t n = p.size();
    for (std::size_t stage = 0; stage < 3; ++stage) {
        for (std::size_t i = 0; i < n; ++i) {
            p.x[i] += c[stage] * dt * p.vx[i];
            p.y[i] += c[stage] * dt * p.vy[i];
            p.z[i] += c[stage] * dt * p.vz[i];
        }
        compute_accel(p);
        for (std::size_t i = 0; i < n; ++i) {
            p.vx[i] += d[stage] * dt * p.ax[i];
            p.vy[i] += d[stage] * dt * p.ay[i];
            p.vz[i] += d[stage] * dt * p.az[i];
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        p.x[i] += c[3] * dt * p.vx[i];
        p.y[i] += c[3] * dt * p.vy[i];
        p.z[i] += c[3] * dt * p.vz[i];
    }
}

/// Classic 4th-order Runge-Kutta step for general ODE y' = f(t, y).
template <typename RhsFn>
std::vector<double> rk4_step(double t, const std::vector<double>& y, double dt, RhsFn&& rhs) {
    const std::size_t n = y.size();
    std::vector<double> tmp(n), y_next(n);

    const auto k1 = rhs(t, y);
    for (std::size_t i = 0; i < n; ++i) tmp[i] = y[i] + 0.5 * dt * k1[i];
    const auto k2 = rhs(t + 0.5 * dt, tmp);
    for (std::size_t i = 0; i < n; ++i) tmp[i] = y[i] + 0.5 * dt * k2[i];
    const auto k3 = rhs(t + 0.5 * dt, tmp);
    for (std::size_t i = 0; i < n; ++i) tmp[i] = y[i] + dt * k3[i];
    const auto k4 = rhs(t + dt, tmp);

    for (std::size_t i = 0; i < n; ++i) {
        y_next[i] = y[i] + (dt / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return y_next;
}

}  // namespace physim
