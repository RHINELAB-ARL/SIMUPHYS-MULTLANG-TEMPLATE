#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <cmath>

namespace nb = nanobind;

/// Fast C++20 Velocity-Verlet harmonic oscillator kernel operating directly on NumPy memory.
void verlet_harmonic_inplace(
    nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> q,
    nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> v,
    double omega,
    double dt,
    int steps
) {
    double* qp = q.data();
    double* vp = v.data();
    const std::size_t n = q.shape(0);
    const double w2 = omega * omega;
    const double half_dt = 0.5 * dt;

    for (int s = 0; s < steps; ++s) {
        for (std::size_t i = 0; i < n; ++i) {
            const double a0 = -w2 * qp[i];
            vp[i] += half_dt * a0;
            qp[i] += dt * vp[i];
            const double a1 = -w2 * qp[i];
            vp[i] += half_dt * a1;
        }
    }
}

NB_MODULE(_physim_cpp, m) {
    m.doc() = "nanobind C++20 physics simulation kernels";
    m.def("verlet_harmonic_inplace", &verlet_harmonic_inplace,
          nb::arg("q"), nb::arg("v"), nb::arg("omega"), nb::arg("dt"), nb::arg("steps"));
}
