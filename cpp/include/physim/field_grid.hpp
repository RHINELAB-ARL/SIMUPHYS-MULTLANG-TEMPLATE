#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace physim {

enum class BoundaryCondition {
    DirichletZero,
    NeumannZero,
    Periodic
};

/// Contiguous 2D scalar field for finite-difference / finite-volume PDEs.
class FieldGrid2D {
public:
    FieldGrid2D(std::size_t nx, std::size_t ny, double dx, double dy,
                BoundaryCondition bc = BoundaryCondition::DirichletZero)
        : nx_(nx), ny_(ny), dx_(dx), dy_(dy), bc_(bc), data_(nx * ny, 0.0) {
        if (nx < 3 || ny < 3 || dx <= 0.0 || dy <= 0.0) {
            throw std::invalid_argument("FieldGrid2D requires nx,ny >= 3 and positive spacing.");
        }
    }

    [[nodiscard]] std::size_t nx() const noexcept { return nx_; }
    [[nodiscard]] std::size_t ny() const noexcept { return ny_; }
    [[nodiscard]] double dx() const noexcept { return dx_; }
    [[nodiscard]] double dy() const noexcept { return dy_; }

    double& operator()(std::size_t i, std::size_t j) noexcept { return data_[i * ny_ + j]; }
    double operator()(std::size_t i, std::size_t j) const noexcept { return data_[i * ny_ + j]; }

    [[nodiscard]] double at_bc(std::ptrdiff_t i, std::ptrdiff_t j) const noexcept {
        if (bc_ == BoundaryCondition::Periodic) {
            const auto wi = (i % static_cast<std::ptrdiff_t>(nx_) + static_cast<std::ptrdiff_t>(nx_)) % static_cast<std::ptrdiff_t>(nx_);
            const auto wj = (j % static_cast<std::ptrdiff_t>(ny_) + static_cast<std::ptrdiff_t>(ny_)) % static_cast<std::ptrdiff_t>(ny_);
            return (*this)(static_cast<std::size_t>(wi), static_cast<std::size_t>(wj));
        }
        if (bc_ == BoundaryCondition::NeumannZero) {
            const auto ci = i < 0 ? 0 : (i >= static_cast<std::ptrdiff_t>(nx_) ? static_cast<std::ptrdiff_t>(nx_) - 1 : i);
            const auto cj = j < 0 ? 0 : (j >= static_cast<std::ptrdiff_t>(ny_) ? static_cast<std::ptrdiff_t>(ny_) - 1 : j);
            return (*this)(static_cast<std::size_t>(ci), static_cast<std::size_t>(cj));
        }
        if (i < 0 || j < 0 || i >= static_cast<std::ptrdiff_t>(nx_) || j >= static_cast<std::ptrdiff_t>(ny_)) {
            return 0.0;
        }
        return (*this)(static_cast<std::size_t>(i), static_cast<std::size_t>(j));
    }

    /// 5-point second-order discrete Laplacian.
    [[nodiscard]] double laplacian(std::size_t i, std::size_t j) const noexcept {
        const auto ii = static_cast<std::ptrdiff_t>(i);
        const auto jj = static_cast<std::ptrdiff_t>(j);
        const double c = (*this)(i, j);
        const double dxx = (at_bc(ii + 1, jj) - 2.0 * c + at_bc(ii - 1, jj)) / (dx_ * dx_);
        const double dyy = (at_bc(ii, jj + 1) - 2.0 * c + at_bc(ii, jj - 1)) / (dy_ * dy_);
        return dxx + dyy;
    }

    [[nodiscard]] const std::vector<double>& raw() const noexcept { return data_; }
    [[nodiscard]] std::vector<double>& raw() noexcept { return data_; }

private:
    std::size_t nx_, ny_;
    double dx_, dy_;
    BoundaryCondition bc_;
    std::vector<double> data_;
};

}  // namespace physim
