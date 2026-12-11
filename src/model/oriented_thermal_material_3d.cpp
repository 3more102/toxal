#include "toxal/model/oriented_thermal_material_3d.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::model {
namespace {
void validate(const MaterialAxes3D& r) {
    constexpr double tolerance = 64 * std::numeric_limits<double>::epsilon();
    for (const auto& row : r) for (const double value : row) {
        if (!std::isfinite(value) || std::abs(value) > 1 + tolerance) {
            throw std::invalid_argument("Thermal material axes must be a finite proper rotation.");
        }
    }
    for (std::size_t i=0; i<3; ++i) for (std::size_t j=0; j<=i; ++j) {
        double dot=0;
        for (std::size_t k=0; k<3; ++k) dot += r[k][i] * r[k][j];
        if (std::abs(dot - (i == j ? 1.0 : 0.0)) > tolerance) {
            throw std::invalid_argument("Thermal material axes must be orthonormal.");
        }
    }
    const double det = r[0][0]*(r[1][1]*r[2][2] - r[1][2]*r[2][1])
                     + r[0][1]*(r[1][2]*r[2][0] - r[1][0]*r[2][2])
                     + r[0][2]*(r[1][0]*r[2][1] - r[1][1]*r[2][0]);
    if (det < 0) throw std::invalid_argument("Thermal material axes must be right-handed.");
}

fem::SymmetricTensor3D transform(const fem::SymmetricTensor3D& k, const MaterialAxes3D& r) {
    fem::validate_symmetric_tensor_3d(k);
    const MaterialAxes3D local{{{k.xx,k.xy,k.xz}, {k.xy,k.yy,k.yz}, {k.xz,k.yz,k.zz}}};
    std::array<std::array<long double,3>,3> left{};
    for (std::size_t i=0; i<3; ++i) for (std::size_t j=0; j<3; ++j)
        for (std::size_t p=0; p<3; ++p) left[i][j] += static_cast<long double>(r[i][p])*local[p][j];
    const auto entry=[&](std::size_t i, std::size_t j) {
        long double value=0;
        for (std::size_t p=0; p<3; ++p) value += left[i][p]*r[j][p];
        if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max()) {
            throw std::overflow_error("Rotated thermal conductivity exceeds the numeric range.");
        }
        return static_cast<double>(value);
    };
    const fem::SymmetricTensor3D global{entry(0,0),entry(1,1),entry(2,2),entry(0,1),entry(0,2),entry(1,2)};
    fem::validate_symmetric_tensor_3d(global);
    return global;
}
} // namespace

fem::NonlinearHeatMaterial3D orient_thermal_material_3d(
        fem::NonlinearHeatMaterial3D material, const MaterialAxes3D& axes) {
    if (!material.conductivity || !material.enthalpy_secant) {
        throw std::invalid_argument("Thermal conductivity and capacity are both required.");
    }
    validate(axes);
    return { [law=std::move(material.conductivity), axes](double t) { return transform(law(t), axes); },
             std::move(material.enthalpy_secant) };
}
} // namespace toxal::model
