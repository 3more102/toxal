#include "toxal/fem/error_norms_2d.hpp"

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fem {
namespace {

struct GaussPoint1D {
    double coordinate;
    double weight;
};

// Five-point Gauss-Legendre rule mapped to [0,1], exact through degree 9.
constexpr std::array<GaussPoint1D, 5> gauss_legendre_5{{
    {0.046910077030668, 0.118463442528095},
    {0.230765344947158, 0.239314335249683},
    {0.5,               0.284444444444444},
    {0.769234655052842, 0.239314335249683},
    {0.953089922969332, 0.118463442528095}
}};

struct ErrorQuadraturePoint {
    long double xi,eta,sqrt_reference_weight;
};
[[nodiscard]] const std::array<ErrorQuadraturePoint,25>& error_quadrature(){
    // Reference coordinates and positive square root weights are mesh
    // independent. Construct once, rather than computing three square
    // roots per point of every element.
    static const auto rule=[]{
        std::array<ErrorQuadraturePoint,25> points{};
        std::size_t i=0;
        for(const auto& u:gauss_legendre_5)for(const auto& v:gauss_legendre_5){
            const long double xi=u.coordinate;
            points[i++]={xi,(1.L-xi)*v.coordinate,
                std::sqrt(static_cast<long double>(u.weight))*
                std::sqrt(static_cast<long double>(v.weight))*std::sqrt(1.L-xi)};
        }
        return points;
    }();
    return rule;
}

// LAPACK-style scaled accumulation of weighted residual components. Do
// not square an unweighted binary64 error: the integral's norm may be
// representable even if that intermediate square underflows/overflows.
struct ScaledNorm {
    long double scale{0.L}, sum{1.L};
    void add(long double value) {
        const auto magnitude=std::abs(value);
        if(!std::isfinite(magnitude))
            throw std::overflow_error("2D weighted error residual is non-finite.");
        if(magnitude==0.L)return;
        if(magnitude>scale){
            const auto ratio=scale/magnitude;
            sum=1.L+sum*ratio*ratio;
            scale=magnitude;
        }else{
            const auto ratio=magnitude/scale;
            sum+=ratio*ratio;
        }
    }
    [[nodiscard]] long double magnitude() const {
        return scale==0.L?0.L:scale*std::sqrt(sum);
    }
};

[[nodiscard]] double checked_norm(long double value){
    if(!(value>=0.L)||!std::isfinite(value)||
       value>static_cast<long double>(std::numeric_limits<double>::max()))
        throw std::overflow_error("2D error norm exceeds the finite range.");
    return static_cast<double>(value);
}

} // namespace

ErrorNorms2D compute_error_norms_2d(
    const TriangleMesh2D& mesh,
    const std::span<const double> nodal_values,
    const ExactScalarField2D& exact_solution
) {
    mesh.validate();

    if (nodal_values.size() != mesh.nodes.size()) {
        throw std::invalid_argument("Error-norm field size must match the mesh node count.");
    }
    if (!exact_solution.value ||
        !exact_solution.derivative_x ||
        !exact_solution.derivative_y) {
        throw std::invalid_argument("Exact solution and both spatial derivatives are required.");
    }

    for (const double value : nodal_values) {
        if (!std::isfinite(value)) {
            throw std::invalid_argument("Numerical field values must be finite.");
        }
    }

    ScaledNorm l2_norm,h1_seminorm;

    for (const Triangle2D& element : mesh.elements) {
        const Point2D& p0 = mesh.nodes[element[0]];
        const Point2D& p1 = mesh.nodes[element[1]];
        const Point2D& p2 = mesh.nodes[element[2]];
        const long double dx1=static_cast<long double>(p1.x)-p0.x;
        const long double dy1=static_cast<long double>(p1.y)-p0.y;
        const long double dx2=static_cast<long double>(p2.x)-p0.x;
        const long double dy2=static_cast<long double>(p2.y)-p0.y;
        const long double determinant=dx1*dy2-dx2*dy1;
        if(determinant==0.L||!std::isfinite(determinant))
            throw std::overflow_error("2D error-norm triangle geometry unresolved.");

        // P1 gradients and values are represented relative to the first
        // node. Constants then have EXACT zero gradient; a large common
        // temperature offset cannot be spuriously differentiated.
        const long double v0=nodal_values[element[0]];
        const long double dv1=static_cast<long double>(nodal_values[element[1]])-v0;
        const long double dv2=static_cast<long double>(nodal_values[element[2]])-v0;
        const long double gx=(dv1*dy2-dv2*dy1)/determinant;
        const long double gy=(dx1*dv2-dx2*dv1)/determinant;
        if(!std::isfinite(gx)||!std::isfinite(gy))
            throw std::overflow_error("2D numerical gradient exceeds supported range.");
        const long double sqrt_jacobian=std::sqrt(std::abs(determinant));

        for(const auto& sample:error_quadrature()){
            const long double xi=sample.xi,eta=sample.eta;
            const double x=static_cast<double>(p0.x+xi*dx1+eta*dx2);
            const double y=static_cast<double>(p0.y+xi*dy1+eta*dy2);
            if(!std::isfinite(x)||!std::isfinite(y))
                throw std::overflow_error("2D quadrature point exceeds finite range.");
            const double exact_value=exact_solution.value(x,y);
            const double exact_gx=exact_solution.derivative_x(x,y);
            const double exact_gy=exact_solution.derivative_y(x,y);
            if(!std::isfinite(exact_value)||!std::isfinite(exact_gx)||!std::isfinite(exact_gy))
                throw std::invalid_argument("Exact solution returned a non-finite value.");

            const long double value_error=(v0-exact_value)+xi*dv1+eta*dv2;
            const long double sqrt_weight=sqrt_jacobian*sample.sqrt_reference_weight;
            l2_norm.add(value_error*sqrt_weight);
            h1_seminorm.add((gx-exact_gx)*sqrt_weight);
            h1_seminorm.add((gy-exact_gy)*sqrt_weight);
        }
    }

    const long double l2=l2_norm.magnitude();
    const long double semi=h1_seminorm.magnitude();
    return {checked_norm(l2),checked_norm(semi),checked_norm(std::hypot(l2,semi))};
}

} // namespace toxal::fem
