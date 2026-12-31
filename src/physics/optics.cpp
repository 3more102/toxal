#include "toxal/physics/optics.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
constexpr double two_pi = 2.0 * std::numbers::pi_v<double>;
bool finite(Complex x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
void positive(double x) {
    if (!std::isfinite(x) || x <= 0.0) throw std::invalid_argument("expected finite positive input");
}
void nonnegative(double x) {
    if (!std::isfinite(x) || x < 0.0) throw std::invalid_argument("expected finite nonnegative input");
}
void passive(Complex z) {
    if (!finite(z) || z.imag() < 0.0) throw std::invalid_argument("expected finite passive permittivity");
}
double wavenumber(double wavelength) {
    positive(wavelength);
    const double k = two_pi / wavelength;
    positive(k);
    return k;
}
void check(Complex z) {
    if (!finite(z)) throw std::overflow_error("nonfinite optical result");
}
Complex interface_r(Complex a, Complex b) {
    if (a + b == Complex{}) throw std::domain_error("singular interface");
    return (a - b) / (a + b);
}
}

// Backward transfer state for near-zero-index slabs: E and dE/d(k0*x).
// The removable sin(delta)/n singularity is evaluated as a scaled sinc,
// without subtracting interface reflection coefficients that round to +/-1.
// Factoring exp(i*delta) out of each backward matrix keeps both exponential
// terms bounded for passive media. Renormalization tracks transmitted scale
// in logarithmic magnitude; a thick absorbing layer need not overflow.
namespace {
using Wide = std::complex<long double>;
constexpr Wide wide_i{0.0L, 1.0L};

Wide expm1_over_z(Wide z) {
    if (std::abs(z) < 1e-3L) {
        Wide sum{1.0L}, term{1.0L};
        for (int j=1; j<=12; ++j) {
            term *= z / static_cast<long double>(j+1);
            sum += term;
        }
        return sum;
    }
    return (std::exp(z)-1.0L)/z;
}

StackResult small_index_stack(double k, double incident, double exit,
                              std::span<const Layer> layers) {
    Wide electric{1.0L}, derivative{0.0L, static_cast<long double>(exit)};
    long double log_scale=0.0L, phase=0.0L;
    constexpr long double period=2.0L*std::numbers::pi_v<long double>;
    for (std::size_t j=layers.size(); j>0; --j) {
        const auto& layer=layers[j-1];
        if (layer.thickness_m==0.0) continue;
        const Wide index{layer.index.real(),layer.index.imag()};
        const long double width=static_cast<long double>(k)*layer.thickness_m;
        const Wide delta=index*width, z=2.0L*wide_i*delta;
        const Wide ratio=expm1_over_z(z);
        // e^(i*delta)cos(delta) and e^(i*delta)sin(delta)/index.
        const Wide scaled_cos=std::abs(z)<1e-3L ? 1.0L+z*ratio/2.0L
                                                      : (1.0L+std::exp(z))/2.0L;
        const Wide upper=width*ratio;
        const Wide lower=index*index*width*ratio;
        const Wide left_e=scaled_cos*electric-upper*derivative;
        const Wide left_d=lower*electric+scaled_cos*derivative;
        const long double scale=std::max(std::abs(left_e),std::abs(left_d));
        if (!(scale>0.0L) || !std::isfinite(scale))
            throw std::overflow_error("nonfinite scaled small-index transfer");
        electric=left_e/scale;
        derivative=left_d/scale;
        log_scale-=delta.imag()+std::log(scale);
        phase=std::remainder(phase+std::remainder(delta.real(),period),period);
    }
    const Wide weighted=derivative/(wide_i*static_cast<long double>(incident));
    const Wide den=electric+weighted;
    if (den==Wide{}) throw std::domain_error("singular scaled entrance");
    const Wide r=(electric-weighted)/den;
    const Wide factor=2.0L/den;
    const Wide t=std::polar(std::exp(log_scale+std::log(std::abs(factor))),
                            phase+std::arg(factor));
    const Complex rd{static_cast<double>(r.real()),static_cast<double>(r.imag())};
    const Complex td{static_cast<double>(t.real()),static_cast<double>(t.imag())};
    check(rd);check(td);
    const double R=std::norm(rd), T=(exit/incident)*std::norm(td);
    if (!std::isfinite(R)||!std::isfinite(T))
        throw std::overflow_error("nonfinite optical power");
    const double A=1.0-R-T;
    if (A < -1e-9) throw std::runtime_error("passive stack power balance failed");
    return {rd,td,R,T,A};
}
}
Complex passive_index(Complex eps) {
    passive(eps);
    // Normalize signed zero for the passive branch on the negative real axis.
    return std::sqrt(Complex{eps.real(), std::abs(eps.imag())});
}
Complex drude_permittivity(double omega, double eps_inf, double wp, double gamma) {
    positive(omega); positive(eps_inf); nonnegative(wp); nonnegative(gamma);
    const double p = wp / omega;
    const Complex eps = eps_inf - (p * p) / Complex{1.0, gamma / omega};
    check(eps);
    return eps;
}
StackResult normal_incidence_stack(double wavelength, double incident, double exit,
                                  std::span<const Layer> layers) {
    const double k = wavenumber(wavelength);
    positive(incident); positive(exit);
    bool needs_small_index_state=false;
    for (const auto& l : layers) {
        if (!finite(l.index) || l.index.real() < 0.0 || l.index.imag() < 0.0 ||
            l.index == Complex{}) throw std::invalid_argument("invalid passive layer index");
        nonnegative(l.thickness_m);
        if (l.thickness_m>0.0 && l.index.real()<1e-4 && l.index.imag()<1e-4 &&
            std::norm(l.index)<1e-8)
            needs_small_index_state=true;
    }
    // Ordinary-index inputs retain the efficient decaying scattering cascade.
    // The scaled state is needed when reflection-coefficient cancellation
    // at a near-zero-index layer would lose its finite thin-layer limit.
    if (needs_small_index_state)
        return small_index_stack(k,incident,exit,layers);
    Complex right = exit;
    Complex r = 0.0, t = 1.0;
    // Cascade from the exit backwards. Only decaying propagation factors are used.
    for (std::size_t j = layers.size(); j > 0; --j) {
        const auto& l = layers[j - 1];
        // A zero-width layer has no propagation or physical interface pair.
        // Skip before computing interface ratios to avoid catastrophic cancellation.
        if (l.thickness_m == 0.0) continue;
        const Complex ri = interface_r(l.index, right);
        const Complex den = 1.0 + ri * r;
        if (den == Complex{}) throw std::domain_error("singular stack");
        const Complex phase = Complex{0.0, 1.0} * l.index * (k * l.thickness_m);
        check(phase);
        const Complex p = std::exp(phase);
        t = p * (1.0 + ri) * t / den;
        r = p * p * (ri + r) / den;
        check(r); check(t);
        right = l.index;
    }
    const Complex ri = interface_r(incident, right);
    const Complex den = 1.0 + ri * r;
    if (den == Complex{}) throw std::domain_error("singular entrance interface");
    t = (1.0 + ri) * t / den;
    r = (ri + r) / den;
    check(r); check(t);
    const double R = std::norm(r), T = (exit / incident) * std::norm(t);
    if (!std::isfinite(R) || !std::isfinite(T)) throw std::overflow_error("nonfinite optical power");
    const double A = 1.0 - R - T;
    if (A < -1e-9) throw std::runtime_error("passive stack power balance failed");
    return {r, t, R, T, A};
}
KerrResult kerr_phase(double wavelength, double n2, double intensity, double length) {
    const double k = wavenumber(wavelength);
    if (!std::isfinite(n2)) throw std::invalid_argument("nonfinite Kerr coefficient");
    nonnegative(intensity); nonnegative(length);
    const double dn = n2 * intensity, phase = k * dn * length;
    if (!std::isfinite(dn) || !std::isfinite(phase)) throw std::overflow_error("nonfinite Kerr response");
    return {dn, phase};
}
SurfacePlasmon planar_surface_plasmon(double wavelength, double ed, Complex em) {
    const double k = wavenumber(wavelength);
    positive(ed); passive(em);
    if (em.real() >= -ed) throw std::invalid_argument("outside supported bound SPP regime");
    const Complex b = std::sqrt(ed * (em / (ed + em)));
    const Complex kd = std::sqrt(b * b - ed), km = std::sqrt(b * b - em);
    const Complex beta = k * b, decay_d = k * kd, decay_m = k * km;
    check(beta); check(decay_d); check(decay_m);
    if (beta.real() <= 0.0 || beta.imag() < 0.0 ||
        decay_d.real() <= 0.0 || decay_m.real() <= 0.0)
        throw std::domain_error("unresolved bound SPP branch");
    const double length = beta.imag() == 0.0 ? std::numeric_limits<double>::infinity()
        : 0.5 / beta.imag();
    return {beta, decay_d, decay_m, length};
}

StackResult oblique_incidence_stack(double wavelength, double incident, double exit,
                                   double angle, Polarization pol,
                                   std::span<const Layer> layers) {
    const double k = wavenumber(wavelength);
    positive(incident); positive(exit); nonnegative(angle);
    if (angle >= std::numbers::pi_v<double>/2 ||
        (pol != Polarization::te && pol != Polarization::tm))
        throw std::invalid_argument("invalid incidence angle or polarization");
    const double tangential = incident * std::sin(angle);
    const double tangential2 = tangential * tangential;
    if (!std::isfinite(tangential2)) throw std::overflow_error("nonfinite tangential wavevector");
    const auto admittance = [&](Complex n) {
        const Complex eps = n*n;
        check(eps);
        const Complex radicand = eps - tangential2;
        // Positive real or positive imaginary longitudinal branch.
        const Complex q = std::sqrt(Complex{radicand.real(), std::abs(radicand.imag())});
        check(q);
        if (q == Complex{}) throw std::domain_error("exact critical angle unsupported");
        const Complex y = pol == Polarization::te ? q : eps/q;
        check(y);
        return std::pair{q, y};
    };
    const auto [qi, yi] = admittance(incident);
    const auto [qe, ye] = admittance(exit);
    (void)qi; (void)qe;
    if (yi.real() <= 0.0) throw std::domain_error("unresolved incident power");
    Complex right = ye, r = 0.0, t = 1.0;
    for (std::size_t j = layers.size(); j > 0; --j) {
        const auto& l = layers[j-1];
        if (!finite(l.index) || l.index.real() < 0.0 || l.index.imag() < 0.0 ||
            l.index == Complex{}) throw std::invalid_argument("invalid passive layer index");
        nonnegative(l.thickness_m);
        if (l.thickness_m == 0.0) continue;
        const auto [q, y] = admittance(l.index);
        const Complex ri = interface_r(y, right);
        const Complex den = 1.0 + ri*r;
        if (den == Complex{}) throw std::domain_error("singular stack");
        const Complex phase = Complex{0.0,1.0}*q*(k*l.thickness_m);
        check(phase);
        const Complex p = std::exp(phase);
        t = p*(1.0+ri)*t/den;
        r = p*p*(ri+r)/den;
        check(r); check(t);
        right = y;
    }
    const Complex ri = interface_r(yi, right);
    const Complex den = 1.0 + ri*r;
    if (den == Complex{}) throw std::domain_error("singular entrance interface");
    t = (1.0+ri)*t/den;
    r = (ri+r)/den;
    check(r); check(t);
    const double R = std::norm(r);
    const double T = (ye.real()/yi.real())*std::norm(t);
    const double A = 1.0-R-T;
    if (!std::isfinite(R) || !std::isfinite(T) || T < 0.0)
        throw std::overflow_error("invalid optical power");
    if (A < -1e-9) throw std::runtime_error("passive stack power balance failed");
    return {r,t,R,T,A};
}
} // namespace toxal::optics
