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
namespace {
// Normalized signed binary fraction; keep exponent separate until narrowing.
struct DrudeScaled { long double fraction{}; int exponent{}; };
DrudeScaled drude_normalize(long double fraction, int exponent = 0) {
    if (fraction == 0.0L) return {};
    int shift{};
    const long double f = std::frexp(fraction, &shift);
    return {f, exponent + shift};
}
DrudeScaled drude_mul(DrudeScaled a, DrudeScaled b) {
    return drude_normalize(a.fraction*b.fraction, a.exponent+b.exponent);
}
DrudeScaled drude_div(DrudeScaled a, DrudeScaled b) {
    return drude_normalize(a.fraction/b.fraction, a.exponent-b.exponent);
}
DrudeScaled drude_add(DrudeScaled a, DrudeScaled b) {
    if (a.fraction == 0.0L) return b;
    if (b.fraction == 0.0L) return a;
    const int e = std::max(a.exponent,b.exponent);
    return drude_normalize(std::scalbn(a.fraction,a.exponent-e) +
                           std::scalbn(b.fraction,b.exponent-e),e);
}
DrudeScaled drude_square(DrudeScaled a) { return drude_mul(a,a); }
double drude_narrow(DrudeScaled a) {
    return static_cast<double>(std::scalbn(a.fraction,a.exponent));
}
}
Complex drude_permittivity(double omega, double eps_inf, double wp, double gamma) {
    positive(omega); positive(eps_inf); nonnegative(wp); nonnegative(gamma);
    if (wp == 0.0) return {eps_inf,0.0};
    // Preserve ordinary evaluation away from ratio extremes and cancellation.
    const double p = wp/omega, g = gamma/omega;
    if (p >= 0x1p-200 && p <= 0x1p200 &&
        (gamma == 0.0 || (g >= 0x1p-200 && g <= 0x1p200))) {
        const Complex correction = (p*p)/Complex{1.0,g};
        const Complex ordinary = eps_inf-correction;
        if (finite(ordinary) &&
            std::abs(ordinary.real()) >
                1e-8*std::max(eps_inf,std::abs(correction.real()))) {
            return {ordinary.real(),std::abs(ordinary.imag())};
        }
    }
    const auto high = drude_normalize(std::max(omega,gamma));
    const auto low = drude_normalize(std::min(omega,gamma));
    const auto background = drude_normalize(eps_inf);
    const auto ratio2 = drude_square(drude_div(low,high));
    const auto den = drude_add(drude_normalize(1.0L),ratio2);
    const auto plasma2 = drude_square(drude_div(drude_normalize(wp),high));
    // Subtract dominant terms before the small background*ratio^2 remainder.
    const auto cancellation = drude_add(background,
                                        {-plasma2.fraction,plasma2.exponent});
    const auto real = drude_div(drude_add(cancellation,drude_mul(background,ratio2)),den);
    const auto imag = drude_div(drude_mul(plasma2,drude_div(
        drude_normalize(gamma),drude_normalize(omega))),den);
    const Complex eps{drude_narrow(real),drude_narrow(imag)};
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
    // Avoid evaluating b*b-ed near the dielectric light line. That
    // difference can round to zero even when the decay is representable.
    // For the supported branch, q=1/sqrt(-(ed+em)) has positive real part.
    // Both decays share q and satisfy kd/ed + km/em = 0 algebraically.
    using Wide = std::complex<long double>;
    const long double dw=ed, kw=k;
    const Wide mw{em.real(),em.imag()};
    const Wide denominator=dw+mw;
    const Wide q=1.0L/std::sqrt(-denominator);
    const Wide bw=std::sqrt(dw)*std::sqrt(1.0L-dw/denominator);
    const Wide beta_w=kw*bw;
    const Wide kd_w=(kw*dw)*q;
    // The imaginary metal-decay component may itself cancel when
    // Re(em) is close to -2*ed and the loss is tiny. Write the difference
    // using hypot(a,eta)-a = eta^2/(hypot(a,eta)+a) instead.
    const long double a=-denominator.real(), eta=mw.imag();
    const long double magnitude=std::hypot(a,eta);
    const long double u=std::sqrt((magnitude+a)/2.0L), v=eta/(2.0L*u);
    const long double metal_real=(-mw.real())*(u/magnitude)+eta*(v/magnitude);
    const long double metal_imag=(v/magnitude)*
        ((dw-a)-eta*eta/(magnitude+a));
    const Wide km_w=kw*Wide{metal_real,metal_imag};
    const auto narrow=[](Wide z) {
        const Complex out{static_cast<double>(z.real()),static_cast<double>(z.imag())};
        check(out);
        return out;
    };
    const Complex beta=narrow(beta_w), decay_d=narrow(kd_w), decay_m=narrow(km_w);
    if (beta.real() <= 0.0 || beta_w.imag() < 0.0 ||
        decay_d.real() <= 0.0 || decay_m.real() <= 0.0)
        throw std::domain_error("unresolved or unrepresentable bound SPP branch");
    // Compute attenuation length before narrowing the imaginary component.
    // Infinity represents lossless propagation or an unrepresentably long
    // modeled attenuation length, not a physical measurement.
    const long double length_w=beta_w.imag()==0.0L ? std::numeric_limits<long double>::infinity()
        : 0.5L/beta_w.imag();
    const double length=length_w>std::numeric_limits<double>::max()
        ? std::numeric_limits<double>::infinity():static_cast<double>(length_w);
    return {beta, decay_d, decay_m, length};
}

namespace {
// Retain the ordinary scattering cascade except near a zero longitudinal
// wavevector, where interface admittances can be zero/infinite while the
// physical tangential E/H state has a finite propagation limit.
bool oblique_near_critical(Complex n, double s) {
    const Complex eps = n*n;
    check(eps);
    const Complex q2 = (n-s)*(n+s);
    check(q2);
    return std::abs(q2) <= 1e-8 * std::max(std::abs(eps),s*s);
}

Complex oblique_q(Complex n, double s, double incident, double cosine) {
    // At near-grazing incidence sin(angle) can round to 1. Preserve the
    // known positive longitudinal phase in an identical real medium.
    if(n==Complex{incident})return incident*cosine;
    const Complex q2=(n-s)*(n+s);
    check(q2);
    return std::sqrt(Complex{q2.real(),std::abs(q2.imag())});
}

// expm1(z)/z by its convergent series in the small-phase regime.
Complex oblique_expm1_over_z(Complex z) {
    Complex sum=1.,term=1.;
    for(int j=1;j<=8;++j) {
        term*=z/static_cast<double>(j+1);
        sum+=term;
    }
    return sum;
}

StackResult oblique_critical_stack(double k,double incident,double exit,
        double angle,double s,Polarization pol,std::span<const Layer> layers) {
    const bool te=pol==Polarization::te;
    const double ci=std::cos(angle);
    const double yi=te?incident*ci:incident/ci;
    positive(yi);
    const Complex qe=oblique_q(exit,s,incident,ci);
    // Outgoing finite E/H seed. For TM use E=q, H=eps instead of H=eps/q,
    // including exactly q=0. Its transmitted tangential electric field
    // then vanishes at critical incidence, while the state remains finite.
    Complex E0=te?Complex{1.}:qe;
    Complex H0=te?qe:Complex{exit*exit};
    const double seed=std::max(std::abs(E0),std::abs(H0));
    positive(seed);
    E0/=seed;H0/=seed;
    Complex E=E0,H=H0;
    double log_amplitude=0.,phase_sum=0.;
    for(std::size_t j=layers.size();j>0;--j) {
        const auto& l=layers[j-1];
        if(l.thickness_m==0.)continue;
        const Complex eps=l.index*l.index;
        check(eps);
        const Complex q=oblique_q(l.index,s,incident,ci);
        const double u=k*l.thickness_m;
        if(!std::isfinite(u))throw std::overflow_error("nonfinite optical layer phase");
        const Complex phase=Complex{0.,1.}*q*u;
        check(phase);
        const Complex p2=std::exp(2.*phase);
        const Complex C=(1.+p2)*.5;
        // Matrix multiplied by exp(i q kd), so no growing exp(+Im(q) kd).
        // S/q tends to -i kd at q=0. Evaluate via a series near zero
        // instead of subtracting two nearly equal propagation factors.
        const Complex S=(1.-p2)*.5;
        const Complex over_q=std::abs(phase)<5e-4
            ? Complex{0.,-u}*oblique_expm1_over_z(2.*phase)
            : S/q;
        const Complex times_q=S*q;
        const Complex B=te?over_q:times_q/eps;
        const Complex D=te?times_q:eps*over_q;
        check(B);check(D);
        const Complex next_E=C*E+B*H,next_H=D*E+C*H;
        check(next_E);check(next_H);
        const double scale=std::max(std::abs(next_E),std::abs(next_H));
        positive(scale);
        E=next_E/scale;H=next_H/scale;
        log_amplitude+=phase.real()-std::log(scale);
        phase_sum=std::remainder(phase_sum+std::remainder(phase.imag(),two_pi),two_pi);
        if(!std::isfinite(log_amplitude))throw std::overflow_error("nonfinite optical attenuation");
    }
    const Complex sum=E+H/yi;
    if(sum==Complex{})throw std::domain_error("singular critical-angle state");
    const Complex r=(E-H/yi)/sum;
    check(r);
    const double log_state=std::log(2.)+log_amplitude-std::log(std::abs(sum));
    const double arg_state=phase_sum-std::arg(sum);
    const Complex t=E0==Complex{}?Complex{}:
        std::polar(std::exp(log_state+std::log(std::abs(E0))),arg_state+std::arg(E0));
    check(t);
    const double R=std::norm(r);
    // Flux of the outgoing state, rather than singular admittance times
    // vanishing tangential field; exactly critical/evanescent exit has T=0.
    const double exit_flux=std::real(E0*std::conj(H0));
    const double T=exit_flux==0.?0.:std::exp(2.*log_state+std::log(exit_flux)-std::log(yi));
    const double A=1.-R-T;
    if(!std::isfinite(R)||!std::isfinite(T)||T<0.||A< -1e-9)
        throw std::runtime_error("passive critical-angle power balance failed");
    return {r,t,R,T,A};
}
} // namespace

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
    bool critical=std::cos(angle)<1e-4 || oblique_near_critical(exit,tangential);
    for(const auto& l:layers) {
        if (!finite(l.index) || l.index.real() < 0.0 || l.index.imag() < 0.0 ||
            l.index == Complex{}) throw std::invalid_argument("invalid passive layer index");
        nonnegative(l.thickness_m);
        if(l.thickness_m!=0.)critical=critical||oblique_near_critical(l.index,tangential);
    }
    if(critical)return oblique_critical_stack(k,incident,exit,angle,tangential,pol,layers);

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
