#include "toxal/physics/coherent_two_port.hpp"
#include <array>
#include <iostream>
#include <stdexcept>

namespace {
void near(double a,double b,double tol,const char* msg) {
    if (!std::isfinite(a) || std::abs(a-b)>tol) throw std::runtime_error(msg);
}

void complex_near(toxal::optics::Complex actual, toxal::optics::Complex expected,
                  const char* message) {
    near(std::abs(actual - expected), 0.0, 1e-12, message);
}

struct FilmLoss {
    double total;
    double longitudinal;
};

// Integrate the material dissipation from the analytic interior fields.
// The incident waves and material are the only inputs: this reference does
// not use the stack solver's S matrix or its inferred outgoing power.
FilmLoss integrate_film_loss(double lambda, double left, double right, double angle,
                            toxal::optics::Polarization pol, toxal::optics::Layer film,
                            toxal::optics::Complex a, toxal::optics::Complex b,
                            int panels) {
    using namespace toxal::optics;
    const bool tm = pol == Polarization::tm;
    const double p = left * std::sin(angle);
    const double k0 = 2.0 * std::numbers::pi_v<double> / lambda;
    const double ql = left * std::cos(angle);
    const double qr = std::sqrt(right * right - p * p);
    const double yl = tm ? left * left / ql : ql;
    const double yr = tm ? right * right / qr : qr;
    const Complex eps = film.index * film.index;
    const Complex q = std::sqrt(eps - p * p);
    const Complex y = tm ? eps / q : q;
    const Complex iq = Complex{0.0, k0} * q;
    const Complex traverse = std::exp(iq * film.thickness_m);
    const Complex refl_l = (y - yl) / (y + yl);
    const Complex refl_r = (y - yr) / (y + yr);
    const Complex drive_l = 2.0 * std::sqrt(yl) * a / (y + yl);
    const Complex drive_r = 2.0 * std::sqrt(yr) * b / (y + yr);
    const Complex loop = 1.0 - refl_l * refl_r * traverse * traverse;
    const Complex launch_l = (drive_l + refl_l * traverse * drive_r) / loop;
    const Complex launch_r = (drive_r + refl_r * traverse * drive_l) / loop;
    const double dz = film.thickness_m / panels;
    double transverse = 0.0;
    double longitudinal = 0.0;
    for (int j = 0; j <= panels; ++j) {
        const double z = dz * j;
        const Complex forward = launch_l * std::exp(iq * z);
        const Complex backward = launch_r * std::exp(iq * (film.thickness_m - z));
        const double weight = j == 0 || j == panels ? 1.0 : (j % 2 == 0 ? 2.0 : 4.0);
        transverse += weight * std::norm(forward + backward);
        // k dot E = 0, with opposite longitudinal wavevector for the reverse wave.
        if (tm) longitudinal += weight * std::norm((p / q) * (backward - forward));
    }
    // Both port power and dissipation have the same 1/(2 Z0) factor.
    const double scale = k0 * eps.imag() * dz / 3.0;
    return {scale * (transverse + longitudinal), scale * longitudinal};
}

void verify_material_energy_balance(toxal::optics::Polarization pol) {
    using namespace toxal::optics;
    constexpr double lambda = 1.55e-6;
    constexpr double left = 1.32;
    constexpr double right = 1.08;
    constexpr double angle = 0.65;
    for (const auto index : {Complex{1.86, 0.21}, Complex{1.86, 0.0}}) {
        const Layer film{index, lambda * 0.42};
        const std::array layers{film};
        const auto s = coherent_two_port(lambda, left, right, angle, pol, layers);
        const std::array<std::array<Complex, 2>, 3> drives{{
            {Complex{0.6, -0.2}, Complex{-0.1, 0.8}},
            {Complex{0.6, -0.2}, Complex{0.1, -0.8}},
            {Complex{0.6, -0.2}, Complex{}}
        }};
        for (const auto& [a, b] : drives) {
            const auto coarse = integrate_film_loss(lambda, left, right, angle, pol, film,
                                                    a, b, 512);
            const auto fine = integrate_film_loss(lambda, left, right, angle, pol, film,
                                                  a, b, 1024);
            const auto power = coherent_power(s, a, b);
            near(coarse.total, fine.total, 5e-10, "interior loss quadrature convergence");
            near(power.absorbed_power, fine.total, 1e-10, "material versus port energy balance");
            if (index.imag() > 0.0 && !(fine.total > 0.01)) {
                throw std::runtime_error("absorbing film fixture is insensitive");
            }
            if (index.imag() > 0.0 && pol == Polarization::tm && !(fine.longitudinal > 0.001)) {
                throw std::runtime_error("TM fixture does not resolve longitudinal dissipation");
            }
            if (index.imag() == 0.0) {
                near(fine.total, 0.0, 0.0, "lossless material dissipation");
            }
        }
    }
}

void verify_single_film(double lambda, double left, double right, double angle,
                        toxal::optics::Polarization pol, toxal::optics::Layer film) {
    using namespace toxal::optics;
    const std::array<Layer, 1> layers{film};
    const auto s = coherent_two_port(lambda, left, right, angle, pol, layers);
    const double transverse = left * std::sin(angle);
    const auto admittance = [&](Complex n, Complex q) {
        return pol == Polarization::te ? q : n * n / q;
    };
    const Complex q = std::sqrt(film.index * film.index - transverse * transverse);
    const Complex y = admittance(film.index, q);
    const double yl = admittance(left, left * std::cos(angle)).real();
    const double yr = admittance(right, std::sqrt(right * right - transverse * transverse)).real();

    // Sum the film's round trips explicitly. Port transmissions include
    // the flux normalization at the two different lossless exterior faces.
    const Complex rl = (yl - y) / (yl + y);
    const Complex rr = (yr - y) / (yr + y);
    const Complex phase = std::exp(Complex{0, 2 * std::numbers::pi_v<double>
                                             * film.thickness_m / lambda} * q);
    const Complex round_trip = phase * phase;
    const Complex den = 1.0 - rl * rr * round_trip;
    const Complex expected_left = (rl - rr * round_trip) / den;
    const Complex expected_right = (rr - rl * round_trip) / den;
    const Complex expected_transmission =
        (4.0 * std::sqrt(yl * yr) * y / ((yl + y) * (yr + y))) * phase / den;
    complex_near(s.s11, expected_left, "oblique complex S11");
    complex_near(s.s22, expected_right, "oblique complex S22");
    complex_near(s.s12, expected_transmission, "oblique complex S12");
    complex_near(s.s21, expected_transmission, "oblique complex S21");

    const Complex a{0.64, -0.22};
    const Complex b{-0.19, 0.88};
    const auto power = coherent_power(s, a, b);
    const Complex out_left = expected_left * a + expected_transmission * b;
    const Complex out_right = expected_transmission * a + expected_right * b;
    complex_near(power.outgoing_left, out_left, "oblique left coherent superposition");
    complex_near(power.outgoing_right, out_right, "oblique right coherent superposition");
    near(power.absorbed_power,
         std::norm(a) + std::norm(b) - std::norm(out_left) - std::norm(out_right),
         1e-12, "oblique coherent absorbed power");
}
}
int main() {
    using namespace toxal::optics;
    constexpr double lambda=1.55e-6;
    try {
        for (auto pol : {Polarization::te,Polarization::tm}) {
            verify_material_energy_balance(pol);
            verify_single_film(lambda, 1.35, 1.1, 0.58, pol, {{2.1, 0.22}, lambda / 4});
            verify_single_film(lambda, 1.0, 1.65, 0.63, pol, {{1.23, 0.0}, lambda / 3});
            const auto bare=coherent_two_port(lambda,1.0,1.7,0.4,pol,{});
            near(bare.minimum_absorptance,0,1e-12,"lossless minimum");
            near(bare.maximum_absorptance,0,1e-12,"lossless maximum");
            near(std::abs(bare.s12-bare.s21),0,1e-12,"reciprocity");
            near(coherent_power(bare,{1,0},{0.3,0.7}).absorbed_power,0,1e-12,"unitarity");
            const std::array<Layer,3> asym{{{{2.0,0.1},lambda/5},
                {{1.4,0.0},lambda/7},{{1.8,0.3},lambda/3}}};
            const auto s=coherent_two_port(lambda,1.0,1.5,0.5,pol,asym);
            const auto one=oblique_incidence_stack(lambda,1,1.5,0.5,pol,asym);
            near(coherent_power(s,1,0).absorbed_power,one.absorptance,1e-12,"one-port parity");
            for(int j=0;j<64;++j) {
                const Complex phase=std::polar(1.0,2*std::numbers::pi_v<double>*j/64);
                const double a=coherent_power(s,1,phase).absorbed_power/2;
                if(a<s.minimum_absorptance-1e-12 || a>s.maximum_absorptance+1e-12)
                    throw std::runtime_error("coherent bounds");
            }
        }
        const Complex n{2.0,0.3};
        const double d=lambda/5;
        const std::array<Layer,1> film{{{n,d}}};
        const auto slab=coherent_two_port(lambda,1,1,0,Polarization::te,film);
        const Complex rho=(1.0-n)/(1.0+n);
        const Complex p=std::exp(Complex{0,2*std::numbers::pi_v<double>*d/lambda}*n);
        // Independent even/odd Fabry-Perot scattering eigenvalues.
        const double even=1-std::norm((rho+p)/(1.0+rho*p));
        const double odd=1-std::norm((rho-p)/(1.0-rho*p));
        near(coherent_power(slab,1,1).absorbed_power/2,even,1e-12,"even eigenchannel");
        near(coherent_power(slab,1,-1).absorbed_power/2,odd,1e-12,"odd eigenchannel");
        near(slab.minimum_absorptance,std::min(even,odd),1e-12,"minimum eigenvalue");
        near(slab.maximum_absorptance,std::max(even,odd),1e-12,"maximum eigenvalue");
        if(std::abs(even-odd)<0.01) throw std::runtime_error("phase contrast fixture");
        near(coherent_power(slab,0,0).absorbed_power,0,0,"zero excitation");
        bool rejected=false;
        try { (void)coherent_two_port(lambda,1.5,1,1.0,Polarization::te,{}); }
        catch(const std::domain_error&) { rejected=true; }
        if(!rejected) throw std::runtime_error("evanescent port rejection");
        std::cout<<"Coherent optical two-port tests passed\n";
    } catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
}
