#include "toxal/physics/optical_helmholtz_1d.hpp"
#include "toxal/physics/optics.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using namespace toxal::optics;
void require(bool b, const char* msg) { if (!b) throw std::runtime_error(msg); }
constexpr double wavelength=1.55e-6;
Helmholtz1DResult slab(std::size_t count, Complex index, double length) {
    std::vector<double> nodes(count+1);
    for (std::size_t j=0; j<=count; ++j)
        nodes[j]=length*static_cast<double>(j)/static_cast<double>(count);
    const std::vector<Complex> eps(count,index*index);
    return solve_helmholtz_1d(wavelength,1.0,1.0,nodes,eps);
}

void matched_layer_reference() {
    constexpr double pi = std::numbers::pi_v<double>;
    constexpr double index = 1.0;
    const auto run = [](std::size_t half_cells, double sigma) {
        std::vector<double> nodes(2 * half_cells + 1);
        for (std::size_t j = 0; j < nodes.size(); ++j)
            nodes[j] = wavelength * (static_cast<double>(j) /
                static_cast<double>(2 * half_cells));
        return solve_matched_layer_1d(wavelength, index, nodes, half_cells, sigma);
    };
    for (double sigma : {0.0, 1.0, 2.0, 4.0}) {
        // Independent round-trip propagation to a Dirichlet wall, with
        // analytic cubic stretch integral over the right half of the domain.
        const Complex expected = -std::exp(Complex{-pi * sigma / 2.0, 4.0 * pi});
        const auto coarse = run(32, sigma);
        const auto fine = run(128, sigma);
        require(fine.electric_field.size() == 257 && fine.electric_field.back() == Complex{},
                "matched layer endpoint is zero");
        require(std::abs(fine.reflection - expected) <
                std::abs(coarse.reflection - expected) / 12.0,
                "matched layer complex reflection converges under refinement");
        require(std::abs(fine.reflection - expected) < 4e-4,
                "matched layer agrees with exact finite truncation");
        if (sigma == 0.0)
            require(std::abs(fine.reflectance - 1.0) < 1e-11,
                    "zero grading gives full reflection at wall");
        if (sigma == 4.0)
            require(fine.reflectance < 5e-6, "strong grading reduces reflection");
    }
    // A different index, layer length and grading order on a nonuniform mesh.
    constexpr double ni = 1.3, split = 0.37, strength = 2.5;
    constexpr std::size_t half = 160;
    std::vector<double> nonuniform(2 * half + 1);
    for (std::size_t j = 0; j <= half; ++j) {
        const double t = static_cast<double>(j) / static_cast<double>(half);
        nonuniform[j] = wavelength * split * t;
        if (j != 0)
            nonuniform[j+half] = wavelength * (split + (1.0-split)*t*t);
    }
    const auto graded = solve_matched_layer_1d(wavelength, ni, nonuniform, half, strength, 2);
    const Complex reference = -std::exp(Complex{-4.0*pi*ni*strength*(1.0-split)/3.0,
                                                4.0*pi*ni});
    require(std::abs(graded.reflection - reference) < 2e-4,
            "nonuniform matched layer agrees with analytic reference");
    bool rejected = false;
    try { (void)run(16, -1.0); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "reject amplifying layer");
}

void oblique_te_matched_layer_reference() {
    constexpr double pi = std::numbers::pi_v<double>;
    constexpr double ni = 1.4, nt = 1.2, angle = 0.49, sigma = 1.7;
    constexpr double physical_a = 0.27, physical_b = 0.33, layer = 0.40;
    const std::array<Complex, 2> eps{{{3.24, 0.14}, {1.3225, 0.0}}};
    const auto run = [&](std::size_t cells, double incident_angle) {
        std::vector<double> nodes{0.0};
        std::vector<Complex> materials;
        double left = 0.0;
        const std::array widths{physical_a, physical_b, layer};
        for (std::size_t block = 0; block < widths.size(); ++block) {
            for (std::size_t j = 1; j <= cells; ++j) {
                nodes.push_back(wavelength * (left + widths[block] *
                    (static_cast<double>(j) / static_cast<double>(cells))));
                if (block < eps.size()) materials.push_back(eps[block]);
            }
            left += widths[block];
        }
        return solve_te_oblique_matched_layer_1d(wavelength, ni, nt, incident_angle,
            nodes, materials, 2 * cells, sigma);
    };

    // Exact backward transfer through the continuous PML and two slabs.
    // The arbitrary wall derivative of one cancels in the reflection ratio.
    const double beta = ni * std::sin(angle);
    Complex electric{}, derivative{1.0, 0.0};
    const auto transfer = [&](Complex q, Complex width) {
        const Complex phase = 2.0 * pi * q * width;
        const auto c = std::cos(phase), sin_phase = std::sin(phase);
        const auto left_e = c * electric - sin_phase * derivative / q;
        derivative = q * sin_phase * electric + c * derivative;
        electric = left_e;
    };
    transfer(std::sqrt(Complex{nt*nt-beta*beta, 0.0}), {layer, layer*sigma/4.0});
    transfer(std::sqrt(eps[1]-beta*beta), physical_b);
    transfer(std::sqrt(eps[0]-beta*beta), physical_a);
    const Complex impedance{0.0, ni * std::cos(angle)};
    const Complex expected = (electric - derivative/impedance) /
                             (electric + derivative/impedance);
    const auto coarse = run(30, angle);
    const auto fine = run(120, angle);
    require(fine.electric_field.back() == Complex{}, "oblique matched-layer wall is zero");
    require(std::abs(fine.reflection - expected) < 2e-4,
            "oblique TE layered reflection matches exact transfer");
    require(std::abs(fine.reflection - expected) <
            std::abs(coarse.reflection - expected) / 11.0,
            "oblique TE layered reflection converges under refinement");

    const double critical = std::asin(nt / ni);
    for (const double nonpropagating : {critical, critical + 0.05}) {
        bool rejected = false;
        try { (void)run(30, nonpropagating); }
        catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "TE matched layer rejects critical and evanescent exits");
    }
}

void oblique_tm_matched_layer_reference() {
    constexpr double pi = std::numbers::pi_v<double>;
    constexpr double ni = 1.38, nt = 1.16, angle = 0.52, sigma = 1.8;
    constexpr double first = 0.24, second = 0.35, layer = 0.41;
    const std::array<Complex, 2> eps{{{2.96, 0.09}, {1.41, 0.0}}};

    const auto run = [&](std::size_t cells, double theta,
                         const std::array<Complex, 2>& media) {
        std::vector<double> nodes{0.0};
        std::vector<Complex> materials;
        double left = 0.0;
        const std::array widths{first, second, layer};
        for (std::size_t block = 0; block < widths.size(); ++block) {
            for (std::size_t cell = 1; cell <= cells; ++cell) {
                nodes.push_back(wavelength * (left + widths[block] *
                    (static_cast<double>(cell) / static_cast<double>(cells))));
                if (block < media.size()) materials.push_back(media[block]);
            }
            left += widths[block];
        }
        return solve_tm_oblique_matched_layer_1d(wavelength, ni, nt, theta,
            nodes, materials, 2 * cells, sigma);
    };

    // Exact state [H, (dH/ds)/epsilon], propagated backward from the
    // conducting wall. A nonzero wall H and zero electric field impose
    // zero flux, not the TE condition H=0.
    const double beta = ni * std::sin(angle);
    Complex magnetic{1.0, 0.0}, flux{};
    const auto transfer = [&](Complex e, Complex thickness) {
        const auto q = std::sqrt(e - beta*beta);
        const auto admittance = q / e;
        const auto phase = (2.0*pi) * q * thickness;
        const auto c = std::cos(phase), ss = std::sin(phase);
        const auto left_h = c * magnetic - ss * flux / admittance;
        flux = admittance * ss * magnetic + c * flux;
        magnetic = left_h;
    };
    transfer(nt*nt, {layer, layer*sigma/4.0});
    transfer(eps[1], second);
    transfer(eps[0], first);
    const Complex incident_impedance{0.0, std::cos(angle)/ni};
    const Complex expected_e_reflection = -(magnetic - flux/incident_impedance) /
                                           (magnetic + flux/incident_impedance);
    const auto coarse = run(30, angle, eps);
    const auto fine = run(120, angle, eps);
    require(std::abs(fine.scaled_magnetic_field.back()) > 1e-3,
            "TM PEC wall retains a nonzero magnetic field");
    require(std::abs(fine.reflection - expected_e_reflection) < 2e-4,
            "oblique TM electric reflection matches exact transfer");
    require(std::abs(fine.reflection - expected_e_reflection) <
            std::abs(coarse.reflection - expected_e_reflection) / 11.0,
            "oblique TM complex reflection converges under refinement");
    require(std::abs(fine.reflectance - std::norm(fine.reflection)) < 1e-15,
            "TM reflectance uses electric reflection magnitude");

    for (const double excluded_angle : {std::asin(nt/ni), std::asin(nt/ni) + 0.04}) {
        bool rejected = false;
        try { (void)run(30, excluded_angle, eps); }
        catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "TM matched layer rejects critical and evanescent exits");
    }
    auto zero = eps;
    zero[0] = {};
    bool rejected = false;
    try { (void)run(30, angle, zero); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "TM matched layer rejects zero physical permittivity");

    // For the same physical PEC at normal incidence, the electric reflection
    // is polarization independent, despite distinct scalar wall conditions.
    constexpr std::size_t cells = 256;
    const std::vector<Complex> uniform(cells/2, Complex{1.0, 0.0});
    std::vector<double> nodes(cells+1);
    for (std::size_t j = 0; j <= cells; ++j)
        nodes[j] = wavelength * static_cast<double>(j) / static_cast<double>(cells);
    const auto te = solve_matched_layer_1d(wavelength, 1.0, nodes, cells/2, 2.0);
    const auto tm = solve_tm_oblique_matched_layer_1d(
        wavelength, 1.0, 1.0, 0.0, nodes, uniform, cells/2, 2.0);
    require(std::abs(tm.reflection - te.reflection) < 7e-5,
            "TE and TM electric reflections agree at normal incidence");
}

void critical_interior_matched_layer_reference() {
    constexpr double pi = std::numbers::pi_v<double>;
    constexpr double ni = 1.4, nt = 1.22, angle = 0.64, sigma = 1.6;
    constexpr double slab = 0.44, layer = 0.56;
    constexpr unsigned power = 4;
    const double beta = ni * std::sin(angle);
    const double cutoff = beta * beta;
    require(nt * nt > cutoff, "critical interior fixture has a propagating exit");

    for (const bool tm : {false, true}) {
        for (const double delta : {-0.002, -1e-9, 0.0, 1e-9, 0.002}) {
            const Complex slab_eps{cutoff + delta, 0.0};
            // Exact backward transfer of [field, a*d(field)/ds]. Writing the
            // sine term as length*sinc(q*length) gives the finite triangular
            // limit at q^2=0 instead of dividing by the normal wave number.
            Complex field = tm ? Complex{1.0, 0.0} : Complex{};
            Complex flux = tm ? Complex{} : Complex{1.0, 0.0};
            const auto transfer = [&](Complex eps, Complex normalized_length) {
                const auto a = tm ? 1.0/eps : Complex{1.0, 0.0};
                const auto q2 = eps - cutoff;
                const auto z = std::sqrt(q2) * normalized_length;
                const auto sinc = z == Complex{} ? Complex{1.0, 0.0} : std::sin(z)/z;
                const auto c = std::cos(z);
                const auto left_field = c*field - normalized_length*sinc*flux/a;
                flux = a*q2*normalized_length*sinc*field + c*flux;
                field = left_field;
            };
            transfer(nt*nt, (2.0*pi) * Complex{layer, layer*sigma/(power+1)});
            transfer(slab_eps, (2.0*pi)*slab);
            const Complex impedance{0.0, tm ? std::cos(angle)/ni : ni*std::cos(angle)};
            const auto expected = (tm ? -1.0 : 1.0) *
                (field - flux/impedance) / (field + flux/impedance);

            const auto fem = [&](std::size_t cells) {
                std::vector<double> nodes(2*cells+1);
                for (std::size_t j = 0; j <= cells; ++j) {
                    const double t = static_cast<double>(j)/static_cast<double>(cells);
                    nodes[j] = wavelength*slab*t;
                    if (j != 0)
                        nodes[cells+j] = wavelength*(slab+layer*t);
                }
                const std::vector<Complex> materials(cells, slab_eps);
                if (tm) {
                    const auto result = solve_tm_oblique_matched_layer_1d(
                        wavelength, ni, nt, angle, nodes, materials, cells, sigma, power);
                    return std::pair{result.reflection, result.scaled_magnetic_field};
                }
                const auto result = solve_te_oblique_matched_layer_1d(
                    wavelength, ni, nt, angle, nodes, materials, cells, sigma, power);
                return std::pair{result.reflection, result.electric_field};
            };
            const auto coarse = fem(36);
            const auto fine = fem(144);
            const double error = std::abs(fine.first - expected);
            require(error < 3e-4, "interior cutoff reflection matches finite transfer");
            require(error < std::abs(coarse.first - expected) / 11.0,
                    "interior cutoff reflection converges under refinement");
            if (delta == 0.0) {
                const auto a = fine.second.front(), b = fine.second[144];
                require(std::abs(b - a) > 1e-3, "critical slab has a nontrivial linear field");
                for (std::size_t j = 0; j <= 144; ++j)
                    require(std::abs(fine.second[j] - (a + (b-a) *
                            (static_cast<double>(j)/144.0))) < 2e-10,
                            "exactly critical physical slab has an affine field");
            }
        }
    }
}

void graded_multilayer_reference() {
    // Independent exact propagation of [E,dE/ds], s=k0*x, rather than
    // the scattering cascade used by the existing single-slab tests.
    constexpr double ni=1.3, nt=1.8;
    constexpr double pi=std::numbers::pi_v<double>;
    const Complex I{0,1};
    const std::array<Complex,3> index{{1.55,{0.25,2.0},{2.2,0.08}}};
    const std::array<double,3> width{{0.18,0.07,0.31}};
    std::array<Complex,4> exact_e{}, exact_d{};
    exact_e.back()=1.0;
    exact_d.back()=I*nt;
    for (std::size_t j=index.size(); j-- > 0;) {
        const auto n=index[j];
        const auto phase=n*(2*pi*width[j]);
        const auto c=std::cos(phase), s=std::sin(phase);
        exact_e[j]=c*exact_e[j+1]-s*exact_d[j+1]/n;
        exact_d[j]=n*s*exact_e[j+1]+c*exact_d[j+1];
    }
    const Complex exact_t=2.0/(exact_e.front()+exact_d.front()/(I*ni));
    for (std::size_t j=0;j<exact_e.size();++j) {
        exact_e[j]*=exact_t;
        exact_d[j]*=exact_t;
    }
    const Complex exact_r=exact_e.front()-1.0;
    const auto flux=[&](std::size_t j) {
        return std::imag(std::conj(exact_e[j])*exact_d[j])/ni;
    };
    const auto run=[&](std::size_t m, double origin, bool reverse) {
        std::vector<double> nodes{origin};
        std::vector<Complex> eps;
        for(std::size_t j=0;j<index.size();++j) {
            const std::size_t layer=reverse ? index.size()-1-j : j;
            const double start=nodes.back();
            for(std::size_t q=1;q<=m;++q) {
                const double u=static_cast<double>(q)/static_cast<double>(m);
                nodes.push_back(start+wavelength*width[layer]*std::pow(u,1.25));
                eps.push_back(index[layer]*index[layer]);
            }
        }
        return solve_helmholtz_1d(wavelength,reverse?nt:ni,reverse?ni:nt,nodes,eps);
    };
    const auto coarse=run(80,0,false);
    const auto fine=run(160,0,false);
    require(std::abs(fine.transmission-exact_t)<0.30*std::abs(coarse.transmission-exact_t),
            "graded multilayer second-order transmission convergence");
    require(std::abs(fine.reflection-exact_r)<3e-5,"graded multilayer complex reflection");
    require(std::abs(fine.transmission-exact_t)<1e-4,"graded multilayer complex transmission");
    for (std::size_t j=0;j<exact_e.size();++j)
        require(std::abs(fine.electric_field[j*160]-exact_e[j])<1e-4,
                "graded multilayer interface field");
    for (std::size_t j=0;j<index.size();++j) {
        double loss=0;
        for(std::size_t q=0;q<160;++q) {
            const double cell=fine.cell_absorptance[j*160+q];
            require(cell>=0,"graded multilayer passive cell");
            loss+=cell;
        }
        require(std::abs(loss-(flux(j)-flux(j+1)))<1e-5,
                "layer absorption matches exact flux drop");
    }
    require(std::abs(fine.power_balance_residual)<1e-10,"graded multilayer energy balance");
    const auto translated=run(160,10*wavelength,false);
    require(std::abs(translated.transmission-fine.transmission)<1e-10,
            "mesh translation preserves transmission reference planes");
    const auto reversed=run(160,0,true);
    // Reciprocity is exact for mirrored meshes; grading here is rebuilt
    // from each layer's new left endpoint, so compare at discretization accuracy.
    require(std::abs(reversed.transmittance-fine.transmittance)<2e-4,
            "asymmetric reciprocal multilayer power transmission");
}

}
int main() {
    try {
        matched_layer_reference();
        oblique_te_matched_layer_reference();
        oblique_tm_matched_layer_reference();
        critical_interior_matched_layer_reference();
        graded_multilayer_reference();
        const Complex exact = std::exp(Complex{0,2*std::numbers::pi_v<double>*0.73});
        const auto coarse=slab(40,1.0,0.73*wavelength);
        const auto fine=slab(80,1.0,0.73*wavelength);
        require(std::abs(fine.transmission-exact)<0.30*std::abs(coarse.transmission-exact),
                "second-order uniform wave convergence");
        require(fine.reflectance<1e-6 && std::abs(fine.power_balance_residual)<1e-11,
                "lossless uniform power");
        for (Complex index : {Complex{1.7,0},Complex{1.7,0.25},Complex{0.2,3.0}}) {
            const double d=0.37*wavelength;
            const std::array<Layer,1> layers{{{index,d}}};
            const auto reference=normal_incidence_stack(wavelength,1.0,1.0,layers);
            const auto fem=slab(400,index,d);
            require(std::abs(fem.reflection-reference.reflection)<2e-4,"slab complex reflection");
            require(std::abs(fem.transmission-reference.transmission)<2e-4,"slab complex transmission");
            require(std::abs(fem.absorptance-reference.absorptance)<2e-4,"slab absorption");
            require(std::abs(fem.power_balance_residual)<1e-10,"discrete energy balance");
            for (double a : fem.cell_absorptance) require(a>=0,"passive cell loss");
        }
        // A deliberately coarse element forces an adjacent pivot: diagonal real
        // part vanishes at h=sqrt(3), while the off-diagonal exceeds the end load.
        const std::array<double,2> x{0,wavelength*std::sqrt(3.0)/(2*std::numbers::pi_v<double>)};
        const std::array<Complex,1> e{1.0};
        const auto pivot=solve_helmholtz_1d(wavelength,0.1,0.1,x,e);
        require(std::abs(pivot.power_balance_residual)<1e-12,"pivoted solve power");
        bool rejected=false;
        const std::array<Complex,1> gain{Complex{1,-0.1}};
        try { (void)solve_helmholtz_1d(wavelength,1,1,x,gain); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"reject gain");
        rejected=false;
        const std::array<double,2> repeated{0,0};
        try { (void)solve_helmholtz_1d(wavelength,1,1,repeated,e); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"reject zero-length element");
        std::cout<<"TOXAL optical Helmholtz FEM reference tests passed\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n'; return 1;
    }
}
