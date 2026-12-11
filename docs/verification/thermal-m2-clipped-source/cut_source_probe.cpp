#include "toxal/fem/tetrahedron_h1.hpp"
#include "toxal/fem/transient_heat_3d.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

int main(int argc,char** argv) try {
    using namespace toxal::fem;
    unsigned n{};
    if (argc!=3) throw std::invalid_argument("Usage: cut_source_probe N degree2|degree3|clip");
    const std::string_view size=argv[1], mode=argv[2];
    const auto parsed=std::from_chars(size.begin(),size.end(),n);
    if (parsed.ec!=std::errc{} || parsed.ptr!=size.end() || n<1 || n>64 ||
        (mode!="degree2" && mode!="degree3" && mode!="clip"))
        throw std::invalid_argument("Invalid size or source mode");

    constexpr double plane=.731, dt=.03125;
    TransientHeat3DProblem p;
    p.diffusion.mesh=make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n).mesh;
    const auto& mesh=p.diffusion.mesh;
    p.diffusion.diffusivity=[](double,double,double) {return 1.;};
    p.volumetric_capacity=[](double,double,double) {return 1.;};
    p.initial_temperature.assign(mesh.nodes.size(),0.);
    if (mode=="clip") {
        p.cell_positive_affine_source.reserve(mesh.elements.size());
        for (const auto& cell : mesh.elements) {
            std::array<double,4> q{};
            for (std::size_t j=0;j<q.size();++j) q[j]=mesh.nodes[cell[j]].x-plane;
            p.cell_positive_affine_source.push_back(q);
        }
    } else {
        p.diffusion.source=[](double x,double,double) {return std::max(0.,x-plane);};
        if (mode=="degree3") p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    }

    TransientHeat3DOptions opts;
    opts.time_step=dt;
    opts.solver_options.relative_tolerance=1e-12;
    const auto r=solve_transient_heat_3d(p,opts);
    const auto& d=r.diagnostics.at(0);
    constexpr double expected=dt*(1.-plane)*(1.-plane)/2.;
    const auto err=std::abs(d.source_energy-expected);
    if ((mode=="clip" && err>3e-15) || std::abs(d.heat_content-expected)>err+1e-12)
        throw std::runtime_error("Analytic source or independent heat-content check failed.");
    std::cout<<std::setprecision(16)<<n<<','<<mesh.elements.size()<<','<<mesh.nodes.size()<<','
             <<mode<<','<<expected<<','<<d.source_energy<<','<<err<<','<<d.heat_content<<','
             <<d.balance_residual<<','<<r.linear_solvers.at(0).iterations<<'\n';
} catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
