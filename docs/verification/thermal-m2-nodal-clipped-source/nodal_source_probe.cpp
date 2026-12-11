#include "toxal/fem/tetrahedron_h1.hpp"
#include "toxal/fem/transient_heat_3d.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

int main(int argc,char** argv) try {
    using namespace toxal::fem;
    unsigned n{};
    if (argc!=4) throw std::invalid_argument("Usage: nodal_source_probe N cell|nodal FIELD");
    const std::string_view size=argv[1], mode=argv[2];
    const auto parsed=std::from_chars(size.begin(),size.end(),n);
    if (parsed.ec!=std::errc{} || parsed.ptr!=size.end() || n<1 || n>64 ||
        (mode!="cell" && mode!="nodal"))
        throw std::invalid_argument("Invalid size or source mode");

    constexpr double plane=2.729, dt=.03125;
    TransientHeat3DProblem p;
    p.diffusion.mesh=make_box_mesh_3d(0.,1.,0.,1.,0.,1.,n,n,n).mesh;
    const auto& mesh=p.diffusion.mesh;
    p.diffusion.diffusivity=[](double,double,double) {return 1.;};
    p.volumetric_capacity=[](double,double,double) {return 1.;};
    p.initial_temperature.assign(mesh.nodes.size(),0.);
    const auto potential=[&](std::size_t i) {
        const auto& a=mesh.nodes[i];
        return a.x+a.y+a.z-plane;
    };
    const auto bytes=mode=="cell" ? 4*mesh.elements.size()*sizeof(double)
                                   : mesh.nodes.size()*sizeof(double);
    if (mode=="cell") {
        p.cell_positive_affine_source.reserve(mesh.elements.size());
        for (const auto& cell:mesh.elements)
            p.cell_positive_affine_source.push_back(
                {potential(cell[0]),potential(cell[1]),potential(cell[2]),potential(cell[3])});
    } else {
        p.nodal_positive_affine_source.reserve(mesh.nodes.size());
        for (std::size_t i=0;i<mesh.nodes.size();++i)
            p.nodal_positive_affine_source.push_back(potential(i));
    }
    TransientHeat3DOptions opts;
    opts.time_step=dt;
    opts.solver_options.relative_tolerance=1e-12;
    const auto r=solve_transient_heat_3d(p,opts);
    const auto& d=r.diagnostics.at(0);
    // The active region is a simplex after replacing each coordinate by 1-x.
    // Integrate (h-x-y-z) over that simplex: h^4/24, h=3-plane.
    constexpr double h=3.-plane;
    constexpr double expected=dt*h*h*h*h/24.;
    const auto err=std::abs(d.source_energy-expected);
    if (err>1e-17 || std::abs(d.heat_content-expected)>1e-12 ||
        std::abs(d.balance_residual)>1e-12)
        throw std::runtime_error("Analytic source or heat-content check failed.");
    std::ofstream field(argv[3],std::ios::binary);
    field.write(reinterpret_cast<const char*>(r.temperature.data()),
                static_cast<std::streamsize>(r.temperature.size()*sizeof(double)));
    field.close();
    if (!field) throw std::runtime_error("Could not save the actual temperature field.");
    std::cout<<std::setprecision(17)<<n<<','<<mesh.elements.size()<<','<<mesh.nodes.size()<<','
             <<mode<<','<<bytes<<','<<expected<<','<<d.source_energy<<','<<err<<','
             <<d.heat_content<<','<<d.balance_residual<<','<<r.linear_solvers.at(0).iterations<<'\n';
} catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
