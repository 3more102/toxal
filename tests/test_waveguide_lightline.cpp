#include "test_framework.hpp"
#include "toxal/physics/waveguide_modes_2d.hpp"
#include <cmath>
#include <numbers>
#include <vector>
using namespace toxal;
namespace {
physics::WaveguideModeProblem2D slab(double lambda,double delta,double V,double Hratio,
       physics::WaveguidePolarization2D pol,std::size_t n=24){
    constexpr double clad=1.45;
    double k=2*std::numbers::pi/lambda;
    double a=V/(k*std::sqrt(delta)),H=Hratio*a;
    double w=2*H/n;
    auto box=fem::make_rectangle_mesh_2d(0.,w,-H,H,1,n);
    physics::WaveguideModeProblem2D p;
    p.mesh=box.mesh;p.vacuum_wavelength_m=lambda;p.cladding_index=clad;p.polarization=pol;
    for(auto i:box.boundary_nodes){
      auto q=p.mesh.nodes[i];
      if(std::abs(std::abs(q.y)-H)<=1e-12*H)p.dirichlet_boundary_nodes.push_back(i);
    }
    for(auto t:p.mesh.elements){
      double y=0.;for(auto i:t)y+=p.mesh.nodes[i].y/3.;
      p.materials.push_back({clad*clad+(std::abs(y)<a?delta:0.),1.});
    }
    return p;
}
linalg::SparseSymmetricEigenOptions options(){linalg::SparseSymmetricEigenOptions o;o.max_subspace=128;o.relative_tolerance=1e-8;return o;}
}
TOXAL_TEST(waveguide_weak_guiding_mode_not_silently_dropped){
    for(auto pol:{physics::WaveguidePolarization2D::TE_Ez,physics::WaveguidePolarization2D::TM_Hz}){
        auto p=slab(1.55e-6,1e-7,1.2,6.,pol);
        auto r=physics::solve_waveguide_modes_2d(p,2,options());
        TOXAL_REQUIRE(r.converged);
        TOXAL_REQUIRE(!r.modes.empty());
        const double gap=r.modes.front().effective_index*r.modes.front().effective_index-
                          p.cladding_index*p.cladding_index;
        TOXAL_REQUIRE(gap>1e-8&&gap<1e-7);
    }
}
TOXAL_TEST(waveguide_dimensional_rescaling_preserves_mode_index){
    for(auto pol:{physics::WaveguidePolarization2D::TE_Ez,physics::WaveguidePolarization2D::TM_Hz}){
        auto p=slab(1.55e-6,.15,1.2,6.,pol);
        auto q=slab(1e5,.15,1.2,6.,pol);
        auto r=physics::solve_waveguide_modes_2d(p,2,options());
        auto s=physics::solve_waveguide_modes_2d(q,2,options());
        TOXAL_REQUIRE(r.converged && s.converged);
        TOXAL_REQUIRE(!r.modes.empty()&&!s.modes.empty());
        TOXAL_REQUIRE_NEAR(r.modes.front().effective_index,s.modes.front().effective_index,1e-10);
        TOXAL_REQUIRE_NEAR(r.modes.front().core_confinement_factor,s.modes.front().core_confinement_factor,1e-9);
    }
}
TOXAL_TEST(waveguide_lightline_below_cutoff_finite_window_empty){
    auto p=slab(1.55e-6,.15,.35,3.,physics::WaveguidePolarization2D::TE_Ez);
    auto r=physics::solve_waveguide_modes_2d(p,2,options());
    TOXAL_REQUIRE(r.converged && r.modes.empty());
}
TOXAL_TEST(waveguide_exact_discrete_lightline_reports_ambiguity){
    physics::WaveguideModeProblem2D p;
    p.mesh={{{-1,-1},{1,-1},{1,1},{-1,1},{0,0}},
            {{0,1,4},{1,2,4},{2,3,4},{3,0,4}}};
    // With exterior nodes fixed the sole interior basis has Kgrad=4,
    // M=2/3 for k0=1. Set index contrast=6 for exact discrete cutoff.
    p.vacuum_wavelength_m=2*std::numbers::pi;p.cladding_index=1.;
    p.materials.assign(4,{7.,1.});
    auto r=physics::solve_waveguide_modes_2d(p,1,options());
    TOXAL_REQUIRE(r.modes.empty());
    TOXAL_REQUIRE(!r.converged);
}
TOXAL_TEST(waveguide_preserves_si_weighted_modal_mass){
    for(auto pol:{physics::WaveguidePolarization2D::TE_Ez,physics::WaveguidePolarization2D::TM_Hz}){
        auto p=slab(1.55e-6,.15,1.2,6.,pol);
        auto r=physics::solve_waveguide_modes_2d(p,2,options());
        TOXAL_REQUIRE(!r.modes.empty());
        auto u=r.modes.front().scalar_field;
        double mass=0.;
        for(std::size_t i=0;i<p.mesh.elements.size();i++){
            auto t=p.mesh.elements[i];auto a=p.mesh.nodes[t[0]], b=p.mesh.nodes[t[1]], c=p.mesh.nodes[t[2]];
            double A=.5*std::abs((b.x-a.x)*(c.y-a.y)-(c.x-a.x)*(b.y-a.y));
            double w=pol==physics::WaveguidePolarization2D::TE_Ez?1./p.materials[i].relative_permeability:1./p.materials[i].relative_permittivity;
            double x=u[t[0]],y=u[t[1]],z=u[t[2]];
            mass+=A*w/12*(x*x+y*y+z*z+(x+y+z)*(x+y+z));
        }
        TOXAL_REQUIRE_NEAR(mass,1.,1e-10);
    }
}
