#include "test_framework.hpp"

#include "toxal/fvm/transient_heat_3d.hpp"
#include "toxal/physics/cartesian_optical_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace {
using namespace toxal;
constexpr double depth=0x1p-20;
constexpr double width=2*depth, height=3*depth;
constexpr double aperture=width*height;
constexpr double irradiation=5e8;
constexpr double capacity=1.6e6;
constexpr std::size_t slabs=128;
const std::array layers{optics::Layer{{1.7,0},depth/2},optics::Layer{{2.25,.18},depth/2}};
const physics::PlanarIllumination light{1.5*depth,1.,1.35,irradiation};

std::vector<double> planes() {
    std::vector<double> z;
    for (std::size_t i=0;i<=slabs;++i) z.push_back(depth*static_cast<double>(i)/slabs);
    return z;
}
std::vector<optics::Complex> material() {
    std::vector<optics::Complex> epsilon;
    for (std::size_t i=0;i<slabs;++i) {
        const auto n=layers[i<slabs/2?0:1].index;
        epsilon.push_back(n*n);
    }
    return epsilon;
}
const fvm::CartesianCellFaces3D grid{{
    {0.,width/8,width/2,width},{0.,height/3,height},{0.,depth*.17,depth*.43,depth*.73,depth}}};

template<class F>
bool invalid(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
} // namespace

TOXAL_TEST(cartesian_optical_heat_3d_conserves_stack_power_on_nonaligned_cells) {
    const auto z=planes();
    const auto result=physics::project_cartesian_optical_heat_3d(grid,z,material(),light);
    const auto stack=optics::normal_incidence_stack(light.vacuum_wavelength_m,1.,1.35,layers);
    TOXAL_REQUIRE_NEAR(result.incident_W,irradiation*aperture,1e-18);
    TOXAL_REQUIRE_NEAR(result.absorbed_W,result.incident_W*stack.absorptance,8e-4*result.absorbed_W);
    TOXAL_REQUIRE(result.optical_power_audit.max_interface_jump<1e-10);
    std::size_t c=0;
    double total=0;
    for (std::size_t k=0;k+1<grid[2].size();++k) {
        const auto lo=grid[2][k], hi=grid[2][k+1];
        double normalized=0;
        for (std::size_t s=0;s<slabs;++s)
            normalized+=result.optical.cell_absorptance[s]*
                std::max(0.,std::min(hi,z[s+1])-std::max(lo,z[s]))/(z[s+1]-z[s]);
        const auto reference=irradiation*normalized/(hi-lo);
        for (std::size_t j=0;j+1<grid[1].size();++j)
            for (std::size_t i=0;i+1<grid[0].size();++i) {
                const auto q=result.cell_density_W_m3.at(c++);
                TOXAL_REQUIRE_NEAR(q,reference,1e-14*std::max(1.,reference));
                total+=q*(grid[0][i+1]-grid[0][i])*(grid[1][j+1]-grid[1][j])*(hi-lo);
            }
    }
    TOXAL_REQUIRE(c==result.cell_density_W_m3.size());
    TOXAL_REQUIRE_NEAR(total,result.absorbed_W,2e-17);
}

TOXAL_TEST(cartesian_optical_heat_3d_transient_stores_optical_and_background_energy) {
    const auto r=physics::project_cartesian_optical_heat_3d(grid,planes(),material(),light);
    fvm::TransientHeat3DProblem p;
    p.spatial.nx=3; p.spatial.ny=2; p.spatial.nz=4;
    p.spatial.width_m=width; p.spatial.height_m=height; p.spatial.depth_m=depth;
    p.spatial.axis_faces_m=grid;
    p.spatial.conductivity_W_m_K.assign(24,1.7);
    p.volumetric_capacity_J_m3_K.assign(24,capacity);
    p.initial_temperature_K.assign(24,300.);
    p.spatial.source_W_m3=r.cell_density_W_m3;
    constexpr double background=1e13;
    for (auto& q:p.spatial.source_W_m3) q+=background;
    p.dt_s=1e-9; p.steps=4; p.energy_limit_J=1e-21;
    const linalg::SolverOptions options{4000,2e-13,1e-21,linalg::PreconditionerType::IncompleteCholesky0};
    const auto thermal=fvm::solve_transient_heat_3d(p,options);
    TOXAL_REQUIRE(thermal.state==fvm::HeatRunState::Complete);
    TOXAL_REQUIRE(thermal.accepted.size()==4);
    const auto injected=(r.absorbed_W+background*aperture*depth)*p.dt_s*4.;
    double generated=0, stored=0;
    for (const auto& step:thermal.accepted) {
        generated+=step.source_J;
        stored+=step.stored_J;
        TOXAL_REQUIRE_NEAR(step.outward_J,0.,0.);
    }
    TOXAL_REQUIRE_NEAR(generated,injected,1e-23);
    TOXAL_REQUIRE_NEAR(stored,injected,1e-21);
    double mean=0;
    std::size_t c=0;
    for (std::size_t k=0;k<4;++k)
        for (std::size_t j=0;j<2;++j)
            for (std::size_t i=0;i<3;++i)
                mean+=thermal.temperature_K[c++]*(grid[0][i+1]-grid[0][i])*
                    (grid[1][j+1]-grid[1][j])*(grid[2][k+1]-grid[2][k])/(aperture*depth);
    TOXAL_REQUIRE_NEAR(mean,300.+injected/(capacity*aperture*depth),1e-9);
}

TOXAL_TEST(cartesian_optical_heat_3d_rejects_mismatched_geometry_and_handles_dark_input) {
    auto dark=light;
    dark.irradiance_W_m2=0.;
    const auto r=physics::project_cartesian_optical_heat_3d(grid,planes(),material(),dark);
    TOXAL_REQUIRE(r.absorbed_W==0.);
    TOXAL_REQUIRE(std::all_of(r.cell_density_W_m3.begin(),r.cell_density_W_m3.end(),
                             [](double q){return q==0.;}));
    auto bad=grid;
    bad[2].back()*=2.;
    TOXAL_REQUIRE(invalid([&]{(void)physics::project_cartesian_optical_heat_3d(bad,planes(),material(),light);}));
    bad=grid;
    bad[0][1]=bad[0][2];
    TOXAL_REQUIRE(invalid([&]{(void)physics::project_cartesian_optical_heat_3d(bad,planes(),material(),light);}));
    auto negative=light;
    negative.irradiance_W_m2=-1.;
    TOXAL_REQUIRE(invalid([&]{(void)physics::project_cartesian_optical_heat_3d(grid,planes(),material(),negative);}));
    auto gain=material();
    gain[0]={1.,-.1};
    TOXAL_REQUIRE(invalid([&]{(void)physics::project_cartesian_optical_heat_3d(grid,planes(),gain,light);}));
}
