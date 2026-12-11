#include "test_framework.hpp"

#include "toxal/fvm/conservative_cell_transfer_3d.hpp"
#include "toxal/fvm/transient_heat_3d.hpp"

#include <array>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using namespace toxal::fvm;

template<class Fn>
bool invalid(Fn call) {
    try { call(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
} // namespace

TOXAL_TEST(fvm_cell_transfer_3d_signed_nonaligned_exact_subvolumes) {
    const CartesianCellFaces3D input{{{0,.5,1},{0,.5,1},{0,.5,1}}};
    const CartesianCellFaces3D output{{{0,.25,1},{0,.75,1},{0,.25,1}}};
    // Distinct octant powers, x fastest. Independent overlap weights for the
    // first cell: all x/z in low octants, two-thirds of y in its low octant.
    const std::vector<double> power{-3.,2.,6.,4.,19.,-8.,-2.,12.};
    const auto actual=transfer_cell_averages_3d(input,output,power);
    const std::array<double,8> exact{0.,16./9.,6.,14./3.,8.,8./3.,2./3.,58./9.};
    const std::array<double,8> volume{3./64,9./64,1./64,3./64,9./64,27./64,3./64,9./64};
    double total=0;
    for (std::size_t i=0;i<actual.size();++i) {
        TOXAL_REQUIRE_NEAR(actual[i],exact[i],2e-14);
        total+=volume[i]*actual[i];
    }
    TOXAL_REQUIRE_NEAR(total,30./8,2e-14);
    TOXAL_REQUIRE(transfer_cell_averages_3d(input,input,power)==power);
    const CartesianCellFaces3D one{{{0,1},{0,1},{0,1}}};
    TOXAL_REQUIRE_NEAR(transfer_cell_averages_3d(input,one,power).at(0),30./8,1e-14);
}

TOXAL_TEST(fvm_cell_transfer_3d_rejects_invalid_fields_and_geometry) {
    const CartesianCellFaces3D good{{{-1,0},{2,3},{4,5}}};
    const std::vector<double> v{7};
    TOXAL_REQUIRE(transfer_cell_averages_3d(good,good,v)==v);
    auto bad=good;
    bad[0]={-1,0,0};
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(good,bad,v);}));
    bad[0]={-1,1};
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(good,bad,v);}));
    bad[0]={-1,std::numeric_limits<double>::quiet_NaN(),0};
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(bad,good,v);}));
    bad[0].clear();
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(bad,good,v);}));
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(good,good,{});}));
    const std::vector<double> inf{std::numeric_limits<double>::infinity()};
    TOXAL_REQUIRE(invalid([&]{(void)transfer_cell_averages_3d(good,good,inf);}));
}

TOXAL_TEST(fvm_cell_transfer_3d_drives_insulated_transient_with_same_power) {
    const CartesianCellFaces3D input{{{0,.25,1},{0,1},{0,1}}};
    const CartesianCellFaces3D output{{{0,.5,1},{0,.25,1},{0,1}}};
    const std::array<double,2> q{10.,2.};
    TransientHeat3DProblem p;
    p.spatial.nx=2; p.spatial.ny=2; p.spatial.nz=1;
    p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;
    p.spatial.axis_faces_m=output;
    p.spatial.source_W_m3=transfer_cell_averages_3d(input,output,q);
    p.spatial.conductivity_W_m_K.assign(4,2.);
    p.volumetric_capacity_J_m3_K.assign(4,8.);
    p.initial_temperature_K.assign(4,300.);
    p.dt_s=.25; p.steps=4; p.energy_limit_J=1e-9;
    const auto r=solve_transient_heat_3d(p);
    TOXAL_REQUIRE(r.state==HeatRunState::Complete);
    TOXAL_REQUIRE(r.accepted.size()==4);
    double source=0,storage=0;
    for (const auto& step:r.accepted) {
        source+=step.source_J;
        storage+=step.stored_J;
        TOXAL_REQUIRE_NEAR(step.outward_J,0,0);
    }
    TOXAL_REQUIRE_NEAR(source,4.,1e-13);
    TOXAL_REQUIRE_NEAR(storage,4.,1e-9);
    // Independent two-control-volume BE solve: mean T starts at 300 and gains
    // 4/8 K; difference d obeys d_next=(d + 4 dt/8)/(1+16 dt/8).
    double difference=0;
    for (int step=0;step<4;++step) difference=(difference+.125)/1.5;
    for (std::size_t i=0;i<4;++i)
        TOXAL_REQUIRE_NEAR(r.temperature_K[i],300.5+(i%2==0?.5:-.5)*difference,2e-10);
}
