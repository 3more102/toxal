#include "test_framework.hpp"

#include "toxal/model/oriented_thermal_material_3d.hpp"
#include <algorithm>
#include <limits>

namespace {
using namespace toxal::fem;
using namespace toxal::model;
constexpr MaterialAxes3D rotated{{{0.8,-0.6,0},{0.6,0.8,0},{0,0,1}}};
constexpr MaterialAxes3D identity{{{1,0,0},{0,1,0},{0,0,1}}};
NonlinearHeatMaterial3D local_material() {
    return {[](double t) {
        const double s=1+(t-300)*0.1;
        return SymmetricTensor3D{2*s,7*s,4*s,0,0,0};
    }, [](double, double){ return 12.; }};
}
template<class F> bool rejects(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}
}

TOXAL_TEST(oriented_thermal_material_rotates_tensor_but_not_capacity) {
    const auto local = local_material();
    const auto law=orient_thermal_material_3d(local,rotated);
    for (double t : {300.,305.,310.}) {
        const double s=1+(t-300)*0.1;
        const auto k=law.conductivity(t);
        TOXAL_REQUIRE_NEAR(k.xx,3.8*s,1e-14);
        TOXAL_REQUIRE_NEAR(k.yy,5.2*s,1e-14);
        TOXAL_REQUIRE_NEAR(k.xy,-2.4*s,1e-14);
        TOXAL_REQUIRE_NEAR(k.zz,4*s,1e-14);
        TOXAL_REQUIRE(k.xz==0 && k.yz==0);
    }
    TOXAL_REQUIRE(law.enthalpy_secant(300,310)==12);
    const auto unchanged=orient_thermal_material_3d(local,identity).conductivity(300);
    TOXAL_REQUIRE(unchanged.xx==2 && unchanged.yy==7 && unchanged.zz==4 && unchanged.xy==0);
}

TOXAL_TEST(oriented_thermal_material_rejects_bad_axes_and_missing_callbacks) {
    auto r=rotated; r[1][0]=r[0][0];
    TOXAL_REQUIRE(rejects([&]{ static_cast<void>(orient_thermal_material_3d(local_material(),r)); }));
    r=identity; r[0][0]=-1;
    TOXAL_REQUIRE(rejects([&]{ static_cast<void>(orient_thermal_material_3d(local_material(),r)); }));
    r=identity; r[0][0]=std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(rejects([&]{ static_cast<void>(orient_thermal_material_3d(local_material(),r)); }));
    TOXAL_REQUIRE(rejects([&]{ static_cast<void>(orient_thermal_material_3d({},identity)); }));
}

TOXAL_TEST(oriented_thermal_material_recovers_analytic_field_and_rejects_wrong_orientation) {
    const auto exact=[](double x,double,double){return 300+2*x;};
    // Kxx=3.8(1+0.2x), Kxy=-2.4(1+0.2x), grad(T)=(2,0,0).
    // Therefore -div(K grad(T))=-1.52, and y-face flux is ±4.8(1+0.2x).
    for (const std::size_t n : {1,2,4}) {
        const auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
        TransientHeat3DProblem p;
        p.diffusion.mesh=box.mesh;
        p.diffusion.source=[](double,double,double){return -1.52;};
        for (const auto& point:box.mesh.nodes) p.initial_temperature.push_back(exact(point.x,point.y,point.z));
        for (const auto& face:box.boundary_faces) {
            const auto on=[&](auto predicate) {
                return std::all_of(face.begin(),face.end(),[&](std::size_t i){return predicate(box.mesh.nodes[i]);});
            };
            if (on([](auto v){return v.x==0;}) || on([](auto v){return v.x==1;})) {
                p.diffusion.dirichlet_faces.push_back({face,exact});
            } else if (on([](auto v){return v.y==0;})) {
                p.diffusion.neumann_faces.push_back({face,[](double x,double,double){return -4.8*(1+0.2*x);}});
            } else if (on([](auto v){return v.y==1;})) {
                p.diffusion.robin_faces.push_back({face,[](double,double,double){return 2.;},
                    [](double x,double,double){return 300+2*x-2.4*(1+0.2*x);}});
            }
        }
        NonlinearHeatStep3DOptions opts;
        opts.time_step=0.1;
        opts.max_iterations=80;
        opts.relaxation=0.8;
        const auto good=solve_nonlinear_heat_step_3d(p,orient_thermal_material_3d(local_material(),rotated),opts);
        TOXAL_REQUIRE(good.converged);
        for (std::size_t i=0; i<good.temperature.size(); ++i)
            TOXAL_REQUIRE_NEAR(good.temperature[i],p.initial_temperature[i],2e-7);
        if (n==4) {
            const auto wrong=solve_nonlinear_heat_step_3d(p,local_material(),opts);
            TOXAL_REQUIRE(wrong.converged);
            double bad=0;
            for (std::size_t i=0; i<wrong.temperature.size(); ++i)
                bad=std::max(bad,std::abs(wrong.temperature[i]-p.initial_temperature[i]));
            TOXAL_REQUIRE(bad>0.05);
        }
    }
}
