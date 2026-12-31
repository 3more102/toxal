#include "test_framework.hpp"
#include "toxal/physics/certified_planar_heat_3d.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
using namespace toxal;
namespace {
physics::CertifiedPlanarHeatProblem3D coupon(){
 physics::CertifiedPlanarHeatProblem3D p;const double L=0x1p-20;
 p.mesh=fem::make_box_mesh_3d(0,L,0,L,0,L,2,2,3).mesh;
 for(std::size_t i=0;i<p.mesh.nodes.size();++i)if(p.mesh.nodes[i].z==0||p.mesh.nodes[i].z==L)p.fixed_nodes.push_back(i);
 p.conductivity_W_m_K.assign(p.mesh.elements.size(),1.7);
 for(int i=0;i<16;++i){p.optical_planes_m.push_back(L*i/16);p.relative_permittivity.emplace_back(2.25,i<8?0.:.18);}
 p.optical_planes_m.push_back(L);p.vacuum_wavelength_m=1.5*L;p.aperture_m2=L*L;p.irradiance_W_m2=5e8;return p;
}
}
TOXAL_TEST(certified_planar_heat_matrix_free_field_and_budget){
 auto p=coupon();auto r=physics::solve_certified_planar_heat_3d(p);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::Qualified);
 TOXAL_REQUIRE(r.attempts.size()==1&&r.attempts[0].matrix_free&&r.attempts[0].operator_applications>0);
 TOXAL_REQUIRE(r.attempts[0].certificate->status==physics::ThermalDiscreteCertificateStatus3D::WithinTolerance);
 TOXAL_REQUIRE(r.qualified_temperature_rise_K.size()==p.mesh.nodes.size());
 TOXAL_REQUIRE(std::abs(r.attempts[0].energy->generated_heat-r.deposition.absorbed_W)<=r.power_limit_W);
 for(auto i:p.fixed_nodes)TOXAL_REQUIRE(r.qualified_temperature_rise_K[i]==0.);
}
TOXAL_TEST(certified_planar_heat_fallback_and_no_fallback){
 auto p=coupon();physics::CertifiedPlanarHeatOptions3D o;o.matrix_free.max_iterations=1;
 auto r=physics::solve_certified_planar_heat_3d(p,o);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::Qualified&&r.attempts.size()==2);
 TOXAL_REQUIRE(r.attempts[0].status==physics::PlanarHeatAttemptStatus::LinearNonconvergence&&!r.attempts[1].matrix_free);
 o.allow_assembled_fallback=false;r=physics::solve_certified_planar_heat_3d(p,o);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::NoQualifiedThermalField&&r.qualified_temperature_rise_K.empty());
}
TOXAL_TEST(certified_planar_heat_optical_gate_and_certificate_gate){
 auto p=coupon();physics::CertifiedPlanarHeatOptions3D o;o.optical_fraction_tolerance=1e-30;
 auto r=physics::solve_certified_planar_heat_3d(p,o);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::OpticalBudgetFailed&&r.attempts.empty()&&r.qualified_temperature_rise_K.empty());
 o.optical_fraction_tolerance=1e-8;o.maximum_discrete_l2_error_K=1e-40;
 r=physics::solve_certified_planar_heat_3d(p,o);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::NoQualifiedThermalField&&r.attempts.size()==2&&r.qualified_temperature_rise_K.empty());
 TOXAL_REQUIRE(r.attempts.back().status==physics::PlanarHeatAttemptStatus::DiscreteBoundTooLarge);
}
TOXAL_TEST(certified_planar_heat_zero_irradiance_and_invalid_anchors){
 auto p=coupon();p.irradiance_W_m2=0;auto r=physics::solve_certified_planar_heat_3d(p);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::Qualified);
 TOXAL_REQUIRE(std::all_of(r.qualified_temperature_rise_K.begin(),r.qualified_temperature_rise_K.end(),[](double x){return x==0;}));
 p.fixed_nodes.push_back(p.fixed_nodes.front());bool rejected=false;
 try{(void)physics::solve_certified_planar_heat_3d(p);}catch(const std::invalid_argument&){rejected=true;}
 TOXAL_REQUIRE(rejected);
}

TOXAL_TEST(certified_planar_heat_rejects_loose_linear_success_by_independent_heat_ledger){
 auto p=coupon();physics::CertifiedPlanarHeatOptions3D o;
 o.matrix_free.absolute_tolerance=1.;o.allow_assembled_fallback=false;
 const auto r=physics::solve_certified_planar_heat_3d(p,o);
 TOXAL_REQUIRE(r.status==physics::CertifiedPlanarHeatStatus::NoQualifiedThermalField);
 TOXAL_REQUIRE(r.attempts.size()==1&&r.attempts[0].iterations==0);
 TOXAL_REQUIRE(r.attempts[0].status==physics::PlanarHeatAttemptStatus::HeatBudgetFailed);
 TOXAL_REQUIRE(r.qualified_temperature_rise_K.empty()&&!r.attempts[0].certificate);
}
