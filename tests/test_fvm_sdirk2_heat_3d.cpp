#include "test_framework.hpp"
#include "toxal/fvm/transient_heat_3d.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
using namespace toxal::fvm;
namespace{
TransientHeat3DProblem fixture(std::size_t n=2){TransientHeat3DProblem p;p.spatial.nx=n;p.spatial.ny=p.spatial.nz=1;p.spatial.width_m=p.spatial.height_m=p.spatial.depth_m=1;p.spatial.conductivity_W_m_K.assign(n,1);p.volumetric_capacity_J_m3_K.assign(n,1);p.initial_temperature_K.assign(n,300.);p.dt_s=.1;p.steps=1;return p;}
const toxal::linalg::SolverOptions opt{1000,1e-13,1e-15,toxal::linalg::PreconditionerType::IncompleteCholesky0};
double amp(double z){const auto g=1.-1./std::sqrt(2.);return (1+(1-2*g)*z)/((1-g*z)*(1-g*z));}
}
TOXAL_TEST(fvm_sdirk2_discrete_mode_and_stiff_damping){
 for(double z:{-.01,-.1,-1.,-10.,-100.,-1000.}){auto p=fixture();p.initial_temperature_K={301.,299.};p.dt_s=-z/8.;p.energy_limit_J=1e-9;
  const auto r=solve_transient_heat_sdirk2_3d(p,opt);TOXAL_REQUIRE(r.state==HeatRunState::Complete&&r.accepted.size()==1&&r.factor_builds==1);
  TOXAL_REQUIRE_NEAR(r.temperature_K[0]-300,amp(z),1e-11);TOXAL_REQUIRE_NEAR(r.temperature_K[1]-300,-amp(z),1e-11);TOXAL_REQUIRE_NEAR(r.accepted[0].stored_J,0,1e-12);
  if(z<=-100){p.scheme=HeatTimeScheme::CrankNicolson;auto cn=solve_transient_heat_3d(p,opt);TOXAL_REQUIRE(std::abs(r.temperature_K[0]-300)<.1*std::abs(cn.temperature_K[0]-300));}
 }
}
TOXAL_TEST(fvm_sdirk2_second_order_time_and_shared_factor){
 double prev=0.;for(unsigned n:{8,16,32,64}){auto p=fixture();p.initial_temperature_K={301.,299.};p.steps=n;p.dt_s=.3/n;p.energy_limit_J=1e-10;auto r=solve_transient_heat_sdirk2_3d(p,opt);
  TOXAL_REQUIRE(r.state==HeatRunState::Complete&&r.accepted.size()==n&&r.factor_builds==1);double e=std::abs(r.temperature_K[0]-300-std::exp(-2.4));if(prev>0)TOXAL_REQUIRE(prev/e>3.8&&prev/e<4.3);prev=e;}
}
TOXAL_TEST(fvm_sdirk2_scheduled_energy_and_failure_atomic){
 auto p=fixture(3);p.spatial.conductivity_W_m_K={1.,.5,2.};p.volumetric_capacity_J_m3_K={1.,2.,3.};p.spatial.source_W_m3={2.,4.,6.};p.source_schedule={{0.,1.},{.05,3.},{.17,.5}};
 p.spatial.boundary[0].kind=HeatBoundaryKind::OutwardFlux;p.spatial.boundary[0].value=[](double,double,double){return -2.;};p.face_outward_flux_schedule[0]={{0.,1.},{.04,2.},{.15,.5}};p.steps=2;p.energy_limit_J=1e-9;
 auto r=solve_transient_heat_sdirk2_3d(p,opt);TOXAL_REQUIRE(r.state==HeatRunState::Complete&&r.accepted.size()==2&&r.factor_builds==1);
 TOXAL_REQUIRE_NEAR(r.accepted[0].source_J,.8,1e-13);TOXAL_REQUIRE_NEAR(r.accepted[0].outward_J,-.32,1e-13);
 TOXAL_REQUIRE_NEAR(r.accepted[1].source_J,.9,1e-13);TOXAL_REQUIRE_NEAR(r.accepted[1].outward_J,-.25,1e-13);
 for(auto&row:r.accepted)TOXAL_REQUIRE(row.max_cell_balance_defect_J<1e-10);
 p.energy_limit_J=1e-30;auto fail=solve_transient_heat_sdirk2_3d(p,opt);TOXAL_REQUIRE(fail.state==HeatRunState::EnergyLimit&&fail.accepted.empty()&&fail.rejected_energy.has_value()&&fail.temperature_K==p.initial_temperature_K);
 p.energy_limit_J.reset();auto loose=opt;loose.max_iterations=1;loose.preconditioner=toxal::linalg::PreconditionerType::None;auto linear=solve_transient_heat_sdirk2_3d(p,loose);TOXAL_REQUIRE(linear.state==HeatRunState::LinearNonconvergence&&linear.accepted.empty()&&linear.temperature_K==p.initial_temperature_K);
}
TOXAL_TEST(fvm_sdirk2_uniform_storage_multigrid_and_legacy_scheme_rejected){
 auto p=fixture(7);p.spatial.geometric_multigrid=true;p.spatial.source_W_m3.assign(7,2.);p.steps=3;
 auto mg=opt;mg.preconditioner=toxal::linalg::PreconditionerType::None;auto r=solve_transient_heat_sdirk2_3d(p,mg);TOXAL_REQUIRE(r.state==HeatRunState::Complete&&r.multigrid_hierarchy_builds==1&&r.factor_builds==0);
 for(auto t:r.temperature_K)TOXAL_REQUIRE_NEAR(t,300.6,1e-12);
 p.scheme=HeatTimeScheme::CrankNicolson;bool threw=false;try{(void)solve_transient_heat_sdirk2_3d(p,mg);}catch(const std::invalid_argument&){threw=true;}TOXAL_REQUIRE(threw);
}
