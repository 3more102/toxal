#include "test_framework.hpp"
#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::fvm;
namespace {
CartesianCellFaces3D grid(std::vector<double> x) {return {std::move(x),{0,1},{0,1}};}
}
TOXAL_TEST(capacity_weighted_merge_conserves_energy_not_temperature_average){
 const auto s=grid({0,0.5,1}),d=grid({0,1});
 const std::array<double,2> c{1,9},t{100,300};
 const auto r=transfer_capacity_weighted_temperature_3d(s,d,c,t);
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(r.volumetric_capacity==std::vector<double>{5});
 TOXAL_REQUIRE(r.temperature==std::vector<double>{280});
 TOXAL_REQUIRE(r.relative_capacity_defect==0&&r.relative_energy_defect==0);
 const auto baseline=transfer_cell_averages_3d(s,d,t);
 TOXAL_REQUIRE(baseline[0]==200&&5*baseline[0]!=1400);
}
TOXAL_TEST(capacity_weighted_three_axes_nonnested_and_uniform_temperature){
 CartesianCellFaces3D s{{{0,0.25,1},{0,0.5,1},{-1,0,1}}};
 CartesianCellFaces3D d{{{0,0.5,1},{0,0.25,1},{-1,0.5,1}}};
 std::vector<double> c{1,2,3,4,5,6,7,8},t(8,293);
 const auto r=transfer_capacity_weighted_temperature_3d(s,d,c,t);
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(r.overlap_terms==27);
 TOXAL_REQUIRE(r.temperature==t);
 TOXAL_REQUIRE(r.relative_capacity_defect<1e-15L&&r.relative_energy_defect<1e-15L);
 const auto v=transfer_cell_averages_3d(s,d,c);
 for(std::size_t i=0;i<v.size();++i)TOXAL_REQUIRE(std::abs(r.volumetric_capacity[i]-v[i])<1e-13);
}
TOXAL_TEST(capacity_weighted_identity_and_zero_temperature){
 const auto s=grid({0,0.125,0.5,1});
 const std::array<double,3> c{1,50,0.25},t{0,300,5};
 const auto r=transfer_capacity_weighted_temperature_3d(s,s,c,t);
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(r.volumetric_capacity==std::vector<double>(c.begin(),c.end()));
 TOXAL_REQUIRE(r.temperature==std::vector<double>(t.begin(),t.end()));
 const std::array<double,3> zero{};
 auto z=transfer_capacity_weighted_temperature_3d(s,grid({0,1}),c,zero);
 TOXAL_REQUIRE(z.status==CapacityTransferStatus::Available&&z.temperature[0]==0&&z.relative_energy_defect==0);
}
TOXAL_TEST(capacity_weighted_explicit_budget_and_rejected_inputs){
 const auto s=grid({0,0.5,1}),d=grid({0,0.25,1});
 const std::array<double,2> c{1,2},t{100,300};
 auto r=transfer_capacity_weighted_temperature_3d(s,d,c,t,{10,2});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::WorkBudget&&r.temperature.empty()&&r.volumetric_capacity.empty());
 r=transfer_capacity_weighted_temperature_3d(s,d,c,t,{1,100});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::WorkBudget&&r.temperature.empty());
 bool bad=false;try{(void)transfer_capacity_weighted_temperature_3d(s,d,std::array<double,2>{0,1},t);}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
 bad=false;try{(void)transfer_capacity_weighted_temperature_3d(s,d,c,std::array<double,2>{-1,1});}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
 bad=false;try{(void)transfer_capacity_weighted_temperature_3d(s,grid({0,2}),c,t);}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
}
TOXAL_TEST(capacity_weighted_extreme_products_or_explicit_range){
 const auto s=grid({0,0.5,1}),d=grid({0,1});
 const std::array<double,2> c{1e300,1e300},t{1e100,2e100};
 auto r=transfer_capacity_weighted_temperature_3d(s,d,c,t);
 if(std::numeric_limits<long double>::max_exponent>1024){
  TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
  TOXAL_REQUIRE(std::abs(r.temperature[0]/1.5e100-1)<1e-15);
 }else TOXAL_REQUIRE(r.status==CapacityTransferStatus::ArithmeticRange&&r.temperature.empty());
 // True nonzero remapped temperature below minimum binary64; must not silently publish zero.
 const auto tiny=std::numeric_limits<double>::denorm_min();
 r=transfer_capacity_weighted_temperature_3d(s,d,std::array<double,2>{1,1},std::array<double,2>{tiny,0});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::ArithmeticRange&&r.temperature.empty());
}
