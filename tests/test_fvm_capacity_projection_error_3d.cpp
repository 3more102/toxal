#include "test_framework.hpp"
#include "toxal/fvm/capacity_projection_error_3d.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::fvm;
namespace { CartesianCellFaces3D grid(std::vector<double> x){return {std::move(x),{0,1},{0,1}};} }
TOXAL_TEST(capacity_projection_exact_two_cell_identity){
 const auto s=grid({0,.5,1}),d=grid({0,1});
 const auto r=audit_capacity_projection_3d(s,d,std::array<double,2>{1,9},std::array<double,2>{100,300},std::array<double,1>{200});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available&&r.cells[0].projected_field==280);
 TOXAL_REQUIRE(r.projection_loss==18000&&r.trial_mismatch==32000&&r.direct_discrepancy==50000);
 TOXAL_REQUIRE(r.relative_identity_defect==0);
 const auto a=transfer_capacity_weighted_temperature_3d(s,d,std::array<double,2>{1,9},std::array<double,2>{100,300});
 TOXAL_REQUIRE(a.temperature[0]==r.cells[0].projected_field);
}
TOXAL_TEST(capacity_projection_large_common_offset_tiny_variance){
 const auto s=grid({0,.5,1}),d=grid({0,1});
 const double offset=0x1p40;
 auto r=audit_capacity_projection_3d(s,d,std::array<double,2>{1,1},
     std::array<double,2>{offset-1,offset+1},std::array<double,1>{offset});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(r.cells[0].projected_field==offset&&r.projection_loss==1&&r.trial_mismatch==0&&r.direct_discrepancy==1);
 // Naive second-moment subtraction erases the true variance at binary64.
 const double naive=((offset-1)*(offset-1)+(offset+1)*(offset+1))/2-offset*offset;
 TOXAL_REQUIRE(naive==0);
}
TOXAL_TEST(capacity_projection_signed_cancellation_and_identity){
 const auto s=grid({0,1,2,3}),d=grid({0,3});
 auto r=audit_capacity_projection_3d(s,d,std::array<double,3>{1,1,1},
     std::array<double,3>{1e20,-1e20,1},std::array<double,1>{0});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available);
 TOXAL_REQUIRE(std::abs(r.cells[0].projected_field-1./3)<1e-15);
 TOXAL_REQUIRE(r.relative_identity_defect<1e-15L);
}
TOXAL_TEST(capacity_projection_identity_and_budget){
 const auto s=grid({0,.125,.5,1});
 const std::array<double,3> c{1,2,3},u{-1,0,5};
 auto r=audit_capacity_projection_3d(s,s,c,u,u);
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available&&r.projection_loss==0&&r.trial_mismatch==0&&r.direct_discrepancy==0);
 r=audit_capacity_projection_3d(s,grid({0,1}),c,u,std::array<double,1>{1},{10,2});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::WorkBudget&&r.cells.empty());
 bool bad=false;try{(void)audit_capacity_projection_3d(s,s,std::array<double,3>{1,-1,2},u,u);}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
 bad=false;try{(void)audit_capacity_projection_3d(s,s,c,u,std::array<double,3>{1,std::numeric_limits<double>::infinity(),2});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
}
TOXAL_TEST(capacity_projection_nonnested_triple_axes){
 const CartesianCellFaces3D s{{{0,.25,1},{0,.5,1},{0,.75,1}}},d{{{0,.5,1},{0,.25,1},{0,.5,1}}};
 const std::vector<double> c(8,2),u{0,1,2,3,4,5,6,7},v(8,3);
 auto r=audit_capacity_projection_3d(s,d,c,u,v);
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::Available&&r.overlap_terms==27);
 TOXAL_REQUIRE(r.projection_loss>0&&r.trial_mismatch>0&&r.direct_discrepancy>r.projection_loss);
 TOXAL_REQUIRE(r.relative_identity_defect<1e-15L);
}
