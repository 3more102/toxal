#include "test_framework.hpp"
#include "toxal/fvm/weighted_cell_operator_3d.hpp"
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::fvm;
namespace {CartesianCellFaces3D grid(std::vector<double> x){return {std::move(x),{0,1},{0,1}};}}
TOXAL_TEST(weighted_operator_merge_dual_gradient_distinct){
 const auto op=WeightedCellOperator3D::build(grid({0,.5,1}),grid({0,1}),std::array<double,2>{1,9});
 TOXAL_REQUIRE(op.status()==CapacityTransferStatus::Available&&op.overlap_terms()==2);
 const auto v=op.forward(std::array<double,2>{100,300});
 TOXAL_REQUIRE(v.status==CapacityTransferStatus::Available&&v.field[0]==280);
 const auto t=op.transpose(std::array<double,1>{2});
 TOXAL_REQUIRE(std::abs(t.field[0]-.2)<1e-15&&std::abs(t.field[1]-1.8)<1e-15);
 const auto a=op.weighted_adjoint(std::array<double,1>{2});
 TOXAL_REQUIRE(a.field[0]==2&&a.field[1]==2);
 TOXAL_REQUIRE(op.source_mass()[0]==.5L&&op.source_mass()[1]==4.5L&&op.destination_mass()[0]==5);
}
TOXAL_TEST(weighted_operator_signed_nonnested_duality){
 const CartesianCellFaces3D s{{{0,.25,1},{0,.5,1},{0,.75,1}}},d{{{0,.5,1},{0,.25,1},{0,.5,1}}};
 const std::array<double,8> c{1,2,3,4,5,6,7,8},u{-4,3,5,-1,6,0,9,-7},v{1,-2,3,-4,5,-6,7,-8};
 const auto op=WeightedCellOperator3D::build(s,d,c);
 TOXAL_REQUIRE(op.status()==CapacityTransferStatus::Available&&op.overlap_terms()==27);
 auto p=op.forward(u),pt=op.transpose(v),a=op.weighted_adjoint(v);
 TOXAL_REQUIRE(p.status==CapacityTransferStatus::Available&&pt.status==p.status&&a.status==p.status);
 long double lhs=0,rhs=0,mlhs=0,mrhs=0;
 for(std::size_t i=0;i<u.size();++i){lhs+=static_cast<long double>(p.field[i])*v[i];rhs+=static_cast<long double>(u[i])*pt.field[i];mlhs+=op.destination_mass()[i]*p.field[i]*v[i];mrhs+=op.source_mass()[i]*u[i]*a.field[i];}
 TOXAL_REQUIRE(std::abs(lhs-rhs)<1e-13L&&std::abs(mlhs-mrhs)<1e-13L);
 auto constant=op.forward(std::array<double,8>{1,1,1,1,1,1,1,1});
 auto reverse=op.weighted_adjoint(std::array<double,8>{1,1,1,1,1,1,1,1});
 for(auto x:constant.field)TOXAL_REQUIRE(std::abs(x-1)<1e-15);
 for(auto x:reverse.field)TOXAL_REQUIRE(std::abs(x-1)<1e-15);
}
TOXAL_TEST(weighted_operator_matches_weighted_temperature_remap){
 const auto s=grid({0,.25,.5,1}),d=grid({0,.125,.75,1});
 const std::array<double,3> c{2,6,1},u{300,290,420};
 const auto op=WeightedCellOperator3D::build(s,d,c);
 const auto a=op.forward(u);const auto b=transfer_capacity_weighted_temperature_3d(s,d,c,u);
 TOXAL_REQUIRE(a.status==b.status&&a.field.size()==b.temperature.size());
 for(std::size_t i=0;i<a.field.size();++i)TOXAL_REQUIRE(std::abs(a.field[i]-b.temperature[i])<1e-12);
}
TOXAL_TEST(weighted_operator_invalid_budget_range_atomic){
 const auto s=grid({0,1}),d=grid({0,.5,1});
 auto op=WeightedCellOperator3D::build(s,d,std::array<double,1>{1},{100,1});
 TOXAL_REQUIRE(op.status()==CapacityTransferStatus::WorkBudget&&op.overlap_terms()==0);
 TOXAL_REQUIRE(op.forward(std::array<double,1>{1}).field.empty());
 op=WeightedCellOperator3D::build(s,d,std::array<double,1>{1});
 const auto r=op.transpose(std::array<double,2>{std::numeric_limits<double>::max(),std::numeric_limits<double>::max()});
 TOXAL_REQUIRE(r.status==CapacityTransferStatus::ArithmeticRange&&r.field.empty());
 bool bad=false;try{(void)op.forward(std::array<double,1>{std::numeric_limits<double>::quiet_NaN()});}catch(const std::invalid_argument&){bad=true;}
 TOXAL_REQUIRE(bad);
 bad=false;try{(void)WeightedCellOperator3D::build(s,d,std::array<double,1>{0});}catch(const std::invalid_argument&){bad=true;}TOXAL_REQUIRE(bad);
}
TOXAL_TEST(weighted_operator_transpose_finite_difference_linear_functional){
 const auto s=grid({0,.25,1}),d=grid({0,.5,1});
 const auto op=WeightedCellOperator3D::build(s,d,std::array<double,2>{1,2});
 const std::array<double,2> g{3,-2},du{.125,-.25};
 const auto b=op.forward(std::array<double,2>{10,20}),p=op.forward(std::array<double,2>{10+du[0],20+du[1]});
 const auto t=op.transpose(g);
 double numerical=0,analytic=0;
 for(std::size_t i=0;i<2;++i){numerical+=(p.field[i]-b.field[i])*g[i];analytic+=du[i]*t.field[i];}
 TOXAL_REQUIRE(std::abs(numerical-analytic)<1e-13);
}
