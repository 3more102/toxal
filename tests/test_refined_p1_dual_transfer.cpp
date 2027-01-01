#include "test_framework.hpp"
#include "toxal/fem/refined_p1_dual_transfer.hpp"
#include <algorithm>
#include <array>
#include <cfenv>
#include <limits>
#include <numeric>
using namespace toxal::fem;
namespace {
template<class F> bool rejects(F f){try{f();}catch(const std::exception&){return true;}return false;}
template<class R> void check_virtual_work(const R& r,const std::vector<double>& fine,const std::vector<double>& coarse,const std::vector<double>& prolonged){
    const auto restricted=restrict_refined_p1_dual_load(r,fine);
    TOXAL_REQUIRE(std::inner_product(prolonged.begin(),prolonged.end(),fine.begin(),0.)==
                  std::inner_product(coarse.begin(),coarse.end(),restricted.begin(),0.));
    TOXAL_REQUIRE(std::accumulate(restricted.begin(),restricted.end(),0.)==
                  std::accumulate(fine.begin(),fine.end(),0.));
}
}
TOXAL_TEST(refined_p1_midpoint_preserves_subnormal_constant){
    const double t=std::numeric_limits<double>::denorm_min();
    const auto rect=make_rectangle_mesh_2d(0,1,0,1,1,1);
    const auto a=refine_triangles_uniformly_2d(rect.mesh,rect.boundary_edges);
    const auto va=prolongate_p1_uniform_2d(a,std::vector<double>(a.coarse_node_count,t));
    TOXAL_REQUIRE(std::ranges::all_of(va,[&](double x){return x==t;}));
    const auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    const auto b=refine_tetrahedra_uniformly_3d(box.mesh,box.boundary_faces);
    const auto vb=prolongate_p1_refined_3d(b,std::vector<double>(b.coarse_node_count,t));
    TOXAL_REQUIRE(std::ranges::all_of(vb,[&](double x){return x==t;}));
    const auto c=refine_tetrahedra_adaptively_3d(box.mesh,std::array<std::size_t,1>{0},box.boundary_faces);
    const auto vc=prolongate_p1_refined_3d(c,std::vector<double>(c.coarse_node_count,t));
    TOXAL_REQUIRE(std::ranges::all_of(vc,[&](double x){return x==t;}));
}
TOXAL_TEST(refined_p1_dual_conservation_and_virtual_work_actual_meshes){
    const auto rect=make_rectangle_mesh_2d(0,1,0,1,2,2);
    const auto a=refine_triangles_uniformly_2d(rect.mesh,rect.boundary_edges);
    std::vector<double> coarse(a.coarse_node_count),fine(a.mesh.nodes.size());
    for(std::size_t i=0;i<coarse.size();++i)coarse[i]=static_cast<double>(i);
    for(std::size_t i=0;i<fine.size();++i)fine[i]=static_cast<double>(i%11)-5;
    check_virtual_work(a,fine,coarse,prolongate_p1_uniform_2d(a,coarse));
    const auto box=make_box_mesh_3d(0,1,0,1,0,1,2,2,2);
    for(const auto& r:{refine_tetrahedra_uniformly_3d(box.mesh,box.boundary_faces),
       refine_tetrahedra_adaptively_3d(box.mesh,std::array<std::size_t,2>{0,26},box.boundary_faces)}){
        coarse.resize(r.coarse_node_count);fine.resize(r.mesh.nodes.size());
        for(std::size_t i=0;i<coarse.size();++i)coarse[i]=static_cast<double>(i);
        for(std::size_t i=0;i<fine.size();++i)fine[i]=static_cast<double>(i%11)-5;
        check_virtual_work(r,fine,coarse,prolongate_p1_refined_3d(r,coarse));
    }
}
TOXAL_TEST(refined_p1_dual_exact_half_subnormal_aggregation){
    const auto t=std::numeric_limits<double>::denorm_min();
    const std::array<RefinedP1Edge,2> edges{{{0,1},{2,0}}};
    const auto r=restrict_refined_p1_dual_load(3,edges,std::array{0.,0.,0.,t,t});
    TOXAL_REQUIRE(r==std::vector<double>({t,0,0}));
}
TOXAL_TEST(refined_p1_dual_exact_cancellation_and_overflow){
    const auto m=std::numeric_limits<double>::max();
    const std::array<RefinedP1Edge,2> edges{{{0,1},{0,2}}};
    const auto r=restrict_refined_p1_dual_load(3,edges,std::array{m,0.,0.,m,-m});
    TOXAL_REQUIRE(r==std::vector<double>({m,std::ldexp(m,-1),-std::ldexp(m,-1)}));
    const auto r2=restrict_refined_p1_dual_load(3,edges,std::array{m,0.,0.,-m,-m});
    TOXAL_REQUIRE(r2[0]==0);
    TOXAL_REQUIRE(rejects([&]{(void)restrict_refined_p1_dual_load(3,edges,std::array{m,0.,0.,m,m});}));
}
TOXAL_TEST(refined_p1_dual_rejects_malformed_maps){
    const std::array<RefinedP1Edge,2> duplicate{{{0,1},{1,0}}},loop{{{0,0},{1,2}}},bad{{{0,3},{1,2}}};
    const std::array<double,5> f{1,2,3,4,5};
    for(const auto& edges:{duplicate,loop,bad})TOXAL_REQUIRE(rejects([&]{(void)restrict_refined_p1_dual_load(3,edges,f);}));
    TOXAL_REQUIRE(rejects([&]{(void)restrict_refined_p1_dual_load(2,duplicate,f);}));
    TOXAL_REQUIRE(rejects([&]{(void)restrict_refined_p1_dual_load(1,{},std::array{std::numeric_limits<double>::infinity()});}));
    TOXAL_REQUIRE(restrict_refined_p1_dual_load(3,{},std::array{1.,-2.,3.})==std::vector<double>({1,-2,3}));
}
TOXAL_TEST(refined_p1_dual_requires_nearest_rounding){
    const auto old=std::fegetround();
    TOXAL_REQUIRE(std::fesetround(FE_UPWARD)==0);
    const bool rejected=rejects([]{(void)restrict_refined_p1_dual_load(1,{},std::array{1.});});
    (void)std::fesetround(old);
    TOXAL_REQUIRE(rejected);
}
