#include "toxal/fem/refined_p1_dual_transfer.hpp"
#include "../linalg/csr_exact_dot.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fem {
namespace {
struct Incidence {
    std::size_t other{}, fine{};
};
} // namespace

std::vector<double> restrict_refined_p1_dual_load(
    const std::size_t coarse_node_count,
    const std::span<const RefinedP1Edge> midpoint_parent_edges,
    const std::span<const double> fine_nodal_load) {
    if(std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Exact P1 dual transfer requires nearest rounding.");
    if(coarse_node_count>fine_nodal_load.size() ||
       fine_nodal_load.size()-coarse_node_count!=midpoint_parent_edges.size())
        throw std::invalid_argument("P1 dual transfer map and load sizes differ.");
    for(double x:fine_nodal_load)if(!std::isfinite(x))
        throw std::invalid_argument("P1 dual transfer loads must be finite.");
    if(coarse_node_count==0)return {};

    // Compact sparse incidence, O(coarse nodes + split edges) storage.
    // Each midpoint has exactly two contributions. Accumulate one coarse
    // row at a time instead of allocating big integers for every node.
    if(coarse_node_count>=std::vector<std::size_t>().max_size() ||
       midpoint_parent_edges.size()>std::vector<Incidence>().max_size()/2U)
        throw std::length_error("P1 dual transfer incidence exceeds capacity.");
    std::vector<std::size_t> offsets(coarse_node_count+1U,0U);
    for(const auto edge:midpoint_parent_edges){
        if(edge[0]>=coarse_node_count || edge[1]>=coarse_node_count)
            throw std::out_of_range("P1 dual transfer edge endpoint outside coarse map.");
        if(edge[0]==edge[1])
            throw std::invalid_argument("P1 dual transfer edge is a loop.");
        ++offsets[edge[0]+1U];++offsets[edge[1]+1U];
    }
    for(std::size_t i=1;i<offsets.size();++i)offsets[i]+=offsets[i-1];
    auto cursor=offsets;
    std::vector<Incidence> entries(offsets.back());
    for(std::size_t k=0;k<midpoint_parent_edges.size();++k){
        const auto edge=midpoint_parent_edges[k];
        const std::size_t fine=coarse_node_count+k;
        entries[cursor[edge[0]]++]={edge[1],fine};
        entries[cursor[edge[1]]++]={edge[0],fine};
    }
    namespace exact=toxal::linalg::detail;
    std::vector<double> output(coarse_node_count);
    for(std::size_t i=0;i<coarse_node_count;++i){
        const auto begin=offsets[i],end=offsets[i+1U];
        auto first=entries.begin()+static_cast<std::ptrdiff_t>(begin);
        auto last=entries.begin()+static_cast<std::ptrdiff_t>(end);
        std::sort(first,last,[](const auto& a,const auto& b){return a.other<b.other;});
        exact::ExactAccumulator positive{},negative{};
        exact::add_exact_product(positive,negative,fine_nodal_load[i],1.0);
        for(std::size_t k=begin;k<end;++k){
            if(k>begin && entries[k].other==entries[k-1U].other)
                throw std::invalid_argument("P1 dual transfer edge is duplicated.");
            // Exact product captures even half of a subnormal load.
            exact::add_exact_product(positive,negative,fine_nodal_load[entries[k].fine],0.5);
        }
        output[i]=exact::round_exact_difference(positive,negative);
        if(!std::isfinite(output[i]))
            throw std::overflow_error("P1 dual transfer coarse load exceeds binary64 range.");
    }
    return output;
}
std::vector<double> restrict_refined_p1_dual_load(
    const RefinedTriangleMesh2D& refined,const std::span<const double> fine_nodal_load){
    if(refined.mesh.nodes.size()!=fine_nodal_load.size())
        throw std::invalid_argument("P1 dual transfer load size differs from refined 2D mesh.");
    return restrict_refined_p1_dual_load(refined.coarse_node_count,refined.midpoint_parent_edges,fine_nodal_load);
}
std::vector<double> restrict_refined_p1_dual_load(
    const RefinedTetrahedralMesh3D& refined,const std::span<const double> fine_nodal_load){
    if(refined.mesh.nodes.size()!=fine_nodal_load.size())
        throw std::invalid_argument("P1 dual transfer load size differs from refined 3D mesh.");
    return restrict_refined_p1_dual_load(refined.coarse_node_count,refined.midpoint_parent_edges,fine_nodal_load);
}
} // namespace toxal::fem
