#include "toxal/fvm/capacity_weighted_cell_transfer_3d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::fvm {
namespace {
using LD=long double;
struct Overlap{std::size_t source;LD width;};
using AxisOverlap=std::vector<std::vector<Overlap>>;
std::size_t count(const CartesianCellFaces3D& f){
    std::size_t n=1;
    for(const auto& a:f){
        if(a.size()<2)throw std::invalid_argument("empty axis");
        for(std::size_t i=0;i<a.size();++i)
            if(!std::isfinite(a[i])||(i&&!(a[i]>a[i-1])))throw std::invalid_argument("invalid faces");
        if(n>std::numeric_limits<std::size_t>::max()/(a.size()-1))throw std::invalid_argument("cell count overflow");
        n*=a.size()-1;
    }
    return n;
}
AxisOverlap overlap(const std::vector<double>& s,const std::vector<double>& d){
    AxisOverlap out(d.size()-1);std::size_t j=0;
    for(std::size_t i=0;i+1<d.size();++i){
        while(j+1<s.size()&&s[j]<d[i+1]){
            const LD w=LD(std::min(s[j+1],d[i+1]))-LD(std::max(s[j],d[i]));
            if(w>0)out[i].push_back({j,w});
            if(s[j+1]>d[i+1])break;
            ++j;
        }
    }
    return out;
}
LD width(const std::vector<double>& a,std::size_t i){return LD(a[i+1])-LD(a[i]);}
bool positive(LD v){return std::isfinite(v)&&v>0;}
bool nonnegative(LD v){return std::isfinite(v)&&v>=0;}
LD relative(LD x,LD y){return y==0?(x==0?0:std::numeric_limits<LD>::infinity()):std::abs(x-y)/y;}
}
CapacityWeightedTransferResult transfer_capacity_weighted_temperature_3d(
    const CartesianCellFaces3D& sf,const CartesianCellFaces3D& df,
    std::span<const double> c,std::span<const double> t,const CapacityWeightedTransferOptions& o){
    const auto ns=count(sf),nd=count(df);
    if(c.size()!=ns||t.size()!=ns)throw std::invalid_argument("source field size");
    for(std::size_t a=0;a<3;++a)
        if(sf[a].front()!=df[a].front()||sf[a].back()!=df[a].back())throw std::invalid_argument("different domain");
    for(std::size_t i=0;i<ns;++i)
        if(!positive(c[i])||!nonnegative(t[i]))throw std::invalid_argument("nonpositive capacity or negative/nonfinite absolute temperature");
    CapacityWeightedTransferResult r;
    if(ns>o.maximum_cells||nd>o.maximum_cells){r.status=CapacityTransferStatus::WorkBudget;return r;}
    const auto x=overlap(sf[0],df[0]),y=overlap(sf[1],df[1]),z=overlap(sf[2],df[2]);
    // Preflight Cartesian overlap cardinality with divide-before-multiply guards.
    auto total=[](const AxisOverlap& a){std::size_t n=0;for(const auto& q:a){
        if(q.size()>std::numeric_limits<std::size_t>::max()-n)return std::numeric_limits<std::size_t>::max();
        n+=q.size();}return n;};
    const auto nx=total(x),ny=total(y),nz=total(z);
    if(!nx||!ny||!nz||nx>o.maximum_overlap_terms||ny>o.maximum_overlap_terms/nx||nz>o.maximum_overlap_terms/(nx*ny)){
        r.status=CapacityTransferStatus::WorkBudget;return r;}
    r.overlap_terms=nx*ny*nz;
    const auto snx=sf[0].size()-1,sny=sf[1].size()-1;
    LD sc=0,se=0,dc=0,de=0,local=0;
    std::size_t q=0;
    for(std::size_t k=0;k+1<sf[2].size();++k)
      for(std::size_t j=0;j+1<sf[1].size();++j)
        for(std::size_t i=0;i+1<sf[0].size();++i,++q){
            const LD v=width(sf[0],i)*width(sf[1],j)*width(sf[2],k);
            const LD mass=v*LD(c[q]),energy=mass*LD(t[q]);
            if(!positive(v)||!positive(mass)||!nonnegative(energy)||(t[q]>0&&energy==0))return r;
            sc+=mass;se+=energy;
            if(!positive(sc)||!nonnegative(se))return r;
        }
    std::vector<double> co;co.reserve(nd);
    std::vector<double> to;to.reserve(nd);
    for(std::size_t k=0;k<z.size();++k)
      for(std::size_t j=0;j<y.size();++j)
        for(std::size_t i=0;i<x.size();++i){
            LD mass=0,energy=0;
            for(const auto& az:z[k])for(const auto& ay:y[j])for(const auto& ax:x[i]){
                const std::size_t index=ax.source+snx*(ay.source+sny*az.source);
                const LD v=ax.width*ay.width*az.width;
                const LD m=v*LD(c[index]),e=m*LD(t[index]);
                if(!positive(v)||!positive(m)||!nonnegative(e)||(t[index]>0&&e==0))return r;
                mass+=m;energy+=e;
            }
            const LD v=width(df[0],i)*width(df[1],j)*width(df[2],k);
            if(!positive(v)||!positive(mass)||!nonnegative(energy))return r;
            const LD cv=mass/v,tv=energy/mass;
            if(!positive(cv)||!nonnegative(tv)||cv>std::numeric_limits<double>::max()||tv>std::numeric_limits<double>::max())return r;
            const double c1=static_cast<double>(cv),t1=static_cast<double>(tv);
            if(!positive(c1)||!nonnegative(t1)||(energy>0&&t1==0))return r;
            const LD represented_mass=v*LD(c1),represented_energy=represented_mass*LD(t1);
            if(!positive(represented_mass)||!nonnegative(represented_energy)||(t1>0&&represented_energy==0))return r;
            dc+=represented_mass;de+=represented_energy;
            if(!positive(dc)||!nonnegative(de))return r;
            local=std::max(local,relative(represented_energy,energy));
            co.push_back(c1);to.push_back(t1);
        }
    r.relative_capacity_defect=relative(dc,sc);
    r.relative_energy_defect=relative(de,se);
    r.maximum_local_relative_energy_defect=local;
    if(!nonnegative(r.relative_capacity_defect)||!nonnegative(r.relative_energy_defect)||!nonnegative(local))return r;
    r.status=CapacityTransferStatus::Available;r.volumetric_capacity=std::move(co);r.temperature=std::move(to);
    return r;
}
}
