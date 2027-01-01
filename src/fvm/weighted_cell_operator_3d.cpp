#include "toxal/fvm/weighted_cell_operator_3d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::fvm {
namespace {
using LD=long double;
struct Piece {std::size_t source;LD width;};
using Axis=std::vector<std::vector<Piece>>;
std::size_t count(const CartesianCellFaces3D& f){
    std::size_t n=1;
    for(const auto& a:f){
        if(a.size()<2)throw std::invalid_argument("weighted operator empty axis");
        for(std::size_t j=0;j<a.size();++j)
            if(!std::isfinite(a[j])||(j&&!(a[j]>a[j-1])))throw std::invalid_argument("weighted operator invalid axis");
        if(n>std::numeric_limits<std::size_t>::max()/(a.size()-1))throw std::invalid_argument("weighted operator cell count overflow");
        n*=a.size()-1;
    }
    return n;
}
Axis intersections(const std::vector<double>& s,const std::vector<double>& d){
    Axis result(d.size()-1);std::size_t j=0;
    for(std::size_t i=0;i+1<d.size();++i){
        while(j+1<s.size()&&s[j]<d[i+1]){
            const LD w=LD(std::min(s[j+1],d[i+1]))-LD(std::max(s[j],d[i]));
            if(w>0)result[i].push_back({j,w});
            if(s[j+1]>d[i+1])break;
            ++j;
        }
    }
    return result;
}
bool positive(LD x){return std::isfinite(x)&&x>0;}
bool product(LD x,LD y,LD& z){z=x*y;return std::isfinite(z)&&(x==0||y==0||z!=0);}
bool triple_mass(LD x,LD y,LD z,LD c,LD& w){
    LD a,b;return product(x,y,a)&&product(a,z,b)&&product(b,c,w)&&positive(w);
}
struct Sum{
    LD s{},e{};
    bool add(LD x){
        const LD n=s+x;if(!std::isfinite(n))return false;
        e+=std::abs(s)>=std::abs(x)?(s-n)+x:(x-n)+s;s=n;
        return std::isfinite(e);
    }
    LD value()const{return s+e;}
};
bool append(std::vector<double>& v,LD x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())return false;
    const double d=static_cast<double>(x);
    if(x!=0&&d==0)return false;
    v.push_back(d);return true;
}
void validate(std::span<const double> u,std::size_t size){
    if(u.size()!=size)throw std::invalid_argument("weighted operator field size");
    for(double x:u)if(!std::isfinite(x))throw std::invalid_argument("weighted operator nonfinite field");
}
}
WeightedCellOperator3D WeightedCellOperator3D::build(
    const CartesianCellFaces3D& sf,const CartesianCellFaces3D& df,
    std::span<const double> c,const CapacityWeightedTransferOptions& o){
    const auto ns=count(sf),nd=count(df);
    if(c.size()!=ns)throw std::invalid_argument("weighted operator capacity size");
    for(double x:c)if(!positive(x))throw std::invalid_argument("weighted operator nonpositive capacity");
    for(std::size_t a=0;a<3;++a)
        if(sf[a].front()!=df[a].front()||sf[a].back()!=df[a].back())throw std::invalid_argument("weighted operator domain mismatch");
    WeightedCellOperator3D failure;
    if(ns>o.maximum_cells||nd>o.maximum_cells){failure.status_=CapacityTransferStatus::WorkBudget;return failure;}
    const auto x=intersections(sf[0],df[0]),y=intersections(sf[1],df[1]),z=intersections(sf[2],df[2]);
    auto entries=[](const Axis& a){std::size_t n=0;for(const auto& q:a){
        if(q.size()>std::numeric_limits<std::size_t>::max()-n)return std::numeric_limits<std::size_t>::max();
        n+=q.size();}return n;};
    const auto nx=entries(x),ny=entries(y),nz=entries(z);
    if(!nx||!ny||!nz||nx>o.maximum_overlap_terms||ny>o.maximum_overlap_terms/nx||nz>o.maximum_overlap_terms/(nx*ny)){
        failure.status_=CapacityTransferStatus::WorkBudget;return failure;}
    WeightedCellOperator3D op;op.offsets_.reserve(nd+1);op.offsets_.push_back(0);
    op.indices_.reserve(nx*ny*nz);op.mass_.reserve(nx*ny*nz);
    op.source_mass_.reserve(ns);op.destination_mass_.reserve(nd);
    auto width=[](const auto& a,std::size_t j){return LD(a[j+1])-LD(a[j]);};
    std::size_t p=0;
    for(std::size_t k=0;k+1<sf[2].size();++k)for(std::size_t j=0;j+1<sf[1].size();++j)for(std::size_t i=0;i+1<sf[0].size();++i,++p){
        LD w;if(!triple_mass(width(sf[0],i),width(sf[1],j),width(sf[2],k),c[p],w))return failure;
        op.source_mass_.push_back(w);
    }
    const auto snx=sf[0].size()-1,sny=sf[1].size()-1;
    std::vector<Sum> column(ns);
    for(const auto& dz:z)for(const auto& dy:y)for(const auto& dx:x){
        Sum row;
        for(const auto& az:dz)for(const auto& ay:dy)for(const auto& ax:dx){
            const auto i=ax.source+snx*(ay.source+sny*az.source);
            LD w;if(!triple_mass(ax.width,ay.width,az.width,c[i],w)||!row.add(w)||!column[i].add(w))return failure;
            op.indices_.push_back(i);op.mass_.push_back(w);
        }
        if(!positive(row.value()))return failure;
        op.destination_mass_.push_back(row.value());op.offsets_.push_back(op.indices_.size());
    }
    for(std::size_t i=0;i<ns;++i){
        const LD v=column[i].value(),m=op.source_mass_[i];
        if(!positive(v))return failure;
        const LD defect=std::abs(v-m)/m;if(!std::isfinite(defect))return failure;
        op.max_column_defect_=std::max(op.max_column_defect_,defect);
    }
    op.status_=CapacityTransferStatus::Available;return op;
}
WeightedCellApplyResult WeightedCellOperator3D::forward(std::span<const double> u)const{
    if(status_!=CapacityTransferStatus::Available)return {status_,{}};
    validate(u,source_mass_.size());std::vector<double> v;v.reserve(destination_mass_.size());
    for(std::size_t d=0;d<destination_mass_.size();++d){
        Sum sum;
        for(auto k=offsets_[d];k<offsets_[d+1];++k){
            const LD fraction=mass_[k]/destination_mass_[d];
            LD t;if(!positive(fraction)||!product(fraction,u[indices_[k]],t)||!sum.add(t))return {};
        }
        if(!append(v,sum.value()))return {};
    }
    return {CapacityTransferStatus::Available,std::move(v)};
}
WeightedCellApplyResult WeightedCellOperator3D::reverse(std::span<const double> v,bool weighted)const{
    if(status_!=CapacityTransferStatus::Available)return {status_,{}};
    validate(v,destination_mass_.size());std::vector<Sum> sum(source_mass_.size());
    for(std::size_t d=0;d<destination_mass_.size();++d)
        for(auto k=offsets_[d];k<offsets_[d+1];++k){
            const auto i=indices_[k];
            const LD fraction=mass_[k]/(weighted?source_mass_[i]:destination_mass_[d]);
            LD t;if(!positive(fraction)||!product(fraction,v[d],t)||!sum[i].add(t))return {};
        }
    std::vector<double> u;u.reserve(source_mass_.size());
    for(const auto& s:sum)if(!append(u,s.value()))return {};
    return {CapacityTransferStatus::Available,std::move(u)};
}
WeightedCellApplyResult WeightedCellOperator3D::transpose(std::span<const double> v)const{return reverse(v,false);}
WeightedCellApplyResult WeightedCellOperator3D::weighted_adjoint(std::span<const double> v)const{return reverse(v,true);}
}
