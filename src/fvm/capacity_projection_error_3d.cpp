#include "toxal/fvm/capacity_projection_error_3d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::fvm {
namespace {
using LD=long double;
struct Piece{std::size_t source;LD width;};
struct AxisPieces {std::vector<std::size_t> offsets{0};std::vector<Piece> pieces;};
std::size_t cells(const CartesianCellFaces3D& f) {
    std::size_t n=1;
    for(const auto& a:f){
        if(a.size()<2)throw std::invalid_argument("projection axis size");
        for(std::size_t i=0;i<a.size();++i)
            if(!std::isfinite(a[i])||(i&&!(a[i]>a[i-1])))throw std::invalid_argument("projection axis geometry");
        if(n>std::numeric_limits<std::size_t>::max()/(a.size()-1))throw std::invalid_argument("projection cells overflow");
        n*=a.size()-1;
    }
    return n;
}
AxisPieces pieces(const std::vector<double>& s,const std::vector<double>& d){
    AxisPieces result;std::size_t j=0;
    for(std::size_t i=0;i+1<d.size();++i){
        while(j+1<s.size()&&s[j]<d[i+1]){
            const LD a=std::max(s[j],d[i]),b=std::min(s[j+1],d[i+1]);
            if(b>a)result.pieces.push_back({j,b-a});
            if(s[j+1]>d[i+1])break;
            ++j;
        }
        result.offsets.push_back(result.pieces.size());
    }
    return result;
}
bool positive(LD x){return x>0&&std::isfinite(x);}
bool finite(LD x){return std::isfinite(x);}
bool product(LD a,LD b,LD& out){
    out=a*b;
    return finite(out)&&(!(a!=0&&b!=0)||out!=0);
}
bool square_term(LD weight,LD d,LD& out){
    LD q;
    return finite(d)&&product(weight,d,q)&&product(q,d,out)&&out>=0;
}
// Compensated sum retains rounded small terms lost by direct accumulation.
struct Compensated {
    LD sum{},correction{};
    bool add(LD x){
        if(!finite(x))return false;
        const LD n=sum+x;
        if(!finite(n))return false;
        const LD e=std::abs(sum)>=std::abs(x)?(sum-n)+x:(x-n)+sum;
        correction+=e;sum=n;
        return finite(correction);
    }
    LD value()const{return sum+correction;}
};
}
CapacityProjectionError3D audit_capacity_projection_3d(
    const CartesianCellFaces3D& sf,const CartesianCellFaces3D& df,
    std::span<const double> c,std::span<const double> u,std::span<const double> trial,
    const CapacityWeightedTransferOptions& o){
    const auto ns=cells(sf),nd=cells(df);
    if(c.size()!=ns||u.size()!=ns||trial.size()!=nd)throw std::invalid_argument("projection field size");
    for(std::size_t a=0;a<3;++a)
        if(sf[a].front()!=df[a].front()||sf[a].back()!=df[a].back())throw std::invalid_argument("projection domain mismatch");
    for(std::size_t i=0;i<ns;++i)
        if(!positive(c[i])||!finite(u[i]))throw std::invalid_argument("projection source fields");
    for(double v:trial)if(!finite(v))throw std::invalid_argument("projection trial field");
    CapacityProjectionError3D r;
    if(ns>o.maximum_cells||nd>o.maximum_cells){r.status=CapacityTransferStatus::WorkBudget;return r;}
    const auto x=pieces(sf[0],df[0]),y=pieces(sf[1],df[1]),z=pieces(sf[2],df[2]);
    const auto nx=x.pieces.size(),ny=y.pieces.size(),nz=z.pieces.size();
    if(!nx||!ny||!nz||nx>o.maximum_overlap_terms||ny>o.maximum_overlap_terms/nx||nz>o.maximum_overlap_terms/(nx*ny)){
        r.status=CapacityTransferStatus::WorkBudget;return r;}
    r.overlap_terms=nx*ny*nz;
    const auto snx=sf[0].size()-1,sny=sf[1].size()-1;
    std::vector<ProjectionCellError> records;records.reserve(nd);
    Compensated gp,gm,gd;std::size_t q=0;
    for(std::size_t k=0;k+1<z.offsets.size();++k)
      for(std::size_t j=0;j+1<y.offsets.size();++j)
        for(std::size_t i=0;i+1<x.offsets.size();++i,++q){
            // Two-pass weighted centered calculation. Avoid subtracting
            // large squared field moments to estimate a tiny variance.
            Compensated mass,delta,direct_moment;LD anchor=0;bool first=true,negative=false,positive_field=false,direct_ok=true;
            auto visit=[&](auto&& f){
                for(auto a=z.offsets[k];a<z.offsets[k+1];++a)
                  for(auto b=y.offsets[j];b<y.offsets[j+1];++b)
                    for(auto g=x.offsets[i];g<x.offsets[i+1];++g){
                        const auto index=x.pieces[g].source+snx*(y.pieces[b].source+sny*z.pieces[a].source);
                        LD v,w,p;
                        if(!product(x.pieces[g].width,y.pieces[b].width,p)||
                           !product(p,z.pieces[a].width,v)||!product(v,c[index],w)||!positive(w))return false;
                        if(!f(w,LD(u[index])))return false;
                    }
                return true;
            };
            if(!visit([&](LD w,LD a){
                if(first){anchor=a;first=false;}
                negative=negative||a<0;positive_field=positive_field||a>0;
                LD d,raw;
                if(direct_ok)direct_ok=product(w,a,raw)&&direct_moment.add(raw);
                return product(w,a-anchor,d)&&mass.add(w)&&delta.add(d);
            }))return r;
            const LD m=mass.value();
            if(negative&&positive_field&&!direct_ok)return r;
            // Centering avoids loss of small variation on a large common
            // offset; mixed signs use the compensated direct first moment
            // to avoid cancellation when adding back a large anchor.
            const LD mean=(negative&&positive_field)?direct_moment.value()/m:anchor+delta.value()/m;
            if(first||!positive(m)||!finite(mean)||std::abs(mean)>std::numeric_limits<double>::max())return r;
            const double mu=static_cast<double>(mean);
            // Returned mean is binary64; the audit measures discrepancies of
            // this very mean, including numerical error in its representation.
            Compensated proj,direct;
            if(!visit([&](LD w,LD a){LD vp,vd;return square_term(w,a-LD(mu),vp)&&square_term(w,a-LD(trial[q]),vd)&&proj.add(vp)&&direct.add(vd);}))return r;
            LD mismatch;
            if(!square_term(m,LD(mu)-LD(trial[q]),mismatch))return r;
            const LD vp=proj.value(),vd=direct.value();
            if(!finite(vp)||!finite(vd)||vp<0||vd<0||
               !gp.add(vp)||!gm.add(mismatch)||!gd.add(vd))return r;
            records.push_back({mu,vp,mismatch,vd});
        }
    const LD p=gp.value(),m=gm.value(),d=gd.value(),part=p+m;
    if(!finite(part)||!finite(d)||p<0||m<0||d<0)return r;
    const LD scale=std::max(part,d);
    const LD defect=scale==0?0:std::abs(d-part)/scale;
    if(!finite(defect))return r;
    r.status=CapacityTransferStatus::Available;r.cells=std::move(records);
    r.projection_loss=p;r.trial_mismatch=m;r.direct_discrepancy=d;r.relative_identity_defect=defect;
    return r;
}
}
