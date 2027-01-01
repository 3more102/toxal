#include "toxal/physics/anisotropic_laminate_energy_sensitivity.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;
using Vec=std::array<W,3>;
using Mat=std::array<Vec,3>;
Mat unpack(const StaticLaminateTensor& v){
    return {{{v[0],v[3],v[4]},{v[3],v[1],v[5]},{v[4],v[5],v[2]}}};
}
double narrow(W v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("laminate energy sensitivity outside binary64 range");
    const auto d=static_cast<double>(v);
    if(v!=0&&d==0)throw std::overflow_error("nonzero laminate energy sensitivity underflows");
    return d;
}
struct Block {W a,b,c,s00,s01,s11;};
Block make_block(const Mat& k,unsigned n,unsigned t,unsigned u){
    const W a=k[n][n],b=k[t][n],c=k[u][n];
    return {a,b,c,std::fma(-b,b/a,k[t][t]),std::fma(-b,c/a,k[t][u]),
        std::fma(-c,c/a,k[u][u])};
}
}
StaticLaminateEnergySensitivity differentiate_anisotropic_static_laminate_energy(
    std::span<const StaticLaminatePhase> phases,unsigned n,StaticLaminateVector mean){
    // Base solver validates all weights, tensors, geometry and resolved cell state.
    const auto base=homogenize_anisotropic_static_laminate(phases,n,mean);
    const unsigned t=(n+1)%3,u=(n+2)%3;
    const Vec g{mean[0],mean[1],mean[2]};
    W maxw=0;for(const auto& p:phases)maxw=std::max(maxw,static_cast<W>(p.thickness_weight));
    W sum=0;for(const auto& p:phases)sum+=static_cast<W>(p.thickness_weight)/maxw;
    std::vector<Block> z;z.reserve(phases.size());
    std::vector<W> f;f.reserve(phases.size());
    W alpha=0,beta=0,gamma=0;
    for(const auto& p:phases){
        z.push_back(make_block(unpack(p.tensor),n,t,u));
        const W w=(static_cast<W>(p.thickness_weight)/maxw)/sum;
        f.push_back(w);const auto b=z.back();
        alpha+=w/b.a;beta+=w*b.b/b.a;gamma+=w*b.c/b.a;
    }
    const W q=std::fma(beta,g[t],std::fma(gamma,g[u],g[n]))/alpha;
    // Coenergy potential h_j = g_t^T S_j g_t - q^2 / a_j + 2 q (b_j/a_j)^T g_t.
    // Center against a reference phase before averaging; equal phases
    // yield exactly zero insertion derivatives, suppressing cancellation
    // from a large common potential.
    std::vector<W> relative;relative.reserve(z.size());
    W relmean=0;
    const auto v=z.front();
    for(std::size_t j=0;j<z.size();++j){
        const auto b=z[j];
        const W ds00=b.s00-v.s00,ds01=b.s01-v.s01,ds11=b.s11-v.s11;
        // (1/b.a - 1/v.a) = (v.a - b.a)/b.a/v.a, without subtracting reciprocals.
        const W di=(v.a-b.a)/b.a/v.a;
        const W rb=b.b/b.a-v.b/v.a,rc=b.c/b.a-v.c/v.a;
        const W h=std::fma(ds00*g[t],g[t],
            std::fma(2*ds01*g[t],g[u],std::fma(ds11*g[u],g[u],
            std::fma(2*q, std::fma(rb,g[t],rc*g[u]),-q*q*di))));
        if(!std::isfinite(h))throw std::overflow_error("laminate phase potential unresolved");
        relative.push_back(h);relmean=std::fma(f[j],h,relmean);
    }
    StaticLaminateEnergySensitivity out{};out.effective_energy=base.effective_energy;
    out.phases.reserve(z.size());
    for(std::size_t j=0;j<z.size();++j){
        const auto b=z[j];const W w=f[j];
        Vec gj=g;gj[n]=std::fma(-b.b,g[t],std::fma(-b.c,g[u],q))/b.a;
        const W h=relative[j]-relmean;
        StaticLaminateTensor d{};
        if(w!=0){
            d={narrow(w*gj[0]*gj[0]),narrow(w*gj[1]*gj[1]),narrow(w*gj[2]*gj[2]),
                narrow(2*w*gj[0]*gj[1]),narrow(2*w*gj[0]*gj[2]),narrow(2*w*gj[1]*gj[2])};
        }
        out.phases.push_back({d,narrow(h),narrow(w*h)});
    }
    return out;
}
}
