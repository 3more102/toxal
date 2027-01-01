#include "toxal/physics/anisotropic_laminate_static.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;using Vec=std::array<W,3>;using Mat=std::array<Vec,3>;
constexpr W eps=std::numeric_limits<W>::epsilon();
Mat unpack(const StaticLaminateTensor& v){
    for(auto a:v)if(!std::isfinite(a))throw std::invalid_argument("nonfinite laminate tensor");
    return {{{v[0],v[3],v[4]},{v[3],v[1],v[5]},{v[4],v[5],v[2]}}};
}
double narrow(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("static laminate result outside binary64 range");
    const auto y=static_cast<double>(x);
    if(x!=0&&y==0)throw std::overflow_error("static laminate nonzero result underflows");
    return y;
}
Vec mul(const Mat& m,const Vec& v){
    Vec out{};for(unsigned i=0;i<3;++i)for(unsigned j=0;j<3;++j)
        out[i]=std::fma(m[i][j],v[j],out[i]);
    return out;
}
W dot(const Vec& a,const Vec& b){
    W r=0;for(unsigned i=0;i<3;++i)r=std::fma(a[i],b[i],r);return r;
}
W largest(const Vec& a){W out=0;for(auto x:a)out=std::max(out,std::abs(x));return out;}
StaticLaminateVector pack(const Vec& a){return {narrow(a[0]),narrow(a[1]),narrow(a[2])};}
W relative(W a,W b,W scale){return scale>0?std::abs(a-b)/scale:0;}
struct Blocks {W a,b,c,s00,s01,s11;};
// Normal pivot then transverse Schur complement. Detect catastrophic
// cancellation of positive pivots rather than accepting numerically singular
// tensors. A scale-relative threshold is used only for SPD classification.
Blocks blocks(const Mat&m,unsigned n,unsigned t,unsigned u){
    W a=m[n][n],b=m[t][n],c=m[u][n];
    if(!(a>0))throw std::invalid_argument("nonpositive normal tensor pivot");
    W p=b/a,q=c/a;
    W s00=std::fma(-b,p,m[t][t]),s01=std::fma(-b,q,m[t][u]),s11=std::fma(-c,q,m[u][u]);
    if(!(s00>64*eps*std::abs(m[t][t])&&s11>64*eps*std::abs(m[u][u])))
        throw std::invalid_argument("transverse tensor SPD pivot unresolved");
    const W last=std::fma(-s01,s01/s00,s11);
    if(!(last>64*eps*s11))throw std::invalid_argument("transverse tensor SPD determinant unresolved");
    return {a,b,c,s00,s01,s11};
}
}
StaticLaminateResult homogenize_anisotropic_static_laminate(
    std::span<const StaticLaminatePhase> phases,unsigned n,StaticLaminateVector mean){
    if(phases.empty()||n>2)throw std::invalid_argument("invalid static laminate geometry");
    Vec g{};for(unsigned i=0;i<3;++i){if(!std::isfinite(mean[i]))throw std::invalid_argument("nonfinite mean gradient");g[i]=mean[i];}
    const unsigned t=(n+1)%3,u=(n+2)%3;
    W maxweight=0;for(const auto&p:phases){
        if(!(p.thickness_weight>=0)||!std::isfinite(p.thickness_weight))
            throw std::invalid_argument("invalid laminate thickness weight");
        maxweight=std::max(maxweight,static_cast<W>(p.thickness_weight));
    }
    if(maxweight==0)throw std::invalid_argument("zero laminate thickness mass");
    W sumweight=0;for(const auto&p:phases)sumweight+=static_cast<W>(p.thickness_weight)/maxweight;
    W alpha=0,beta=0,gamma=0,s00=0,s01=0,s11=0;
    std::vector<Blocks> parts;parts.reserve(phases.size());
    std::vector<W> fractions;fractions.reserve(phases.size());
    for(const auto&p:phases){
        const auto z=blocks(unpack(p.tensor),n,t,u);
        const W w=(static_cast<W>(p.thickness_weight)/maxweight)/sumweight;
        fractions.push_back(w);parts.push_back(z);
        alpha+=w/z.a;beta+=w*z.b/z.a;gamma+=w*z.c/z.a;
        s00+=w*z.s00;s01+=w*z.s01;s11+=w*z.s11;
    }
    Mat eff{};
    eff[n][n]=1/alpha;
    eff[n][t]=eff[t][n]=beta/alpha;
    eff[n][u]=eff[u][n]=gamma/alpha;
    eff[t][t]=std::fma(beta,beta/alpha,s00);
    eff[t][u]=eff[u][t]=std::fma(beta,gamma/alpha,s01);
    eff[u][u]=std::fma(gamma,gamma/alpha,s11);
    StaticLaminateTensor et{narrow(eff[0][0]),narrow(eff[1][1]),narrow(eff[2][2]),
        narrow(eff[0][1]),narrow(eff[0][2]),narrow(eff[1][2])};
    // Validate actual rounded output remains SPD, not just internal tensor.
    (void)blocks(unpack(et),n,t,u);
    const Vec flux=mul(eff,g);
    const W energy=dot(g,flux);
    if(energy<0)throw std::runtime_error("negative laminate effective energy");
    Vec ga{},fa{};W ea=0,gscale=largest(g),fscale=largest(flux),escale=std::abs(energy);
    StaticLaminateResult out{};out.effective_tensor=et;
    for(std::size_t j=0;j<parts.size();++j){
        const auto z=parts[j];const W w=fractions[j];
        Vec gj=g;gj[n]=std::fma(-z.b,g[t],std::fma(-z.c,g[u],flux[n]))/z.a;
        // Direct local tensor multiplication independently checks the common
        // normal flux solution rather than just restating its block formula.
        const Vec fj=mul(unpack(phases[j].tensor),gj);
        const W e=dot(gj,fj);
        if(e<0)throw std::runtime_error("negative local laminate energy");
        gscale=std::max(gscale,w*largest(gj));fscale=std::max(fscale,w*largest(fj));
        escale=std::max(escale,w*std::abs(e));
        for(unsigned i=0;i<3;++i){ga[i]+=w*gj[i];fa[i]+=w*fj[i];}
        ea+=w*e;
        if(relative(fj[n],flux[n],std::max(largest(fj),largest(flux)))>1e-10L)
            throw std::runtime_error("normal flux conservation unresolved");
        out.phases.push_back({pack(gj),pack(fj),narrow(e)});
    }
    W gr=0,fr=0;
    for(unsigned i=0;i<3;++i){
        gr=std::max(gr,relative(ga[i],g[i],gscale));
        fr=std::max(fr,relative(fa[i],flux[i],fscale));
    }
    const W er=relative(ea,energy,escale);
    if(std::max({gr,fr,er})>1e-10L)throw std::runtime_error("laminate reconstruction unresolved");
    out.effective_flux=pack(flux);out.averaged_phase_gradient=pack(ga);out.averaged_phase_flux=pack(fa);
    out.effective_energy=narrow(energy);out.averaged_phase_energy=narrow(ea);
    out.gradient_relative_residual=narrow(gr);out.flux_relative_residual=narrow(fr);out.energy_relative_residual=narrow(er);
    return out;
}
}
