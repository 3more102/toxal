#include "toxal/physics/semiconductor_drift_diffusion_1d.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace toxal::physics {
namespace {
using W=long double;
constexpr W q=1.602176634e-19L,k=1.380649e-23L,eps0=8.8541878128e-12L;
constexpr W limit=80;
bool positive(double x){return std::isfinite(x)&&x>0;}
double narrow(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("transport output exceeds numerical range");
    return static_cast<double>(x);
}
bool allowed(W x){return std::isfinite(x)&&std::abs(x)<=limit;}
W bernoulli(W x){
    if(std::abs(x)<1e-6L)return 1-x/2+x*x/12-x*x*x*x/720;
    return x/std::expm1(x);
}
struct Transport {
    std::vector<W> a,b,n,p,gn,gp;
    W jn{},jp{};
};
bool densities(const std::vector<W>& u,Transport& t){
    for(size_t i=0;i<u.size();i++){
        const W ln=std::log(t.a[i])+u[i],lp=std::log(t.b[i])-u[i];
        if(!allowed(u[i])||!allowed(ln)||!allowed(lp))return false;
        t.n[i]=std::exp(ln);t.p[i]=std::exp(lp);
    }
    return true;
}
bool transport(const std::vector<W>& u,W vl,W vr,Transport& t){
    const size_t n=u.size();t.a.resize(n);t.b.resize(n);t.n.resize(n);t.p.resize(n);
    t.gn.resize(n-1);t.gp.resize(n-1);
    std::vector<W> rn(n,0),rp(n,0);
    for(size_t i=0;i+1<n;i++){
        if(!allowed(u[i])||!allowed(u[i+1]))return false;
        const W delta=u[i+1]-u[i],B=bernoulli(delta);
        t.gn[i]=B*std::exp(u[i+1]);t.gp[i]=B*std::exp(-u[i]);
        if(!(t.gn[i]>0)||!(t.gp[i]>0)||!std::isfinite(t.gn[i])||!std::isfinite(t.gp[i]))return false;
        rn[i+1]=rn[i]+1/t.gn[i];rp[i+1]=rp[i]+1/t.gp[i];
    }
    const W al=std::exp(-vl),ar=std::exp(-vr),bl=std::exp(vl),br=std::exp(vr);
    t.jn=al*std::expm1(-(vr-vl))/rn.back();
    t.jp=-bl*std::expm1(vr-vl)/rp.back();
    // Compute two cumulative resistances from opposite ends, not 1-f
    // near a contact. This preserves positive interpolation weights when
    // a tiny resistance tail would disappear from the forward sum.
    W sn=0,sp=0;
    for(size_t i=n;i-->0;){
        if(i+1<n){sn+=1/t.gn[i];sp+=1/t.gp[i];}
        t.a[i]=(al*sn+ar*rn[i])/rn.back();
        t.b[i]=(bl*sp+br*rp[i])/rp.back();
    }
    t.a.front()=al;t.a.back()=ar;t.b.front()=bl;t.b.back()=br;
    if(vl==vr){std::fill(t.a.begin(),t.a.end(),al);std::fill(t.b.begin(),t.b.end(),bl);t.jn=t.jp=0;}
    return densities(u,t);
}
W residual(const std::vector<W>& u,const Transport& t,const std::vector<W>& doping,W alpha,std::vector<W>& r){
    W mx=0;
    for(size_t i=1;i+1<u.size();i++){
        const W lap=alpha*((u[i]-u[i-1])+(u[i]-u[i+1]));
        r[i-1]=lap+t.n[i]-t.p[i]-doping[i];
        const W scale=std::max({1.L,std::abs(lap),t.n[i],t.p[i],std::abs(doping[i])});
        mx=std::max(mx,std::abs(r[i-1])/scale);
    }
    return mx;
}
bool poisson(std::vector<W>& u,Transport t,const std::vector<W>& d,W alpha,
             const SemiconductorDriftDiffusion1DOptions& o,SemiconductorDriftDiffusion1DResult& out){
    const size_t n=u.size()-2;
    std::vector<W> r(n),trialr(n),c(n),z(n),trial=u;
    if(!densities(u,t))return false;
    W norm=residual(u,t,d,alpha,r);
    for(size_t it=0;it<o.max_poisson_iterations;it++){
        if(norm<=o.relative_tolerance/10)return true;
        for(size_t i=0;i<n;i++){
            const W diagonal=2*alpha+t.n[i+1]+t.p[i+1];
            const W pivot=i?diagonal+alpha*c[i-1]:diagonal;
            if(!(pivot>0)||!std::isfinite(pivot))return false;
            c[i]=i+1<n?-alpha/pivot:0;
            z[i]=(-r[i]+(i?alpha*z[i-1]:0))/pivot;
        }
        for(size_t j=n-1;j>0;j--)z[j-1]-=c[j-1]*z[j];
        W step=1;bool accepted=false;Transport cand=t;
        for(size_t bt=0;bt<=o.max_backtracks;bt++){
            for(size_t i=0;i<n;i++)trial[i+1]=u[i+1]+step*z[i];
            if(densities(trial,cand)){
                const W v=residual(trial,cand,d,alpha,trialr);
                if(v<=o.relative_tolerance/10||v<norm*(1-1e-4L*step)){
                    u.swap(trial);r.swap(trialr);t=std::move(cand);norm=v;accepted=true;++out.poisson_iterations;break;
                }
            }
            step*=.5L;++out.line_search_backtracks;
        }
        if(!accepted)return false;
    }
    return norm<=o.relative_tolerance/10;
}
}
SemiconductorDriftDiffusion1DResult solve_semiconductor_drift_diffusion_1d(
    const SemiconductorDriftDiffusion1DProblem& p,const SemiconductorDriftDiffusion1DOptions& o){
    if(!positive(p.length_m)||!positive(p.relative_permittivity)||!positive(p.temperature_K)||
       !positive(p.intrinsic_density_per_m3)||!positive(p.electron_mobility_m2_Vs)||!positive(p.hole_mobility_m2_Vs)||
       !std::isfinite(p.left_bias_V)||!std::isfinite(p.right_bias_V)||
       p.net_doping_per_m3.size()<3||p.net_doping_per_m3.size()>1000001||
       !o.max_gummel_iterations||o.max_gummel_iterations>10000||!o.max_poisson_iterations||o.max_poisson_iterations>10000||
       !o.max_backtracks||o.max_backtracks>1024||!positive(o.relative_tolerance)||o.relative_tolerance>=.1)
        throw std::invalid_argument("invalid steady semiconductor transport problem/options");
    const W vt=k*p.temperature_K/q,ni=p.intrinsic_density_per_m3,epsilon=eps0*p.relative_permittivity;
    const W vl=p.left_bias_V/vt,vr=p.right_bias_V/vt;
    if(std::abs(vl)>20||std::abs(vr)>20)throw std::invalid_argument("contact bias exceeds supported +/-20 thermal voltage range");
    const size_t n=p.net_doping_per_m3.size();const W dx=static_cast<W>(p.length_m)/(n-1);
    const W alpha=epsilon*vt/(q*ni*dx*dx);
    if(!(alpha>0)||!std::isfinite(alpha))throw std::overflow_error("transport mesh scale exceeds numerical range");
    std::vector<W> doping(n);
    for(size_t i=0;i<n;i++){
        if(!std::isfinite(p.net_doping_per_m3[i]))throw std::invalid_argument("nonfinite transport doping");
        doping[i]=static_cast<W>(p.net_doping_per_m3[i])/ni;
        if(!allowed(std::asinh(doping[i]/2)))throw std::invalid_argument("transport doping exceeds log range");
    }
    SemiconductorDriftDiffusion1DResult out{};out.thermal_voltage_V=narrow(vt);
    SemiconductorPoisson1DProblem eq{p.length_m,p.relative_permittivity,p.temperature_K,p.intrinsic_density_per_m3,p.net_doping_per_m3,{},{}};
    SemiconductorPoisson1DOptions eqopts;eqopts.relative_tolerance=std::min(1e-11,o.relative_tolerance/10);
    auto equilibrium=solve_semiconductor_poisson_1d(eq,eqopts);
    if(!equilibrium.converged){out.stop_reason=SemiconductorTransportStopReason1D::EquilibriumFailure;return out;}
    std::vector<W> u(n),r(n-2),trial(n),trialr(n-2);
    for(size_t i=0;i<n;i++)u[i]=static_cast<W>(equilibrium.potential_V[i])/vt+vl+(vr-vl)*static_cast<W>(i)/(n-1);
    u.front()=std::asinh(doping.front()/2)+vl;u.back()=std::asinh(doping.back()/2)+vr;
    Transport t;
    if(!transport(u,vl,vr,t)){out.stop_reason=SemiconductorTransportStopReason1D::CarrierRange;return out;}
    W norm=residual(u,t,doping,alpha,r);
    for(size_t iter=0;iter<o.max_gummel_iterations&&norm>o.relative_tolerance;iter++){
        auto proposal=u;
        if(!poisson(proposal,t,doping,alpha,o,out)){out.stop_reason=SemiconductorTransportStopReason1D::PoissonFailure;break;}
        W step=1;bool accepted=false;Transport cand;
        for(size_t bt=0;bt<=o.max_backtracks;bt++){
            trial.front()=u.front();trial.back()=u.back();
            for(size_t i=1;i+1<n;i++)trial[i]=u[i]+step*(proposal[i]-u[i]);
            if(transport(trial,vl,vr,cand)){
                const W v=residual(trial,cand,doping,alpha,trialr);
                if(v<=o.relative_tolerance||v<norm*(1-1e-4L*step)){
                    u.swap(trial);r.swap(trialr);t=std::move(cand);norm=v;accepted=true;++out.gummel_iterations;break;
                }
            }
            step*=.5L;++out.line_search_backtracks;
        }
        if(!accepted){out.stop_reason=SemiconductorTransportStopReason1D::LineSearchStagnation;break;}
    }
    out.normalized_poisson_residual=narrow(norm);
    if(norm>o.relative_tolerance)return out;
    // Independent face SG evaluation from converged potential/carriers.
    // Scale conservation defects by both thermal opposing flux terms, not by
    // a tiny cancellation-dominated equilibrium current.
    W maxcurrent=0,charge=0,charge_scale=0,jn_dev=0,jp_dev=0;
    std::vector<W> jn(n-1),jp(n-1),E(n-1),rho(n);
    for(size_t i=0;i<n;i++){
        rho[i]=q*ni*(doping[i]+t.p[i]-t.n[i]);
        W weight=(i==0||i+1==n)?.5L:1.L;
        charge+=dx*weight*rho[i];
        charge_scale+=dx*weight*std::abs(rho[i]);
        if(i+1==n)continue;
        const W delta=u[i+1]-u[i],bp=bernoulli(delta),bm=bernoulli(-delta);
        const W a1=bp*t.n[i+1],a2=bm*t.n[i],b1=bp*t.p[i],b2=bm*t.p[i+1];
        jn[i]=a1-a2;jp[i]=b1-b2;
        jn_dev=std::max(jn_dev,std::abs(jn[i]-t.jn));jp_dev=std::max(jp_dev,std::abs(jp[i]-t.jp));
        maxcurrent=std::max({maxcurrent,std::abs(jn[i]-t.jn)/std::max({1.L,std::abs(a1),std::abs(a2)}),
            std::abs(jp[i]-t.jp)/std::max({1.L,std::abs(b1),std::abs(b2)})});
        E[i]=-vt*delta/dx;
    }
    const W Ql=epsilon*E.front()-dx*rho.front()/2,Qr=-epsilon*E.back()-dx*rho.back()/2;
    const W defect=Ql+Qr+charge;
    // Intrinsic charge scale keeps exact neutral controls well-conditioned.
    const W scale=std::max(q*ni*p.length_m,charge_scale+std::abs(Ql)+std::abs(Qr));
    out.normalized_current_balance_error=narrow(maxcurrent);
    out.normalized_charge_balance_error=narrow(std::abs(defect)/scale);
    if(maxcurrent>10*o.relative_tolerance||out.normalized_charge_balance_error>10*o.relative_tolerance){
        out.stop_reason=SemiconductorTransportStopReason1D::ConservationFailure;return out;
    }
    const W fn=q*ni*p.electron_mobility_m2_Vs*vt/dx,fp=q*ni*p.hole_mobility_m2_Vs*vt/dx;
    out.electron_current_A_m2=narrow(fn*t.jn);out.hole_current_A_m2=narrow(fp*t.jp);
    out.total_current_A_m2=narrow(fn*t.jn+fp*t.jp);
    out.maximum_electron_current_deviation_A_m2=narrow(fn*jn_dev);
    out.maximum_hole_current_deviation_A_m2=narrow(fp*jp_dev);
    out.left_terminal_charge_C_m2=narrow(Ql);out.right_terminal_charge_C_m2=narrow(Qr);
    out.charge_balance_defect_C_m2=narrow(defect);
    for(size_t i=0;i<n;i++){
        out.coordinates_m.push_back(i+1==n?p.length_m:narrow(dx*i));out.potential_V.push_back(narrow(vt*u[i]));
        double en=narrow(ni*t.n[i]),hp=narrow(ni*t.p[i]);
        if(!positive(en)||!positive(hp))throw std::overflow_error("transport carrier underflow");
        out.electron_density_per_m3.push_back(en);out.hole_density_per_m3.push_back(hp);
        if(i+1<n){out.face_electric_field_V_per_m.push_back(narrow(E[i]));out.face_electron_current_A_m2.push_back(narrow(fn*jn[i]));out.face_hole_current_A_m2.push_back(narrow(fp*jp[i]));}
    }
    out.converged=true;out.stop_reason=SemiconductorTransportStopReason1D::TargetSatisfied;
    return out;
}
}
