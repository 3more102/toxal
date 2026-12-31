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

SemiconductorSheetChargeResult1D solve_semiconductor_drift_diffusion_sheet_charge_1d(
    const SemiconductorDriftDiffusion1DProblem& p,std::span<const SemiconductorFixedSheetCharge1D> sheets,
    const SemiconductorDriftDiffusion1DOptions& options){
    const size_t n=p.net_doping_per_m3.size();
    if(n<3||n>1000001||!positive(p.length_m)||sheets.size()>n-2)
        throw std::invalid_argument("invalid sheet charge grid");
    std::vector<SemiconductorFixedSheetCharge1D> sorted(sheets.begin(),sheets.end());
    std::sort(sorted.begin(),sorted.end(),[](auto a,auto b){return a.node<b.node;});
    const W dx=static_cast<W>(p.length_m)/(n-1);
    std::vector<W> fixed(n,0);
    auto effective=p;
    for(size_t j=0;j<sorted.size();j++){
        const auto a=sorted[j];
        if(!a.node||a.node>=n-1||!std::isfinite(a.charge_C_m2)||!std::isfinite(p.net_doping_per_m3[a.node])||(j&&a.node==sorted[j-1].node))
            throw std::invalid_argument("invalid or duplicate interior sheet charge");
        fixed[a.node]=a.charge_C_m2;
        // One node-centered control-volume source represents the fixed
        // sheet. Only the interior Poisson source changes; endpoint
        // neutral carrier contact constraints remain original.
        effective.net_doping_per_m3[a.node]=narrow(static_cast<W>(p.net_doping_per_m3[a.node])+fixed[a.node]/(q*dx));
    }
    SemiconductorSheetChargeResult1D out;
    out.equilibrium_requested=p.left_bias_V==p.right_bias_V;
    out.transport=solve_semiconductor_drift_diffusion_1d(effective,options);
    auto& t=out.transport;if(!t.converged)return out;
    const W vt=t.thermal_voltage_V,ni=p.intrinsic_density_per_m3,ep=eps0*p.relative_permittivity;
    std::vector<W> bulk(n),prebulk(n+1),presheet(n+1),absbulk(n+1),abssheet(n+1);
    std::vector<W> displacement(n-1);
    for(size_t i=0;i<n;i++){
        const W en=t.electron_density_per_m3[i],hp=t.hole_density_per_m3[i],d=p.net_doping_per_m3[i];
        const W weight=(i==0||i+1==n)?.5L:1.L;
        bulk[i]=q*dx*weight*(d+hp-en);
        prebulk[i+1]=prebulk[i]+bulk[i];presheet[i+1]=presheet[i]+fixed[i];
        absbulk[i+1]=absbulk[i]+std::abs(bulk[i]);abssheet[i+1]=abssheet[i]+std::abs(fixed[i]);
        if(i==0||i+1==n)out.maximum_contact_neutrality_defect=std::max(out.maximum_contact_neutrality_defect,
            narrow(std::abs(d+hp-en)/std::max({ni,std::abs(d),en,hp})));
        if(out.equilibrium_requested)out.maximum_equilibrium_log_mass_action_defect=std::max(
            out.maximum_equilibrium_log_mass_action_defect,narrow(std::abs(std::log(en/ni)+std::log(hp/ni))));
        if(i+1<n)displacement[i]=ep*t.face_electric_field_V_per_m[i];
    }
    const W Ql=t.left_terminal_charge_C_m2,Qr=t.right_terminal_charge_C_m2;
    const W global=Ql+Qr+prebulk[n]+presheet[n];
    const W scale=std::max(q*ni*p.length_m,std::abs(Ql)+std::abs(Qr)+absbulk[n]+abssheet[n]);
    out.total_bulk_charge_C_m2=narrow(prebulk[n]);out.total_sheet_charge_C_m2=narrow(presheet[n]);
    out.total_neutrality_defect_C_m2=narrow(global);out.normalized_neutrality_defect=narrow(std::abs(global)/scale);
    W worst=std::max({static_cast<W>(out.normalized_neutrality_defect),
                     static_cast<W>(out.maximum_contact_neutrality_defect),
                     static_cast<W>(out.maximum_equilibrium_log_mass_action_defect)});
    std::vector<W> suffix_bulk(n+1),suffix_sheet(n+1),suffix_absbulk(n+1),suffix_abssheet(n+1);
    for(size_t i=n;i-->0;){
        // Independent backward sums avoid subtraction of large prefixes.
        suffix_bulk[i]=suffix_bulk[i+1]+bulk[i];suffix_sheet[i]=suffix_sheet[i+1]+fixed[i];
        suffix_absbulk[i]=suffix_absbulk[i+1]+std::abs(bulk[i]);suffix_abssheet[i]=suffix_abssheet[i+1]+std::abs(fixed[i]);
    }
    auto opposing_scale=[&](size_t i,bool holes){
        const W delta=(static_cast<W>(t.potential_V[i+1])-t.potential_V[i])/vt;
        const W bp=bernoulli(delta),bm=bernoulli(-delta);
        const auto& density=holes?t.hole_density_per_m3:t.electron_density_per_m3;
        const W mob=holes?p.hole_mobility_m2_Vs:p.electron_mobility_m2_Vs;
        return q*mob*vt/dx*std::max({ni,bp*density[holes?i:i+1],bm*density[holes?i+1:i]});
    };
    for(auto a:sorted){
        const size_t i=a.node;
        const W Dl=displacement[i-1],Dr=displacement[i];
        const W jump=Dr-Dl-bulk[i]-fixed[i];
        const W jump_scale=std::max(q*ni*dx,std::abs(Dl)+std::abs(Dr)+std::abs(bulk[i])+std::abs(fixed[i]));
        const W left=Ql+prebulk[i]+presheet[i]-Dl,right=Qr+suffix_bulk[i+1]+suffix_sheet[i+1]+Dr;
        const W left_scale=std::max(q*ni*dx*i,std::abs(Ql)+std::abs(Dl)+absbulk[i]+abssheet[i]);
        const W right_scale=std::max(q*ni*dx*(n-1-i),std::abs(Qr)+std::abs(Dr)+suffix_absbulk[i+1]+suffix_abssheet[i+1]);
        const W ej=static_cast<W>(t.face_electron_current_A_m2[i])-t.face_electron_current_A_m2[i-1];
        const W hj=static_cast<W>(t.face_hole_current_A_m2[i])-t.face_hole_current_A_m2[i-1];
        const W curr=std::max(std::abs(ej)/std::max(opposing_scale(i,false),opposing_scale(i-1,false)),
                              std::abs(hj)/std::max(opposing_scale(i,true),opposing_scale(i-1,true)));
        const W n_jump=std::abs(jump)/jump_scale,n_reg=std::max(std::abs(left)/left_scale,std::abs(right)/right_scale);
        worst=std::max({worst,n_jump,n_reg,curr});
        out.interfaces.push_back({i,t.coordinates_m[i],narrow(fixed[i]),narrow(bulk[i]),narrow(Dl),narrow(Dr),
            narrow(jump),narrow(n_jump),narrow(prebulk[i]),narrow(presheet[i]),narrow(suffix_bulk[i+1]),narrow(suffix_sheet[i+1]),
            narrow(left),narrow(right),narrow(n_reg),narrow(ej),narrow(hj),narrow(curr)});
    }
    // Output-boundary doubles add rounding to the native extended-precision
    // checks. Relative audit is explicit and never normalized by zero current.
    out.audit_passed=worst<=std::max(32*static_cast<W>(options.relative_tolerance),128*static_cast<W>(std::numeric_limits<double>::epsilon()));
    if(!out.audit_passed){
        t.converged=false;t.stop_reason=SemiconductorTransportStopReason1D::ConservationFailure;
        t.coordinates_m.clear();t.potential_V.clear();t.electron_density_per_m3.clear();t.hole_density_per_m3.clear();
        t.face_electric_field_V_per_m.clear();t.face_electron_current_A_m2.clear();t.face_hole_current_A_m2.clear();
    }
    return out;
}
}
