#include "toxal/physics/electrothermal_reduced_basis_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::physics {
namespace {
using Vec=std::vector<double>;
double checked(long double x){double y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Reduced electrothermal nonfinite arithmetic.");return y;}
long double dot(const Vec&a,const Vec&b){long double x=0.;for(std::size_t i=0;i<a.size();++i)x+=static_cast<long double>(a[i])*b[i];return x;}
double norm(const Vec& a){return checked(std::sqrt(dot(a,a)));}
void nonnegative(double x){if(!std::isfinite(x)||x<0.)throw std::invalid_argument("Invalid nonnegative electrothermal mode.");}
Vec combine(const std::vector<Vec>& modes,const Vec& w) {
    if(modes.empty())return {};
    Vec r(modes.front().size());for(std::size_t i=0;i<r.size();++i){long double v=0;for(std::size_t j=0;j<modes.size();++j)v+=static_cast<long double>(modes[j][i])*w[j];r[i]=checked(v);}return r;
}
bool in_box(const ElectrothermalReducedParameters3D& p,const ElectrothermalReducedParameters3D& lo,const ElectrothermalReducedParameters3D& hi){
    bool yes=true;
    const auto check=[&](const Vec& x,const Vec& a,const Vec& b){
        if(x.size()!=a.size()||x.size()!=b.size())throw std::invalid_argument("Reduced electrothermal parameter extent mismatch.");
        for(std::size_t j=0;j<x.size();++j){if(!std::isfinite(x[j]))throw std::invalid_argument("Nonfinite electrothermal parameter.");yes=yes&&x[j]>=a[j]&&x[j]<=b[j];}
    };
    check(p.electrical_conductivity_weights,lo.electrical_conductivity_weights,hi.electrical_conductivity_weights);
    check(p.thermal_conductivity_weights,lo.thermal_conductivity_weights,hi.thermal_conductivity_weights);
    check(p.base_heat_weights,lo.base_heat_weights,hi.base_heat_weights);
    if(!std::isfinite(p.drive_voltage_V))throw std::invalid_argument("Nonfinite electrothermal voltage.");
    return yes&&p.drive_voltage_V>=lo.drive_voltage_V&&p.drive_voltage_V<=hi.drive_voltage_V;
}
struct Validated {std::vector<bool> ef,tf;Vec lift;};
Validated validate(const ElectrothermalReducedCoupon3D& p){
    p.mesh.validate();const auto N=p.mesh.nodes.size(),C=p.mesh.elements.size();
    if(N>200000||C>200000||p.normalized_electrical_constraints.empty()||p.thermal_fixed_nodes.empty()||
       !(p.reference_temperature_K>0.)||!std::isfinite(p.reference_temperature_K))
        throw std::invalid_argument("Invalid or oversized reduced electrothermal coupon.");
    Validated v{{std::vector<bool>(N)},{std::vector<bool>(N)},Vec(N)};
    for(const auto& x:p.normalized_electrical_constraints){
        if(x.node>=N||v.ef[x.node]||!std::isfinite(x.value)||x.value<0||x.value>1)
            throw std::invalid_argument("Invalid normalized electrical constraint.");
        v.ef[x.node]=true;v.lift[x.node]=x.value;
    }
    for(auto x:p.thermal_fixed_nodes){if(x>=N||v.tf[x])throw std::invalid_argument("Invalid thermal fixed node.");v.tf[x]=true;}
    if(p.normalized_electrical_constraints.size()==N||p.thermal_fixed_nodes.size()==N)
        throw std::invalid_argument("Reduced electrothermal requires free degrees of freedom.");
    const auto check=[&](const std::vector<Vec>& m,const Vec& lo,const Vec& hi,bool conductivity){
        if(m.size()>8||m.size()!=lo.size()||m.size()!=hi.size()||(conductivity&&m.empty()))
            throw std::invalid_argument("Invalid affine electrothermal mode count.");
        for(std::size_t j=0;j<m.size();++j){
            nonnegative(lo[j]);nonnegative(hi[j]);
            if(lo[j]>hi[j]||m[j].size()!=C)throw std::invalid_argument("Invalid affine electrothermal mode extent.");
            for(double x:m[j])nonnegative(x);
        }
        if(conductivity)for(double x:combine(m,lo))if(!(x>0.))throw std::invalid_argument("Electrothermal parameter box includes zero conductivity.");
        (void)combine(m,hi);
    };
    check(p.electrical_modes_S_m,p.min_parameters.electrical_conductivity_weights,p.max_parameters.electrical_conductivity_weights,true);
    check(p.thermal_modes_W_m_K,p.min_parameters.thermal_conductivity_weights,p.max_parameters.thermal_conductivity_weights,true);
    check(p.base_heat_modes_W_m3,p.min_parameters.base_heat_weights,p.max_parameters.base_heat_weights,false);
    nonnegative(p.min_parameters.drive_voltage_V);nonnegative(p.max_parameters.drive_voltage_V);
    if(p.min_parameters.drive_voltage_V>p.max_parameters.drive_voltage_V)
        throw std::invalid_argument("Invalid electrothermal drive interval.");
    return v;
}
Electrothermal3DProblem full_problem(const ElectrothermalReducedCoupon3D& p,const ElectrothermalReducedParameters3D& par,double drive){
    Electrothermal3DProblem r;r.electrical.mesh=r.thermal.mesh=p.mesh;r.electrical.require_anchored_components=r.thermal.require_anchored_components=true;
    r.electrical.cell_diffusivity=combine(p.electrical_modes_S_m,par.electrical_conductivity_weights);
    r.thermal.cell_diffusivity=combine(p.thermal_modes_W_m_K,par.thermal_conductivity_weights);
    r.thermal.cell_source=combine(p.base_heat_modes_W_m3,par.base_heat_weights);
    for(auto c:p.normalized_electrical_constraints)r.electrical.dirichlet_constraints.push_back({c.node,checked(static_cast<long double>(c.value)*drive)});
    for(auto c:p.thermal_fixed_nodes)r.thermal.dirichlet_constraints.push_back({c,0.});
    return r;
}
void append_basis(std::vector<Vec>& basis,Vec x,std::size_t rank,double drop) {
    const double original=norm(x);
    if(original==0||basis.size()==rank)return;
    for(unsigned pass=0;pass<2;++pass)for(const auto& q:basis){
        const auto c=dot(x,q);for(std::size_t i=0;i<x.size();++i)x[i]=checked(static_cast<long double>(x[i])-c*q[i]);
    }
    const double length=norm(x);
    if(length>drop*original){for(double& v:x)v/=length;basis.push_back(std::move(x));}
}
Vec spd(std::vector<long double> A,std::vector<long double> b){
    const auto n=b.size();
    if(!n)return {};
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<=i;++j) {
            long double x=A[i*n+j];for(std::size_t k=0;k<j;++k)x-=A[i*n+k]*A[j*n+k];
            if(i==j){if(!(x>0)||!std::isfinite(x))throw std::runtime_error("Reduced electrothermal matrix not SPD.");A[i*n+j]=std::sqrt(x);}
            else A[i*n+j]=x/A[j*n+j];
        }
        for(std::size_t k=0;k<i;++k)b[i]-=A[i*n+k]*b[k];
        b[i]/=A[i*n+i];
    }
    for(std::size_t i=n;i-->0;){for(std::size_t k=i+1;k<n;++k)b[i]-=A[k*n+i]*b[k];b[i]/=A[i*n+i];}
    Vec r;for(auto x:b)r.push_back(checked(x));return r;
}
std::vector<long double> combine_reduced(const std::vector<Vec>& modes,const Vec& weights,std::size_t n){
    std::vector<long double> r(n);for(std::size_t a=0;a<modes.size();++a)for(std::size_t i=0;i<n;++i)r[i]+=static_cast<long double>(weights[a])*modes[a][i];return r;
}
Vec projected_matrix(const linalg::CsrMatrix& A,const std::vector<Vec>& basis){
    const auto R=basis.size();Vec M(R*R);std::vector<Vec> actions;for(const auto& q:basis)actions.push_back(A.multiply(q));
    for(std::size_t i=0;i<R;++i)for(std::size_t j=0;j<=i;++j)
        M[i*R+j]=M[j*R+i]=checked((dot(basis[i],actions[j])+dot(basis[j],actions[i]))/2.);
    return M;
}
Vec full_action(const std::vector<linalg::CsrMatrix>& A,const Vec& w,const Vec& u){
    std::vector<long double> sum(u.size());for(std::size_t i=0;i<A.size();++i){auto v=A[i].multiply(u);for(std::size_t j=0;j<u.size();++j)sum[j]+=static_cast<long double>(w[i])*v[j];}
    Vec r;for(auto x:sum)r.push_back(checked(x));return r;
}
}
Electrothermal3DProblem make_affine_electrothermal_problem_3d(
    const ElectrothermalReducedCoupon3D& p,const ElectrothermalReducedParameters3D& par){
    (void)validate(p);if(!in_box(par,p.min_parameters,p.max_parameters))throw std::invalid_argument("Electrothermal parameter outside declared box.");
    return full_problem(p,par,par.drive_voltage_V);
}
ElectrothermalReducedBasis3D train_electrothermal_reduced_basis_3d(
    const ElectrothermalReducedCoupon3D& p,const std::vector<ElectrothermalReducedParameters3D>& train,
    const ElectrothermalReducedTrainingOptions3D& o){
    auto v=validate(p);ElectrothermalReducedBasis3D r;
    r.min_=p.min_parameters;r.max_=p.max_parameters;r.reference_=p.reference_temperature_K;
    r.electrical_fixed_=std::move(v.ef);r.thermal_fixed_=std::move(v.tf);r.lift_=std::move(v.lift);
    const auto N=p.mesh.nodes.size(),C=p.mesh.elements.size(),E=p.electrical_modes_S_m.size(),K=p.thermal_modes_W_m_K.size();
    if(train.empty()||train.size()>128||o.maximum_electrical_rank==0||o.maximum_electrical_rank>32||
       o.maximum_thermal_rank==0||o.maximum_thermal_rank>32||!(o.relative_snapshot_drop>0.)||o.relative_snapshot_drop>=1.||
       !std::isfinite(o.relative_snapshot_drop)||
       N*(o.maximum_electrical_rank+o.maximum_thermal_rank+p.base_heat_modes_W_m3.size())+
       16*C*(E+K)>50000000U||
       static_cast<long double>(C)*E*(o.maximum_electrical_rank+1)*(o.maximum_electrical_rank+1)*o.maximum_thermal_rank>300000000.L)
        throw std::invalid_argument("Reduced electrothermal training limits exceeded.");
    for(const auto& par:train)if(!in_box(par,r.min_,r.max_))throw std::invalid_argument("Training point outside electrothermal parameter box.");
    for(const auto& par:train){
        auto p1=full_problem(p,par,1.);
        const auto dc=solve_dc_joule_heating_3d(p1.electrical,o.electrical_solver);
        auto w=dc.electrical_solution.values;
        for(std::size_t i=0;i<N;++i)w[i]-=r.lift_[i];
        append_basis(r.electrical_basis_,std::move(w),o.maximum_electrical_rank,o.relative_snapshot_drop);
        if(p1.thermal.cell_source.empty())p1.thermal.cell_source.assign(C,0.);
        for(std::size_t i=0;i<C;++i)p1.thermal.cell_source[i]=checked(static_cast<long double>(p1.thermal.cell_source[i])+static_cast<long double>(par.drive_voltage_V)*par.drive_voltage_V*dc.joule_density[i]);
        const auto temp=fem::solve_scalar_diffusion_3d(p1.thermal,o.thermal_solver);
        if(!temp.linear_solver.converged)throw std::runtime_error("Reduced electrothermal thermal snapshot failed.");
        append_basis(r.thermal_basis_,temp.values,o.maximum_thermal_rank,o.relative_snapshot_drop);
        ++r.training_samples_;
    }
    if(r.electrical_basis_.empty()||r.thermal_basis_.empty())throw std::invalid_argument("Reduced electrothermal snapshots have no independent nonzero correction/rise.");
    const auto RE=r.electrical_rank(),RT=r.thermal_rank(),P=RE+1;
    r.electrical_modes_=p.electrical_modes_S_m;
    r.base_load_.assign(p.base_heat_modes_W_m3.size(),Vec(N));
    for(std::size_t i=0;i<C;++i){
        const auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,i);
        const double volume=std::abs(g.signed_jacobian_determinant)/6.;
        r.elements_.push_back({p.mesh.elements[i],g.gradients,volume});
        for(std::size_t k=0;k<r.base_load_.size();++k)for(auto n:p.mesh.elements[i])
            r.base_load_[k][n]=checked(static_cast<long double>(r.base_load_[k][n])+static_cast<long double>(volume)*p.base_heat_modes_W_m3[k][i]/4.);
    }
    const auto stiffness=[&](const std::vector<Vec>& modes){
        std::vector<linalg::CsrMatrix> result;
        for(const auto& mode:modes){
            std::vector<linalg::Triplet> entries;entries.reserve(16*C);
            for(std::size_t e=0;e<C;++e){
                const auto& data=r.elements_[e];
                for(unsigned i=0;i<4;++i)for(unsigned j=0;j<4;++j){
                    long double g=0;for(unsigned d=0;d<3;++d)g+=static_cast<long double>(data.gradients[i][d])*data.gradients[j][d];
                    entries.push_back({data.nodes[i],data.nodes[j],checked(g*data.volume*mode[e])});
                }
            }
            result.push_back(linalg::CsrMatrix::from_triplets(N,N,entries));
        }return result;
    };
    r.electrical_full_=stiffness(p.electrical_modes_S_m);r.thermal_full_=stiffness(p.thermal_modes_W_m_K);
    for(const auto& A:r.electrical_full_){
        r.electrical_reduced_.push_back(projected_matrix(A,r.electrical_basis_));
        const auto l=A.multiply(r.lift_);Vec rhs(RE);
        for(std::size_t j=0;j<RE;++j)rhs[j]=checked(-dot(r.electrical_basis_[j],l));
        r.electrical_lift_rhs_.push_back(std::move(rhs));
    }
    for(const auto& A:r.thermal_full_)r.thermal_reduced_.push_back(projected_matrix(A,r.thermal_basis_));
    for(const auto& f:r.base_load_){Vec b(RT);for(std::size_t j=0;j<RT;++j)b[j]=checked(dot(r.thermal_basis_[j],f));r.base_reduced_.push_back(std::move(b));}
    std::vector<std::vector<long double>> tensor(E,std::vector<long double>(RT*P*P));
    for(std::size_t e=0;e<C;++e){
        const auto& data=r.elements_[e];std::vector<std::array<long double,3>> grads(P);std::vector<long double> means(RT);
        for(std::size_t j=0;j<P;++j){
            const auto& q=j==0?r.lift_:r.electrical_basis_[j-1];
            // Difference form exactly preserves constant nodal potentials.
            for(unsigned a=1;a<4;++a)for(unsigned d=0;d<3;++d)
                grads[j][d]+=(static_cast<long double>(q[data.nodes[a]])-q[data.nodes[0]])*data.gradients[a][d];
        }
        for(std::size_t j=0;j<RT;++j)for(auto n:data.nodes)means[j]+=static_cast<long double>(r.thermal_basis_[j][n])/4.;
        for(std::size_t a=0;a<P;++a)for(std::size_t b=0;b<=a;++b){
            long double g=0.;for(unsigned d=0;d<3;++d)g+=grads[a][d]*grads[b][d];
            for(std::size_t k=0;k<E;++k)for(std::size_t j=0;j<RT;++j){
                const auto t=g*data.volume*p.electrical_modes_S_m[k][e]*means[j];
                tensor[k][(j*P+a)*P+b]+=t;
                if(a!=b)tensor[k][(j*P+b)*P+a]+=t;
            }
        }
    }
    for(auto& t:tensor){Vec v;v.reserve(t.size());for(auto x:t)v.push_back(checked(x));r.projected_joule_.push_back(std::move(v));}
    return r;
}
std::size_t ElectrothermalReducedBasis3D::stored_double_count()const noexcept {
    std::size_t n=lift_.size()+13*elements_.size()+3;
    for(const auto* p:{&min_,&max_})n+=p->electrical_conductivity_weights.size()+p->thermal_conductivity_weights.size()+p->base_heat_weights.size();
    for(const auto* m:{&electrical_modes_,&electrical_basis_,&thermal_basis_,&base_load_,&electrical_reduced_,&electrical_lift_rhs_,&thermal_reduced_,&base_reduced_,&projected_joule_})
        for(const auto& v:*m)n+=v.size();
    for(const auto* m:{&electrical_full_,&thermal_full_})for(const auto& A:*m)n+=A.non_zeros();
    return n;
}
ElectrothermalReducedPrediction3D ElectrothermalReducedBasis3D::predict(
    const ElectrothermalReducedParameters3D& p,const ElectrothermalReducedPredictionOptions3D& o)const {
    if(electrical_basis_.empty()||thermal_basis_.empty())throw std::logic_error("Untrained reduced electrothermal model.");
    for(double x:{o.relative_electrical_residual_tolerance,o.relative_thermal_residual_tolerance,o.relative_projection_tolerance})
        if(!(x>0.)||x>=1.||!std::isfinite(x))throw std::invalid_argument("Invalid reduced electrothermal relative tolerance.");
    for(double x:{o.absolute_electrical_residual_tolerance_A,o.absolute_thermal_residual_tolerance_W})nonnegative(x);
    ElectrothermalReducedPrediction3D r;if(!in_box(p,min_,max_))return r;
    const auto N=lift_.size(),RE=electrical_rank(),RT=thermal_rank(),P=RE+1;
    auto a=combine_reduced(electrical_reduced_,p.electrical_conductivity_weights,RE*RE);
    auto rhs=combine_reduced(electrical_lift_rhs_,p.electrical_conductivity_weights,RE);
    const auto y=spd(std::move(a),std::move(rhs));
    Vec z(P);z[0]=p.drive_voltage_V;for(std::size_t j=0;j<RE;++j)z[j+1]=checked(static_cast<long double>(y[j])*z[0]);
    r.trial_voltage_V.resize(N);Vec lifted(N);
    for(std::size_t i=0;i<N;++i){
        long double x=static_cast<long double>(z[0])*lift_[i];lifted[i]=checked(x);
        for(std::size_t j=0;j<RE;++j)x+=static_cast<long double>(z[j+1])*electrical_basis_[j][i];
        r.trial_voltage_V[i]=checked(x);
    }
    auto heat_rhs=combine_reduced(base_reduced_,p.base_heat_weights,RT);
    std::vector<long double> joule_rhs(RT);
    for(std::size_t k=0;k<projected_joule_.size();++k)for(std::size_t j=0;j<RT;++j)
        for(std::size_t a0=0;a0<P;++a0)for(std::size_t b=0;b<P;++b)
            joule_rhs[j]+=static_cast<long double>(p.electrical_conductivity_weights[k])*z[a0]*z[b]*projected_joule_[k][(j*P+a0)*P+b];
    for(std::size_t j=0;j<RT;++j)heat_rhs[j]+=joule_rhs[j];
    const auto tr=spd(combine_reduced(thermal_reduced_,p.thermal_conductivity_weights,RT*RT),std::move(heat_rhs));
    r.trial_temperature_rise_K.resize(N);
    for(std::size_t i=0;i<N;++i){long double x=0.;for(std::size_t j=0;j<RT;++j)x+=static_cast<long double>(tr[j])*thermal_basis_[j][i];r.trial_temperature_rise_K[i]=checked(x);}
    // Full residuals and energy from actual rounded fields, NOT from the
    // reduced equations or cancellation-prone residual Gram factors.
    auto ev=full_action(electrical_full_,p.electrical_conductivity_weights,r.trial_voltage_V);
    const auto el=full_action(electrical_full_,p.electrical_conductivity_weights,lifted);
    long double e2=0.,erhs2=0.,power=0.,cur=0.;
    for(std::size_t i=0;i<N;++i)if(electrical_fixed_[i]){power+=static_cast<long double>(r.trial_voltage_V[i])*ev[i];cur-=ev[i];}
        else{e2+=static_cast<long double>(ev[i])*ev[i];erhs2+=static_cast<long double>(el[i])*el[i];}
    r.electrical_residual_A=checked(std::sqrt(e2));r.electrical_rhs_norm_A=checked(std::sqrt(erhs2));
    r.electrical_limit_A=std::max(o.absolute_electrical_residual_tolerance_A,checked(o.relative_electrical_residual_tolerance*r.electrical_rhs_norm_A));
    r.terminal_input_power_W=checked(power);r.terminal_outward_current_A=checked(cur);
    const auto sigma=combine(electrical_modes_,p.electrical_conductivity_weights);
    std::vector<long double> direct_joule(N),base(N);long double Pj=0.;
    for(std::size_t e=0;e<elements_.size();++e){
        const auto& d=elements_[e];std::array<long double,3> g{};
        for(unsigned a0=1;a0<4;++a0)for(unsigned j=0;j<3;++j)
            g[j]+=(static_cast<long double>(r.trial_voltage_V[d.nodes[a0]])-r.trial_voltage_V[d.nodes[0]])*d.gradients[a0][j];
        long double q=0.;for(auto x:g)q+=x*x;
        q*=static_cast<long double>(sigma[e])*d.volume;Pj+=q;
        for(auto n:d.nodes)direct_joule[n]+=q/4.;
    }
    r.joule_power_W=checked(Pj);
    for(std::size_t k=0;k<base_load_.size();++k)for(std::size_t i=0;i<N;++i)base[i]+=static_cast<long double>(p.base_heat_weights[k])*base_load_[k][i];
    long double max_error=0.,max_joule=0.;
    for(std::size_t j=0;j<RT;++j){long double x=0.;for(std::size_t i=0;i<N;++i)x+=direct_joule[i]*thermal_basis_[j][i];
        max_error=std::max(max_error,std::abs(x-joule_rhs[j]));max_joule=std::max(max_joule,std::max(std::abs(x),std::abs(joule_rhs[j])));}
    r.joule_projection_relative_defect=checked(max_joule>0. ?max_error/max_joule:0.);
    const auto T=full_action(thermal_full_,p.thermal_conductivity_weights,r.trial_temperature_rise_K);
    long double therm2=0.,thr2=0.,generation=0.,wall=0.,btotal=0.;
    for(std::size_t i=0;i<N;++i){
        const auto b=base[i]+direct_joule[i],res=static_cast<long double>(T[i])-b;
        btotal+=base[i];generation+=b;
        if(thermal_fixed_[i])wall-=res;else{therm2+=res*res;thr2+=b*b;}
    }
    r.base_heat_W=checked(btotal);r.thermal_generated_W=checked(generation);r.thermal_constraint_outward_W=checked(wall);
    r.thermal_balance_defect_W=checked(generation-wall);
    r.thermal_residual_W=checked(std::sqrt(therm2));r.thermal_rhs_norm_W=checked(std::sqrt(thr2));
    r.thermal_limit_W=std::max(o.absolute_thermal_residual_tolerance_W,checked(o.relative_thermal_residual_tolerance*r.thermal_rhs_norm_W));
    r.status=(r.electrical_residual_A<=r.electrical_limit_A&&r.thermal_residual_W<=r.thermal_limit_W&&
        r.joule_projection_relative_defect<=o.relative_projection_tolerance)?ElectrothermalReducedStatus3D::Accepted:ElectrothermalReducedStatus3D::ResidualTooLarge;
    return r;
}
} // namespace toxal::physics
