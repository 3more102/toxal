#include "toxal/physics/thermal_reduced_basis_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace toxal::physics {
namespace {
using Vec=std::vector<double>;
double checked(long double v){
    const double x=static_cast<double>(v);
    if(!std::isfinite(x))throw std::overflow_error("Non-finite reduced thermal value.");
    return x;
}
long double dot(const Vec& a,const Vec& b){
    long double s=0;for(std::size_t i=0;i<a.size();++i)s+=static_cast<long double>(a[i])*b[i];return s;
}
double norm(const Vec& a){return checked(std::sqrt(dot(a,a)));}
void finite_nonnegative(double x){if(!std::isfinite(x)||x<0)throw std::invalid_argument("Invalid affine thermal nonnegative coefficient.");}
bool in_box(const ThermalAffineParameters3D& p,const ThermalAffineParameters3D& lo,const ThermalAffineParameters3D& hi){
    bool inside=true;
    const auto check=[&](const Vec& a,const Vec& b,const Vec& c){
        if(a.size()!=b.size()||a.size()!=c.size())throw std::invalid_argument("Affine thermal parameter count mismatch.");
        for(std::size_t i=0;i<a.size();++i){
            if(!std::isfinite(a[i]))throw std::invalid_argument("Non-finite affine thermal parameter.");
            inside=inside&&a[i]>=b[i]&&a[i]<=c[i];
        }
    };
    check(p.conductivity_weights,lo.conductivity_weights,hi.conductivity_weights);
    check(p.source_weights,lo.source_weights,hi.source_weights);
    return inside;
}
Vec combine(const std::vector<Vec>& modes,const Vec& weights){
    Vec values(modes.front().size());
    for(std::size_t e=0;e<values.size();++e){long double v=0;
        for(std::size_t j=0;j<modes.size();++j)v+=static_cast<long double>(modes[j][e])*weights[j];
        values[e]=checked(v);
    }return values;
}
std::vector<bool> validate_coupon(const ThermalAffineCoupon3D& p){
    p.mesh.validate();
    if(p.mesh.nodes.size()>200000||p.mesh.elements.size()>200000||
       p.fixed_nodes.empty()||!std::isfinite(p.reference_temperature_K)||p.reference_temperature_K<=0)
        throw std::invalid_argument("Invalid or oversized affine thermal coupon.");
    std::vector<bool> fixed(p.mesh.nodes.size(),false);
    for(auto n:p.fixed_nodes){
        if(n>=fixed.size()||fixed[n])throw std::invalid_argument("Invalid or duplicate thermal anchor.");
        fixed[n]=true;
    }
    if(p.fixed_nodes.size()==fixed.size())throw std::invalid_argument("Thermal coupon has no free nodes.");
    const auto modes=[&](const std::vector<Vec>& v,const Vec& lo,const Vec& hi){
        if(v.empty()||v.size()>8||lo.size()!=v.size()||hi.size()!=v.size())
            throw std::invalid_argument("Invalid number of affine thermal components.");
        for(std::size_t i=0;i<v.size();++i){
            finite_nonnegative(lo[i]);finite_nonnegative(hi[i]);
            if(lo[i]>hi[i]||v[i].size()!=p.mesh.elements.size())throw std::invalid_argument("Invalid affine thermal component.");
            for(double x:v[i])finite_nonnegative(x);
        }
    };
    modes(p.conductivity_modes_W_m_K,p.min_parameters.conductivity_weights,p.max_parameters.conductivity_weights);
    modes(p.source_modes_W_m3,p.min_parameters.source_weights,p.max_parameters.source_weights);
    for(double k:combine(p.conductivity_modes_W_m_K,p.min_parameters.conductivity_weights))
        if(!(k>0))throw std::invalid_argument("Parameter box includes zero conductivity.");
    (void)combine(p.conductivity_modes_W_m_K,p.max_parameters.conductivity_weights);
    (void)combine(p.source_modes_W_m3,p.max_parameters.source_weights);
    return fixed;
}
fem::ScalarDiffusion3DProblem make_problem(const ThermalAffineCoupon3D& p,const ThermalAffineParameters3D& par){
    fem::ScalarDiffusion3DProblem f;f.mesh=p.mesh;f.require_anchored_components=true;
    f.cell_diffusivity=combine(p.conductivity_modes_W_m_K,par.conductivity_weights);
    f.cell_source=combine(p.source_modes_W_m3,par.source_weights);
    for(auto n:p.fixed_nodes)f.dirichlet_constraints.push_back({n,0.});
    return f;
}
Vec dense_spd(std::vector<long double> A,std::vector<long double> b){
    const auto n=b.size();
    for(std::size_t i=0;i<n;++i){
        for(std::size_t j=0;j<=i;++j){
            long double v=A[i*n+j];
            for(std::size_t k=0;k<j;++k)v-=A[i*n+k]*A[j*n+k];
            if(i==j){if(!(v>0)||!std::isfinite(v))throw std::runtime_error("Reduced thermal matrix not SPD.");A[i*n+j]=std::sqrt(v);}
            else A[i*n+j]=v/A[j*n+j];
        }
        for(std::size_t k=0;k<i;++k)b[i]-=A[i*n+k]*b[k];
        b[i]/=A[i*n+i];
    }
    for(std::size_t i=n;i>0;--i){
        auto j=i-1;for(std::size_t k=j+1;k<n;++k)b[j]-=A[k*n+j]*b[k];b[j]/=A[j*n+j];
    }
    Vec y;for(auto v:b)y.push_back(checked(v));return y;
}
} // namespace
fem::ScalarDiffusion3DProblem make_affine_thermal_rise_problem_3d(
    const ThermalAffineCoupon3D& p,const ThermalAffineParameters3D& par){
    (void)validate_coupon(p);
    if(!in_box(par,p.min_parameters,p.max_parameters))throw std::invalid_argument("Thermal parameter outside declared box.");
    return make_problem(p,par);
}
ThermalReducedBasis3D train_thermal_reduced_basis_3d(
    const ThermalAffineCoupon3D& p,const std::vector<ThermalAffineParameters3D>& training,
    const ThermalReducedTrainingOptions3D& o){
    ThermalReducedBasis3D r;r.fixed_=validate_coupon(p);r.min_=p.min_parameters;r.max_=p.max_parameters;r.reference_=p.reference_temperature_K;
    const auto N=p.mesh.nodes.size(),K=p.conductivity_modes_W_m_K.size(),F=p.source_modes_W_m3.size();
    if(training.empty()||training.size()>128||o.maximum_rank==0||o.maximum_rank>32||
       !std::isfinite(o.snapshot_relative_drop)||o.snapshot_relative_drop<=0||o.snapshot_relative_drop>=1||
       N*(o.maximum_rank+F)+16*p.mesh.elements.size()*K>50000000U)
        throw std::invalid_argument("Invalid reduced thermal training limits.");
    for(const auto& par:training)if(!in_box(par,r.min_,r.max_))throw std::invalid_argument("Training point outside thermal parameter box.");
    for(const auto& par:training){
        const auto solved=fem::solve_scalar_diffusion_3d(make_problem(p,par),o.full_solver);
        if(!solved.linear_solver.converged)throw std::runtime_error("Full-order thermal snapshot did not converge.");
        ++r.training_samples_;
        r.append_snapshot(solved.values,o);
    }
    if(r.basis_.empty())throw std::invalid_argument("Thermal snapshots contain no independent nonzero field.");
    r.assemble_components(p);r.project_components();
    return r;
}
bool ThermalReducedBasis3D::append_snapshot(Vec v,const ThermalReducedTrainingOptions3D& o){
    const auto N=fixed_.size();
    if(v.size()!=N)throw std::invalid_argument("Reduced thermal snapshot dimension mismatch.");
    for(std::size_t i=0;i<N;++i)if(!std::isfinite(v[i])||(fixed_[i]&&v[i]!=0.))
        throw std::invalid_argument("Invalid anchored thermal snapshot.");
    const double original=norm(v);
    if(original==0||basis_.size()==o.maximum_rank)return false;
    for(int pass=0;pass<2;++pass)for(const auto& q:basis_){
        const long double coefficient=dot(v,q);
        for(std::size_t i=0;i<N;++i)v[i]=checked(static_cast<long double>(v[i])-coefficient*q[i]);
    }
    const double length=norm(v);
    if(length<=o.snapshot_relative_drop*original)return false;
    for(double& x:v)x/=length;
    basis_.push_back(std::move(v));return true;
}
void ThermalReducedBasis3D::assemble_components(const ThermalAffineCoupon3D& p){
    const auto N=p.mesh.nodes.size(),K=p.conductivity_modes_W_m_K.size(),F=p.source_modes_W_m3.size();
    load_.assign(F,Vec(N));stiffness_.clear();stiffness_.reserve(K);
    struct ElementData { fem::TetrahedronP1PhysicalGradients3D g; double volume{}; };
    std::vector<ElementData> data;data.reserve(p.mesh.elements.size());
    for(std::size_t e=0;e<p.mesh.elements.size();++e){
        auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,e);
        const double volume=std::abs(g.signed_jacobian_determinant)/6.;
        for(std::size_t j=0;j<F;++j)for(auto n:p.mesh.elements[e])
            load_[j][n]=checked(static_cast<long double>(load_[j][n])+volume*p.source_modes_W_m3[j][e]/4.);
        data.push_back({g,volume});
    }
    for(std::size_t j=0;j<K;++j){
        std::vector<linalg::Triplet> entries;entries.reserve(16*data.size());
        for(std::size_t e=0;e<data.size();++e){
            const auto& tet=p.mesh.elements[e];const auto& g=data[e].g;
            const long double scale=static_cast<long double>(data[e].volume)*p.conductivity_modes_W_m_K[j][e];
            for(std::size_t v=0;v<4;++v)for(std::size_t w=0;w<4;++w){
                long double product=0;for(std::size_t k=0;k<3;++k)
                    product+=static_cast<long double>(g.gradients[v][k])*g.gradients[w][k];
                entries.push_back({tet[v],tet[w],checked(scale*product)});
            }
        }
        stiffness_.push_back(linalg::CsrMatrix::from_triplets(N,N,entries));
    }
}
void ThermalReducedBasis3D::project_components(){
    const auto R=basis_.size(),K=stiffness_.size(),F=load_.size();
    reduced_load_.assign(F,Vec(R));reduced_stiffness_.assign(K,Vec(R*R));
    for(std::size_t j=0;j<F;++j)for(std::size_t l=0;l<R;++l)reduced_load_[j][l]=checked(dot(basis_[l],load_[j]));
    for(std::size_t j=0;j<K;++j){
        std::vector<Vec> action;action.reserve(R);
        for(const auto& v:basis_)action.push_back(stiffness_[j].multiply(v));
        for(std::size_t l=0;l<R;++l)for(std::size_t k=0;k<=l;++k){
            const double v=checked((dot(basis_[l],action[k])+dot(basis_[k],action[l]))*.5L);
            reduced_stiffness_[j][l*R+k]=reduced_stiffness_[j][k*R+l]=v;
        }
    }
}
std::size_t ThermalReducedBasis3D::stored_double_count()const noexcept{
    const auto R=basis_.size(),N=fixed_.size(),K=stiffness_.size(),F=load_.size();
    std::size_t count=N*(R+F)+F*R+K*R*R+2*(K+F)+1;
    for(const auto& A:stiffness_)count+=A.non_zeros();
    return count;
}
ThermalReducedPrediction3D ThermalReducedBasis3D::predict(const ThermalAffineParameters3D& par,const ThermalReducedPredictionOptions3D& o)const{
    if(basis_.empty())throw std::logic_error("Untrained thermal reduced basis.");
    if(!std::isfinite(o.relative_residual_tolerance)||!std::isfinite(o.absolute_residual_tolerance_W)||
       o.relative_residual_tolerance<0||o.relative_residual_tolerance>=1||o.absolute_residual_tolerance_W<0||
       (o.relative_residual_tolerance==0&&o.absolute_residual_tolerance_W==0))
        throw std::invalid_argument("Invalid thermal reduced residual tolerance.");
    ThermalReducedPrediction3D r;
    if(!in_box(par,min_,max_))return r;
    const auto R=basis_.size(),N=fixed_.size(),K=stiffness_.size(),F=load_.size();
    std::vector<long double> Ar(R*R),br(R);
    for(std::size_t j=0;j<K;++j)for(std::size_t i=0;i<R*R;++i)Ar[i]+=static_cast<long double>(par.conductivity_weights[j])*reduced_stiffness_[j][i];
    for(std::size_t j=0;j<F;++j)for(std::size_t i=0;i<R;++i)br[i]+=static_cast<long double>(par.source_weights[j])*reduced_load_[j][i];
    const auto y=dense_spd(std::move(Ar),std::move(br));
    r.trial_temperature_rise_K.resize(N);
    for(std::size_t i=0;i<N;++i){
        long double u=0;for(std::size_t l=0;l<R;++l)u+=static_cast<long double>(basis_[l][i])*y[l];
        r.trial_temperature_rise_K[i]=checked(u);
    }
    std::vector<long double> Au(N);
    for(std::size_t j=0;j<K;++j){
        const auto applied=stiffness_[j].multiply(r.trial_temperature_rise_K);
        for(std::size_t i=0;i<N;++i)Au[i]+=static_cast<long double>(par.conductivity_weights[j])*applied[i];
    }
    long double rhs2=0,res2=0,generation=0,outward=0,energy=0;
    for(std::size_t i=0;i<N;++i){
        long double b=0;for(std::size_t j=0;j<F;++j)b+=static_cast<long double>(par.source_weights[j])*load_[j][i];
        const long double residual=Au[i]-b;
        generation+=b;energy+=static_cast<long double>(r.trial_temperature_rise_K[i])*residual;
        if(fixed_[i])outward-=residual;
        else{rhs2+=b*b;res2+=residual*residual;}
    }
    r.rhs_norm_W=checked(std::sqrt(rhs2));r.residual_norm_W=checked(std::sqrt(res2));
    r.residual_limit_W=std::max(o.absolute_residual_tolerance_W,checked(static_cast<long double>(o.relative_residual_tolerance)*r.rhs_norm_W));
    r.generated_heat_W=checked(generation);r.constraint_outward_heat_W=checked(outward);r.signed_balance_defect_W=checked(generation-outward);
    r.galerkin_energy_defect_W_K=checked(energy);
    r.status=r.residual_norm_W<=r.residual_limit_W?ThermalReducedStatus3D::Accepted:ThermalReducedStatus3D::ResidualTooLarge;
    return r;
}
NestedThermalReducedResult3D train_nested_thermal_reduced_basis_3d(
    const ThermalAffineCoupon3D& coarse,const std::vector<fem::BoundaryFace3D>& faces,
    const std::vector<ThermalAffineParameters3D>& seeds,const std::vector<ThermalAffineParameters3D>& candidates,
    const NestedThermalReducedOptions3D& o){
    const auto fixed=validate_coupon(coarse);
    if(faces.empty()||candidates.empty()||candidates.size()>128||o.maximum_fine_solves>128||
       !o.maximum_fine_nodes||!o.maximum_fine_elements||o.maximum_fine_nodes>200000||o.maximum_fine_elements>200000||
       !o.fine_training.maximum_rank||o.fine_training.maximum_rank>32||
       o.coarse_training.maximum_rank>o.fine_training.maximum_rank||
       !std::isfinite(o.fine_training.snapshot_relative_drop)||o.fine_training.snapshot_relative_drop<=0||o.fine_training.snapshot_relative_drop>=1)
        throw std::invalid_argument("Invalid nested thermal training budget or faces.");
    if(!std::isfinite(o.training_residual.relative_residual_tolerance)||!std::isfinite(o.training_residual.absolute_residual_tolerance_W)||
       o.training_residual.relative_residual_tolerance<0||o.training_residual.relative_residual_tolerance>=1||
       o.training_residual.absolute_residual_tolerance_W<0||
       (o.training_residual.relative_residual_tolerance==0&&o.training_residual.absolute_residual_tolerance_W==0))
        throw std::invalid_argument("Invalid nested thermal training residual tolerance.");
    std::vector<bool> face_fixed(fixed.size());
    for(auto f:faces)for(auto n:f){if(n>=fixed.size())throw std::invalid_argument("Invalid coarse Dirichlet face node.");face_fixed[n]=true;}
    if(face_fixed!=fixed)throw std::invalid_argument("Explicit coarse Dirichlet faces must exactly cover coarse anchors.");
    for(const auto& par:candidates)if(!in_box(par,coarse.min_parameters,coarse.max_parameters))
        throw std::invalid_argument("Nested thermal training candidate outside declared box.");
    std::set<std::pair<std::size_t,std::size_t>> edges;
    for(auto t:coarse.mesh.elements)for(std::size_t i=0;i<4;++i)for(std::size_t j=i+1;j<4;++j)
        edges.insert(std::minmax(t[i],t[j]));
    const auto fine_N=coarse.mesh.nodes.size()+edges.size(),fine_C=8*coarse.mesh.elements.size();
    if(fine_N>o.maximum_fine_nodes||fine_C>o.maximum_fine_elements||
       fine_N*(o.fine_training.maximum_rank+coarse.source_modes_W_m3.size())+
       16*fine_C*coarse.conductivity_modes_W_m_K.size()>50000000U)
        throw std::invalid_argument("Nested thermal fine mesh exceeds declared budget.");
    NestedThermalReducedResult3D out;
    out.refinement=fem::refine_tetrahedra_uniformly_3d(coarse.mesh,faces);
    if(out.refinement.mesh.nodes.size()!=fine_N||out.refinement.mesh.elements.size()!=fine_C)
        throw std::logic_error("Nested uniform mesh count mismatch.");
    auto& p=out.fine_coupon;p.mesh=out.refinement.mesh;p.reference_temperature_K=coarse.reference_temperature_K;
    p.min_parameters=coarse.min_parameters;p.max_parameters=coarse.max_parameters;
    std::set<std::size_t> anchors;
    for(auto f:out.refinement.boundary_faces)for(auto v:f)anchors.insert(v);
    p.fixed_nodes.assign(anchors.begin(),anchors.end());
    for(const auto& k:coarse.conductivity_modes_W_m_K)p.conductivity_modes_W_m_K.push_back(fem::prolongate_cellwise_constant_refined_3d(out.refinement,k));
    for(const auto& f:coarse.source_modes_W_m3)p.source_modes_W_m3.push_back(fem::prolongate_cellwise_constant_refined_3d(out.refinement,f));
    std::vector<long double> volumes(coarse.mesh.elements.size());
    for(std::size_t c=0;c<fine_C;++c){
        auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(p.mesh,c);
        volumes[out.refinement.parent_elements[c]]+=std::abs(static_cast<long double>(g.signed_jacobian_determinant))/6.;
    }
    for(std::size_t c=0;c<volumes.size();++c){
        auto g=fem::evaluate_tetrahedron_p1_physical_gradients_3d(coarse.mesh,c);
        const auto v=std::abs(static_cast<long double>(g.signed_jacobian_determinant))/6.;
        out.maximum_parent_volume_relative_defect=std::max(out.maximum_parent_volume_relative_defect,
            checked(std::abs(volumes[c]-v)/v));
    }
    if(out.maximum_parent_volume_relative_defect>1e-9)throw std::runtime_error("Nested source/material parent-volume transfer audit failed.");
    auto initial=train_thermal_reduced_basis_3d(coarse,seeds,o.coarse_training);
    auto& r=out.fine_basis;r.fixed_=validate_coupon(p);r.min_=p.min_parameters;r.max_=p.max_parameters;r.reference_=p.reference_temperature_K;
    out.coarse_training_samples=initial.training_samples_;r.training_samples_=initial.training_samples_;
    for(const auto& v:initial.basis_)r.append_snapshot(fem::prolongate_p1_refined_3d(out.refinement,v),o.fine_training);
    out.transferred_rank=r.rank();
    if(!r.rank())throw std::runtime_error("No independent thermal basis after P1 transfer.");
    r.assemble_components(p);r.project_components();
    std::vector<bool> attempted(candidates.size());
    for(;;){
        NestedThermalReducedRound3D round;round.rank_before=round.rank_after=r.rank();
        double largest=1.;bool any_fail=false;
        for(std::size_t j=0;j<candidates.size();++j){
            auto a=r.predict(candidates[j],o.training_residual);
            round.candidate_residuals_W.push_back(a.residual_norm_W);round.candidate_limits_W.push_back(a.residual_limit_W);
            if(a.status==ThermalReducedStatus3D::ResidualTooLarge){
                any_fail=true;const auto ratio=a.residual_limit_W==0?std::numeric_limits<double>::infinity():a.residual_norm_W/a.residual_limit_W;
                if(!attempted[j]&&(!round.selected_candidate||ratio>largest)){round.selected_candidate=j;largest=ratio;}
            }
        }
        if(!any_fail)out.stop=NestedThermalReducedStop3D::TrainingResidualSatisfied;
        else if(r.rank()>=o.fine_training.maximum_rank)out.stop=NestedThermalReducedStop3D::RankBudget;
        else if(out.fine_full_solves>=o.maximum_fine_solves)out.stop=NestedThermalReducedStop3D::FineSolveBudget;
        else if(!round.selected_candidate)out.stop=NestedThermalReducedStop3D::UnresolvedTrainingSet;
        else{
            const auto j=*round.selected_candidate;attempted[j]=true;
            auto solved=fem::solve_scalar_diffusion_3d(make_problem(p,candidates[j]),o.fine_training.full_solver);
            if(!solved.linear_solver.converged)throw std::runtime_error("Nested fine thermal snapshot did not converge.");
            ++out.fine_full_solves;++r.training_samples_;
            round.fine_linear_iterations=solved.linear_solver.iterations;
            round.appended=r.append_snapshot(std::move(solved.values),o.fine_training);
            if(round.appended)r.project_components();
            round.rank_after=r.rank();out.rounds.push_back(std::move(round));continue;
        }
        // A terminal row is a decision with no selected/attempted solve.
        round.selected_candidate.reset();out.rounds.push_back(std::move(round));return out;
    }
}
} // namespace toxal::physics
