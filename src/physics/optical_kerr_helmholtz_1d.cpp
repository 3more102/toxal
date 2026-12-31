#include "toxal/physics/optical_kerr_helmholtz_1d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace toxal::optics {
namespace {
constexpr Complex I{0.,1.};
using Field=std::vector<Complex>;
bool finite(Complex z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
void positive(double x) {
    if(!(x>0.)||!std::isfinite(x))throw std::invalid_argument("Kerr Helmholtz requires positive finite inputs.");
}
struct Mesh {
    std::vector<double> h,weight;
    std::span<const KerrHelmholtz1DCell> cells;
    double ni,nt;
};
// Scalar real interleaving gives lower and upper half-bandwidth 3.
// Adjacent partial pivoting can increase the upper bandwidth to 6.
class Band {
    std::vector<std::array<double,10>> a_;
public:
    explicit Band(std::size_t n):a_(n){}
    [[nodiscard]] std::size_t size()const{return a_.size();}
    [[nodiscard]] double get(std::size_t i,std::size_t j)const {
        if(j+3<i||j>i+6)return 0.;
        return a_[i][j+3-i];
    }
    void set(std::size_t i,std::size_t j,double x) {
        if(j+3<i||j>i+6) {
            if(x!=0.)throw std::logic_error("Kerr band fill outside storage.");
            return;
        }
        a_[i][j+3-i]=x;
    }
    void add(std::size_t i,std::size_t j,double x){set(i,j,get(i,j)+x);}
    // Partial pivoting within original lower half bandwidth. Returns false
    // rather than publishing a step when pivots/finite arithmetic fail.
    bool solve(std::vector<double>& rhs) {
        const auto n=size();
        for(std::size_t k=0;k<n;++k) {
            const auto lo=std::min(n-1,k+3),hi=std::min(n-1,k+6);
            std::size_t pivot=k;double largest=std::abs(get(k,k));
            for(std::size_t i=k+1;i<=lo;++i)
                if(std::abs(get(i,k))>largest){largest=std::abs(get(i,k));pivot=i;}
            double row=0.;
            for(std::size_t j=k;j<=hi;++j)row=std::max(row,std::abs(get(pivot,j)));
            if(!(largest>64*std::numeric_limits<double>::epsilon()*row)||!std::isfinite(largest))return false;
            if(pivot!=k) {
                for(std::size_t j=k;j<=hi;++j) {
                    const double x=get(k,j),y=get(pivot,j);set(k,j,y);set(pivot,j,x);
                }
                std::swap(rhs[k],rhs[pivot]);
            }
            const double d=get(k,k);
            for(std::size_t i=k+1;i<=lo;++i) {
                const double f=get(i,k)/d;set(i,k,0.);
                if(!std::isfinite(f))return false;
                for(std::size_t j=k+1;j<=hi;++j) {
                    const double v=get(i,j)-f*get(k,j);
                    if(!std::isfinite(v))return false;
                    set(i,j,v);
                }
                rhs[i]-=f*rhs[k];if(!std::isfinite(rhs[i]))return false;
            }
        }
        for(std::size_t i=n;i-->0;) {
            for(std::size_t j=i+1;j<=std::min(n-1,i+6);++j)rhs[i]-=get(i,j)*rhs[j];
            rhs[i]/=get(i,i);if(!std::isfinite(rhs[i]))return false;
        }
        return true;
    }
};
Mesh prepare(double wave,double ni,double nt,std::span<const double> nodes,
             std::span<const KerrHelmholtz1DCell> cells,const KerrHelmholtz1DOptions& opt) {
    positive(wave);positive(ni);positive(nt);positive(opt.scaled_residual_tolerance);
    positive(opt.max_field_amplitude);positive(opt.max_relative_constitutive_shift);
    positive(opt.initial_increment);positive(opt.minimum_increment);
    if(nodes.size()<2||nodes.size()>200001||cells.size()!=nodes.size()-1||
       opt.scaled_residual_tolerance>1e-3||opt.max_field_amplitude>16.||
       opt.max_relative_constitutive_shift>1.||
       opt.initial_increment>1.||opt.minimum_increment>opt.initial_increment||
       opt.max_continuation_attempts==0||opt.max_continuation_attempts>10000||
       opt.max_newton_iterations==0||opt.max_newton_iterations>1000||
       opt.max_line_search_steps==0||opt.max_line_search_steps>100)
        throw std::invalid_argument("Invalid bounded Kerr Helmholtz options or dimensions.");
    const double k=2*std::numbers::pi/wave;positive(k);
    Mesh mesh{{},std::vector<double>(nodes.size()),cells,ni,nt};mesh.h.reserve(cells.size());
    for(std::size_t i=0;i<cells.size();++i) {
        if(!std::isfinite(nodes[i])||!std::isfinite(nodes[i+1])||
           !std::isfinite(cells[i].effective_kerr)||cells[i].effective_kerr<0.)
            throw std::invalid_argument("Kerr Helmholtz requires finite mesh and nonnegative effective coefficient.");
        positive(cells[i].linear_relative_permittivity);
        const double h=k*(nodes[i+1]-nodes[i]);positive(h);
        // Strict finite matrix entries and physically resolved reference
        // mesh; no claim for arbitrarily high contrast/under-resolved cells.
        if(h<1e-7||h*std::sqrt(cells[i].linear_relative_permittivity*(1+opt.max_relative_constitutive_shift))>1.)
            throw std::invalid_argument("Kerr Helmholtz mesh outside bounded nondimensional resolution.");
        mesh.h.push_back(h);mesh.weight[i]+=h/2.;mesh.weight[i+1]+=h/2.;
    }
    mesh.weight.front()=std::max(mesh.weight.front(),1.);
    mesh.weight.back()=std::max(mesh.weight.back(),1.);
    return mesh;
}
struct Audit {double field{},shift{};bool finite{true};};
Audit audit(const Mesh& m,const Field& E,double fraction) {
    Audit a;
    for(const auto z:E) {
        if(!finite(z)){a.finite=false;return a;}
        a.field=std::max(a.field,std::abs(z));
    }
    // For P1 interpolation, |E| is convex along a cell; maximum at endpoint.
    for(std::size_t i=0;i<m.cells.size();++i) {
        const double v=fraction==0.?0.:
            (fraction*m.cells[i].effective_kerr)*std::max(std::norm(E[i]),std::norm(E[i+1]))/m.cells[i].linear_relative_permittivity;
        if(!std::isfinite(v)){a.finite=false;return a;}
        a.shift=std::max(a.shift,v);
    }
    return a;
}
bool admissible(const Audit& a,const KerrHelmholtz1DOptions& opt) {
    return a.finite&&a.field<=opt.max_field_amplitude&&a.shift<=opt.max_relative_constitutive_shift;
}
void block(Band* j,std::size_t i,std::size_t k,double xx,double xy,double yx,double yy) {
    if(!j)return;
    j->add(2*i,2*k,xx);j->add(2*i,2*k+1,xy);
    j->add(2*i+1,2*k,yx);j->add(2*i+1,2*k+1,yy);
}
struct Evaluation {
    Field residual;
    double norm{};
};
// Exact three-point Gauss rule on [0,1], integrates degree four cubic
// weak term and its derivative. Dimensionless coordinate s=k0*x.
Evaluation evaluate(const Mesh& m,const Field& E,double fraction,Band* jacobian=nullptr) {
    Evaluation out{Field(E.size()),0.};
    constexpr double x=.38729833462074168852;
    constexpr std::array<double,3> t{.5-x,.5,.5+x},w{5./18.,4./9.,5./18.};
    for(std::size_t c=0;c<m.cells.size();++c) {
        const double h=m.h[c],eps=m.cells[c].linear_relative_permittivity,chi=fraction*m.cells[c].effective_kerr;
        const Complex diff=(E[c]-E[c+1])/h;
        out.residual[c]+=diff;out.residual[c+1]-=diff;
        for(unsigned a=0;a<2;++a)for(unsigned b=0;b<2;++b) {
            const double stiff=(a==b?1.:-1.)/h;
            block(jacobian,c+a,c+b,stiff,0.,0.,stiff);
        }
        for(unsigned q=0;q<3;++q) {
            const std::array<double,2> N{1-t[q],t[q]};
            const Complex z=N[0]*E[c]+N[1]*E[c+1];
            const double u=z.real(),v=z.imag(),ww=w[q]*h;
            const double k=eps+chi*(u*u+v*v);
            const double xx=k+2*chi*u*u,yy=k+2*chi*v*v,xy=2*chi*u*v;
            for(unsigned a=0;a<2;++a) {
                out.residual[c+a]-=(ww*N[a]*k)*z;
                for(unsigned b=0;b<2;++b) {
                    const double f=-ww*N[a]*N[b];
                    block(jacobian,c+a,c+b,f*xx,f*xy,f*xy,f*yy);
                }
            }
        }
    }
    out.residual.front()-=I*m.ni*E.front()-2.*I*m.ni;
    out.residual.back()-=I*m.nt*E.back();
    block(jacobian,0,0,0.,m.ni,-m.ni,0.);
    block(jacobian,E.size()-1,E.size()-1,0.,m.nt,-m.nt,0.);
    for(std::size_t j=0;j<E.size();++j) {
        if(!finite(out.residual[j])){out.norm=std::numeric_limits<double>::infinity();return out;}
        out.norm=std::max(out.norm,std::abs(out.residual[j])/m.weight[j]);
    }
    return out;
}
bool converged(double norm,const Audit& a,const KerrHelmholtz1DOptions& opt) {
    return std::isfinite(norm)&&norm<=opt.scaled_residual_tolerance*(1.+a.field);
}
KerrHelmholtz1DStage stage(const Mesh& m,Field& E,double fraction,const KerrHelmholtz1DOptions& opt) {
    KerrHelmholtz1DStage s;s.attempted_fraction=fraction;
    auto info=audit(m,E,fraction);
    auto current=evaluate(m,E,fraction);
    s.initial_residual=s.final_residual=current.norm;
    if(!admissible(info,opt)){s.status=KerrHelmholtz1DStageStatus::ConstitutiveBound;return s;}
    for(unsigned k=0;k<=opt.max_newton_iterations;++k) {
        if(converged(current.norm,info,opt)){s.status=KerrHelmholtz1DStageStatus::Converged;return s;}
        if(k==opt.max_newton_iterations)break;
        Band J(2*E.size());auto f=evaluate(m,E,fraction,&J);
        std::vector<double> delta(2*E.size());
        for(std::size_t i=0;i<E.size();++i) {
            delta[2*i]=-f.residual[i].real();delta[2*i+1]=-f.residual[i].imag();
        }
        if(!J.solve(delta)){s.status=KerrHelmholtz1DStageStatus::SingularJacobian;return s;}
        double alpha=1.;bool accepted=false;
        for(unsigned j=0;j<opt.max_line_search_steps;++j,alpha*=.5) {
            ++s.line_search_evaluations;
            Field trial(E.size());
            for(std::size_t i=0;i<E.size();++i)
                trial[i]=E[i]+alpha*Complex{delta[2*i],delta[2*i+1]};
            const auto bound=audit(m,trial,fraction);
            if(!admissible(bound,opt))continue;
            auto evaluation=evaluate(m,trial,fraction);
            if(std::isfinite(evaluation.norm)&&
                (evaluation.norm<=(1.-1e-4*alpha)*current.norm||converged(evaluation.norm,bound,opt))) {
                E=std::move(trial);current=std::move(evaluation);info=bound;
                ++s.newton_iterations;s.final_residual=current.norm;accepted=true;break;
            }
        }
        if(!accepted){s.status=KerrHelmholtz1DStageStatus::LineSearchFailed;return s;}
    }
    s.status=KerrHelmholtz1DStageStatus::NewtonIterationLimit;return s;
}
}
KerrHelmholtz1DResult solve_kerr_helmholtz_1d(double wave,double ni,double nt,
    std::span<const double> nodes,std::span<const KerrHelmholtz1DCell> cells,
    const KerrHelmholtz1DOptions& opt) {
    const auto m=prepare(wave,ni,nt,nodes,cells,opt);
    std::vector<Complex> eps;eps.reserve(cells.size());
    bool nonlinear=false;
    for(const auto& c:cells){eps.emplace_back(c.linear_relative_permittivity,0.);nonlinear|=c.effective_kerr!=0.;}
    auto linear=solve_helmholtz_1d(wave,ni,nt,nodes,eps);
    KerrHelmholtz1DResult out;out.electric_field=std::move(linear.electric_field);
    const auto initial=audit(m,out.electric_field,0.);
    const double nr=evaluate(m,out.electric_field,0.).norm;
    if(!admissible(initial,opt))out.status=KerrHelmholtz1DStatus::LinearBoundExceeded;
    else if(!converged(nr,initial,opt))out.status=KerrHelmholtz1DStatus::LinearResidualExceeded;
    else if(!nonlinear){out.accepted_fraction=1.;out.status=KerrHelmholtz1DStatus::Converged;}
    else {
        double inc=opt.initial_increment;
        out.status=KerrHelmholtz1DStatus::ContinuationLimit;
        for(unsigned k=0;k<opt.max_continuation_attempts;++k) {
            const double target=std::min(1.,out.accepted_fraction+inc);
            if(!(target>out.accepted_fraction)){out.status=KerrHelmholtz1DStatus::IncrementUnderflow;break;}
            Field trial=out.electric_field;
            auto result=stage(m,trial,target,opt);
            out.attempts.push_back(result);
            if(result.status==KerrHelmholtz1DStageStatus::Converged) {
                out.electric_field=std::move(trial);out.accepted_fraction=target;
                if(target==1.){out.status=KerrHelmholtz1DStatus::Converged;break;}
                inc=std::min(1.-target,inc*1.5);
            } else {
                inc*=.5;
                if(inc<opt.minimum_increment){out.status=KerrHelmholtz1DStatus::IncrementUnderflow;break;}
            }
        }
    }
    const auto last=audit(m,out.electric_field,out.accepted_fraction);
    out.maximum_field_amplitude=last.field;out.maximum_relative_constitutive_shift=last.shift;
    out.scaled_residual=evaluate(m,out.electric_field,out.accepted_fraction).norm;
    out.reflectance=std::norm(out.electric_field.front()-1.);
    out.transmittance=(nt/ni)*std::norm(out.electric_field.back());
    out.power_balance_residual=1.-out.reflectance-out.transmittance;
    if(!std::isfinite(out.power_balance_residual))throw std::overflow_error("Kerr Helmholtz power balance nonfinite.");
    return out;
}
namespace {
using DVec=std::vector<double>;
double metric_dot(const DVec&a,const DVec&b){
    const std::size_t n=(a.size()-1)/2;long double r=0.;
    for(std::size_t i=0;i+1<a.size();++i)r+=static_cast<long double>(a[i])*b[i]/n;
    r+=static_cast<long double>(a.back())*b.back();return static_cast<double>(r);
}
double metric_norm(const DVec&x){return std::sqrt(metric_dot(x,x));}
DVec pack(const Field&e,double fraction){
    DVec x(2*e.size()+1);for(std::size_t i=0;i<e.size();++i){x[2*i]=e[i].real();x[2*i+1]=e[i].imag();}
    x.back()=fraction;return x;
}
Field unpack(const DVec&x){
    Field e((x.size()-1)/2);for(std::size_t i=0;i<e.size();++i)e[i]={x[2*i],x[2*i+1]};return e;
}
DVec difference(const DVec&a,const DVec&b){DVec q=a;for(std::size_t i=0;i<q.size();++i)q[i]-=b[i];return q;}
// Exact coefficient derivative of cubic Galerkin residual, integrated
// separately rather than subtracting close residual evaluations.
Field fraction_derivative(const Mesh&m,const Field& e){
    Field r(e.size());constexpr double g=.38729833462074168852;
    constexpr std::array<double,3> t{.5-g,.5,.5+g},w{5./18.,4./9.,5./18.};
    for(std::size_t c=0;c<m.cells.size();++c)for(unsigned q=0;q<3;++q){
        const double a=1-t[q],b=t[q];const auto z=a*e[c]+b*e[c+1];
        const auto v=-(w[q]*m.h[c]*m.cells[c].effective_kerr*std::norm(z))*z;
        r[c]+=a*v;r[c+1]+=b*v;
    }return r;
}
// Bounded dense scaled partial pivot LU for the full bordered Jacobian.
// Unlike J^-1 Schur methods it does not require the unbordered J invertible.
class DenseLU {
    std::size_t n_;
    DVec a_;
    std::vector<std::size_t> piv_;
public:
    double min_pivot{1.},norm_inf{};
    DenseLU(std::size_t n,DVec a):n_(n),a_(std::move(a)),piv_(n){}
    bool factor(){
        DVec scales(n_);
        for(std::size_t i=0;i<n_;++i){double sum=0.;for(std::size_t j=0;j<n_;++j){
            const double v=std::abs(a_[i*n_+j]);if(!std::isfinite(v))return false;
            scales[i]=std::max(scales[i],v);sum+=v;
        }if(!(scales[i]>0.)||!std::isfinite(sum))return false;norm_inf=std::max(norm_inf,sum);}
        for(std::size_t k=0;k<n_;++k){
            std::size_t p=k;double best=0.;
            for(std::size_t i=k;i<n_;++i){const double r=std::abs(a_[i*n_+k])/scales[i];if(r>best){best=r;p=i;}}
            if(!(best>64*std::numeric_limits<double>::epsilon())||!std::isfinite(best))return false;
            min_pivot=std::min(min_pivot,best);piv_[k]=p;
            if(p!=k){for(std::size_t j=0;j<n_;++j)std::swap(a_[k*n_+j],a_[p*n_+j]);std::swap(scales[k],scales[p]);}
            for(std::size_t i=k+1;i<n_;++i){
                const double f=a_[i*n_+k]/a_[k*n_+k];a_[i*n_+k]=f;if(!std::isfinite(f))return false;
                for(std::size_t j=k+1;j<n_;++j)a_[i*n_+j]-=f*a_[k*n_+j];
            }
        }return true;
    }
    bool solve(DVec&b)const{
        for(std::size_t k=0;k<n_;++k)if(piv_[k]!=k)std::swap(b[k],b[piv_[k]]);
        for(std::size_t i=0;i<n_;++i)for(std::size_t j=0;j<i;++j)b[i]-=a_[i*n_+j]*b[j];
        for(std::size_t i=n_;i-->0;){for(std::size_t j=i+1;j<n_;++j)b[i]-=a_[i*n_+j]*b[j];b[i]/=a_[i*n_+i];if(!std::isfinite(b[i]))return false;}
        return true;
    }
    double condition_inf()const{
        DVec sums(n_);for(std::size_t j=0;j<n_;++j){DVec b(n_);b[j]=1.;if(!solve(b))return std::numeric_limits<double>::infinity();
            for(std::size_t i=0;i<n_;++i)sums[i]+=std::abs(b[i]);}
        return norm_inf*(*std::max_element(sums.begin(),sums.end()));
    }
};
DVec augmented(const Mesh&m,const Field&e,double fraction,const DVec&normal){
    const std::size_t N=e.size(),n=2*N+1;const double scale=std::sqrt(static_cast<double>(N));
    Band J(2*N);(void)evaluate(m,e,fraction,&J);const auto f=fraction_derivative(m,e);
    // Work in y=E/sqrt(N), lambda coordinates. Residual rows use
    // existing nodal measure scaling; last row is arc metric normal.
    DVec a(n*n);
    for(std::size_t i=0;i+1<n;++i){
        for(std::size_t j=(i>3?i-3:0);j<std::min(n-1,i+4);++j)a[i*n+j]=J.get(i,j)*scale/m.weight[i/2];
        a[i*n+n-1]=(i%2?f[i/2].imag():f[i/2].real())/m.weight[i/2];
    }
    for(std::size_t j=0;j+1<n;++j)a[(n-1)*n+j]=normal[j]/scale;
    a[n*n-1]=normal.back();return a;
}
bool tangent(const Mesh&m,const DVec&x,const DVec&normal,const KerrHelmholtzBranchOptions1D&o,
             DVec&direction,KerrHelmholtzBranchPoint1D&point){
    const auto e=unpack(x);const std::size_t n=x.size();const double scale=std::sqrt(static_cast<double>(e.size()));
    const auto matrix=augmented(m,e,x.back(),normal);DenseLU lu(n,matrix);
    if(!lu.factor())return false;
    DVec t(n);t.back()=1.;if(!lu.solve(t))return false;
    point.augmented_min_scaled_pivot=lu.min_pivot;
    if(o.compute_condition_estimate){point.augmented_condition_inf_estimate=lu.condition_inf();if(!std::isfinite(point.augmented_condition_inf_estimate))return false;}
    for(std::size_t i=0;i+1<n;++i)t[i]*=scale;
    const double norm=metric_norm(t);if(!(norm>0.)||!std::isfinite(norm))return false;
    for(auto&v:t)v/=norm;
    if(metric_dot(normal,t)<0.)for(auto&v:t)v=-v;
    double defect=0.;
    for(std::size_t i=0;i+1<n;++i){long double a=0.,s=0.;
        for(std::size_t j=0;j<n;++j){const long double v=static_cast<long double>(matrix[i*n+j])*t[j]/(j+1<n?scale:1.);a+=v;s+=std::abs(v);}
        defect=std::max(defect,static_cast<double>(std::abs(a)/std::max(s,1e-300L)));
    }
    direction=t;point.arclength_field_tangent=unpack(t);point.arclength_parameter_tangent=t.back();point.tangent_defect=defect;
    return std::isfinite(defect);
}
bool branch_admissible(const Mesh&m,const DVec&x,const KerrHelmholtzBranchOptions1D&o){
    return std::isfinite(x.back())&&x.back()>=0.&&x.back()<=1.&&admissible(audit(m,unpack(x),x.back()),o.bounds);
}
KerrHelmholtzBranchPoint1D branch_point(const Mesh&m,const DVec&x){
    KerrHelmholtzBranchPoint1D p;p.electric_field=unpack(x);p.fraction=x.back();const auto a=audit(m,p.electric_field,p.fraction);
    p.maximum_field_amplitude=a.field;p.maximum_relative_constitutive_shift=a.shift;p.scaled_residual=evaluate(m,p.electric_field,p.fraction).norm;return p;
}
KerrHelmholtzBranchStepStatus1D correct(const Mesh&m,const DVec&pred,const DVec&normal,double ds,
    const KerrHelmholtzBranchOptions1D&o,DVec&x,KerrHelmholtzBranchPoint1D&p){
    x=pred;if(!branch_admissible(m,x,o))return KerrHelmholtzBranchStepStatus1D::Boundary;
    const std::size_t n=x.size();const double scale=std::sqrt(static_cast<double>((n-1)/2));
    const auto merit=[&](const DVec&q){return std::max(evaluate(m,unpack(q),q.back()).norm,std::abs(metric_dot(normal,difference(q,pred))));};
    unsigned steps=0,lines=0;const double tol=o.bounds.scaled_residual_tolerance;
    for(unsigned k=0;k<=o.bounds.max_newton_iterations;++k){
        const auto e=unpack(x);const auto eval=evaluate(m,e,x.back());const auto a=audit(m,e,x.back());
        const double arc=metric_dot(normal,difference(x,pred)),score=std::max(eval.norm,std::abs(arc));
        if(converged(eval.norm,a,o.bounds)&&std::abs(arc)<=tol){
            p=branch_point(m,x);p.arc_constraint_defect=std::abs(arc);p.predictor_correction_rms=metric_norm(difference(x,pred));
            p.accepted_arclength=ds;p.newton_iterations=steps;p.line_search_evaluations=lines;
            return KerrHelmholtzBranchStepStatus1D::Accepted;
        }
        if(k==o.bounds.max_newton_iterations)break;
        DenseLU lu(n,augmented(m,e,x.back(),normal));DVec delta(n);delta.back()=-arc;
        for(std::size_t i=0;i<e.size();++i){delta[2*i]=-eval.residual[i].real()/m.weight[i];delta[2*i+1]=-eval.residual[i].imag()/m.weight[i];}
        if(!lu.factor()||!lu.solve(delta))return KerrHelmholtzBranchStepStatus1D::AugmentedJacobianFailure;
        for(std::size_t i=0;i+1<n;++i)delta[i]*=scale;
        bool accepted=false,local=false,within=false;double alpha=1.;
        for(unsigned l=0;l<o.bounds.max_line_search_steps;++l,alpha*=.5){
            ++lines;DVec t=x;for(std::size_t i=0;i<n;++i)t[i]+=alpha*delta[i];
            if(metric_norm(difference(t,pred))>ds){continue;}local=true;
            if(!branch_admissible(m,t,o))continue;
            within=true;
            const double trial=merit(t);
            if(std::isfinite(trial)&&(trial<=(1.-1e-4*alpha)*score||trial<=tol)){
                x=std::move(t);++steps;accepted=true;break;
            }
        }
        if(!accepted)return !local?KerrHelmholtzBranchStepStatus1D::LocalityFailure:
            (!within?KerrHelmholtzBranchStepStatus1D::Boundary:KerrHelmholtzBranchStepStatus1D::LineSearchFailure);
    }
    return KerrHelmholtzBranchStepStatus1D::CorrectorLimit;
}
}
KerrHelmholtzBranchResult1D trace_kerr_helmholtz_branch_1d(double wave,double ni,double nt,
    std::span<const double> nodes,std::span<const KerrHelmholtz1DCell> cells,const KerrHelmholtzBranchOptions1D&o){
    if(nodes.size()>129||!(o.minimum_arclength>0.)||!std::isfinite(o.minimum_arclength)||
       !(o.initial_arclength>=o.minimum_arclength)||!std::isfinite(o.initial_arclength)||
       !(o.maximum_arclength>=o.initial_arclength)||o.maximum_arclength>.5||
       o.maximum_points==0||o.maximum_points>300||o.maximum_attempts==0||o.maximum_attempts>2000)
        throw std::invalid_argument("Invalid bounded Kerr branch options");
    const auto m=prepare(wave,ni,nt,nodes,cells,o.bounds);
    std::vector<Complex> eps;for(const auto&c:cells)eps.emplace_back(c.linear_relative_permittivity,0.);
    auto linear=solve_helmholtz_1d(wave,ni,nt,nodes,eps);
    auto x=pack(linear.electric_field,0.);KerrHelmholtzBranchResult1D out;
    auto p=branch_point(m,x);
    if(!branch_admissible(m,x,o)||!converged(p.scaled_residual,audit(m,p.electric_field,0.),o.bounds)){
        out.status=KerrHelmholtzBranchStatus1D::InitialPointFailed;return out;}
    DVec normal(x.size());normal.back()=1.;DVec t;
    if(!tangent(m,x,normal,o,t,p)){out.status=KerrHelmholtzBranchStatus1D::TangentFailure;return out;}
    out.points.push_back(std::move(p));double ds=o.initial_arclength;
    out.status=KerrHelmholtzBranchStatus1D::AttemptLimit;
    for(unsigned attempt=0;attempt<o.maximum_attempts;++attempt){
        if(out.points.size()>=o.maximum_points){out.status=KerrHelmholtzBranchStatus1D::PointLimit;break;}
        DVec pred=x;for(std::size_t i=0;i<pred.size();++i)pred[i]+=ds*t[i];
        DVec trial;KerrHelmholtzBranchPoint1D q;
        const auto status=correct(m,pred,t,ds,o,trial,q);out.attempts.push_back({ds,pred.back(),status});
        if(status==KerrHelmholtzBranchStepStatus1D::Accepted){
            DVec next_t;
            if(!tangent(m,trial,t,o,next_t,q)){out.attempts.back().status=KerrHelmholtzBranchStepStatus1D::AugmentedJacobianFailure;out.status=KerrHelmholtzBranchStatus1D::TangentFailure;break;}
            if(t.back()*next_t.back()<0.)++out.parameter_tangent_sign_changes;
            out.points.push_back(std::move(q));x=std::move(trial);t=std::move(next_t);
            const auto it=out.points.back().newton_iterations;
            ds=std::min(o.maximum_arclength,ds*(it<=4?1.25:1.));
        }else{
            ds*=.5;if(ds<o.minimum_arclength){
                out.status=status==KerrHelmholtzBranchStepStatus1D::Boundary?
                    KerrHelmholtzBranchStatus1D::ParameterOrConstitutiveBoundary:KerrHelmholtzBranchStatus1D::StepUnderflow;
                break;
            }
        }
    }
    return out;
}
} // namespace toxal::optics
