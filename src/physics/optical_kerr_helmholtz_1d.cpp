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
} // namespace toxal::optics
