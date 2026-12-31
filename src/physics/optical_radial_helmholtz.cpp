#include "toxal/physics/optical_radial_helmholtz.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;using Z=std::complex<W>;using C=std::complex<double>;
bool finite(Z z){return std::isfinite(z.real())&&std::isfinite(z.imag());}
double narrow(W x){double q=static_cast<double>(x);if(!std::isfinite(q))throw std::overflow_error("Radial Helmholtz numerical range exceeded");return q;}
C narrow(Z z){return {narrow(z.real()),narrow(z.imag())};}
struct Boundary {Z gamma,rho;};
Boundary boundary_value(W x,unsigned m,RadialRadiationBoundary b){
    // Real-axis Hankel functions with outgoing convention H_m^(1).
    const W j=std::cyl_bessel_j(static_cast<W>(m),x),y=std::cyl_neumann(static_cast<W>(m),x);
    const W jp=static_cast<W>(m)/x*j-std::cyl_bessel_j(static_cast<W>(m+1),x);
    const W yp=static_cast<W>(m)/x*y-std::cyl_neumann(static_cast<W>(m+1),x);
    const W mag=std::hypot(j,y);
    if(!(mag>0)||!std::isfinite(mag))throw std::runtime_error("Invalid radial Hankel magnitude");
    const Z unit(j/mag,y/mag);
    // Wronskian preserves positive flux in the near-evanescent regime
    // where direct complex quotient cancellation could round Im to zero.
    const Z exact((j/mag)*(jp/mag)+(y/mag)*(yp/mag),
                  (2/(std::numbers::pi_v<W>*x)/mag)/mag);
    if(!finite(exact)||!(exact.imag()>0))throw std::runtime_error("Unrepresentable outgoing Hankel derivative");
    Z g;
    switch(b){
    case RadialRadiationBoundary::ExactOutgoingHankel:return {exact,{}};
    case RadialRadiationBoundary::Sommerfeld:g={0.,1.};break;
    case RadialRadiationBoundary::CurvatureCorrected:g={-1/(2*x),1.};break;
    case RadialRadiationBoundary::AngularAsymptotic:
        if(x<std::max(4.L,2.L*m))throw std::invalid_argument("Angular asymptotic boundary outside declared radius regime");
        g={-1/(2*x),1-(4.L*m*m-1)/(8*x*x)};break;
    default:throw std::invalid_argument("Unknown radial radiation boundary");
    }
    // Ratio of outgoing/incoming Hankel magnitudes on the real axis is one.
    const Z rho=-unit*unit*(exact-g)/(std::conj(exact)-g);
    if(!finite(g)||!(g.imag()>0)||!finite(rho))throw std::runtime_error("Invalid passive radial boundary");
    return {g,rho};
}
// Tridiagonal Gaussian elimination with adjacent row pivoting; linear
// storage, including second superdiagonal entries introduced by swaps.
std::vector<Z> solve(std::vector<Z> d,std::vector<Z> lower,std::vector<Z> upper,std::vector<Z> b,std::size_t& swaps){
    auto n=d.size();std::vector<Z> u2(n);
    for(size_t i=0;i+1<n;++i){
        if(std::abs(d[i])>=std::abs(lower[i])){
            if(d[i]==Z{})throw std::runtime_error("Singular radial Helmholtz pivot");
            Z f=lower[i]/d[i];d[i+1]-=f*upper[i];b[i+1]-=f*b[i];
        }else{
            ++swaps;Z f=d[i]/lower[i];d[i]=lower[i];Z t=d[i+1];
            d[i+1]=upper[i]-f*t;upper[i]=t;
            if(i+2<n){u2[i]=upper[i+1];upper[i+1]=-f*upper[i+1];}
            t=b[i];b[i]=b[i+1];b[i+1]=t-f*b[i+1];
        }
    }
    for(size_t i=n;i-->0;){
        if(d[i]==Z{}||!finite(d[i]))throw std::runtime_error("Singular radial Helmholtz backsolve");
        if(i+1<n)b[i]-=upper[i]*b[i+1];
        if(i+2<n)b[i]-=u2[i]*b[i+2];
        b[i]/=d[i];if(!finite(b[i]))throw std::runtime_error("Nonfinite radial Helmholtz backsolve");
    }
    return b;
}
}
RadialHelmholtzResult solve_radial_helmholtz(std::span<const double> radius,unsigned m,RadialRadiationBoundary bc){
    const size_t N=radius.size();
    if(N<2||N>200001||m>32)throw std::invalid_argument("Invalid radial Helmholtz extent or mode");
    for(size_t i=0;i<N;++i)if(!std::isfinite(radius[i])||radius[i]<.25||radius[i]>10000||
       (i>0&&!(radius[i]>radius[i-1])))throw std::invalid_argument("Invalid dimensionless radial mesh");
    const Boundary boundary=boundary_value(radius.back(),m,bc);
    auto gamma=boundary.gamma;std::vector<Z> d(N),o(N-1);
    constexpr W gx[4]={-.861136311594052575223946488892810L,-.339981043584856264802665759103245L,.339981043584856264802665759103245L,.861136311594052575223946488892810L};
    constexpr W gw[4]={.347854845137453857373063949221999L,.652145154862546142626936050778001L,.652145154862546142626936050778001L,.347854845137453857373063949221999L};
    for(size_t i=0;i+1<N;++i){
        const W a=radius[i],h=static_cast<W>(radius[i+1])-a,mid=a+h/2;
        W a00=mid/h,a01=-mid/h,a11=mid/h;
        for(size_t q=0;q<4;++q){
            const W t=(1+gx[q])/2,x=a+h*t,p=1-t,w=gw[q]*h/2*(static_cast<W>(m)*m/x-x);
            a00+=w*p*p;a01+=w*p*t;a11+=w*t*t;
        }
        d[i]+=a00;d[i+1]+=a11;o[i]=a01;
    }
    d.back()-=static_cast<W>(radius.back())*gamma;
    std::vector<Z> rhs(N-1);rhs.front()=-o.front();
    std::vector<Z> reduced(d.begin()+1,d.end()),off(o.begin()+1,o.end());
    RadialHelmholtzResult out;
    const auto reduced_solution=solve(reduced,off,off,rhs,out.pivot_row_swaps);out.outer_log_derivative=narrow(gamma);out.analytic_boundary_reflection=narrow(boundary.rho);
    out.scalar_field.reserve(N);out.scalar_field.push_back({1,0});
    for(auto u:reduced_solution)out.scalar_field.push_back(narrow(u));
    const auto at=[&](size_t i){return Z(out.scalar_field[i].real(),out.scalar_field[i].imag());};
    W residual=0.,scale=0.;
    for(size_t i=1;i<N;++i){
        Z v=d[i]*at(i)+o[i-1]*at(i-1);
        W s=std::abs(d[i]*at(i))+std::abs(o[i-1]*at(i-1));
        if(i+1<N){v+=o[i]*at(i+1);s+=std::abs(o[i]*at(i+1));}
        residual=std::hypot(residual,std::abs(v));scale=std::hypot(scale,s);
    }
    out.relative_free_residual=narrow(scale>0?residual/scale:residual);
    const W input=-std::imag(d[0]+o[0]*at(1));
    const W output=static_cast<W>(radius.back())*gamma.imag()*std::norm(at(N-1));
    out.inner_flux=narrow(input);out.outer_flux=narrow(output);
    const W flux_scale=std::max(std::abs(input),std::abs(output));
    out.relative_flux_balance=narrow(flux_scale>0?std::abs(input-output)/flux_scale:0.);
    return out;
}
}
