#include "toxal/physics/optical_radial_helmholtz.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;using C=std::complex<double>;
void req(bool b,const char*s){if(!b)throw std::runtime_error(s);}
std::vector<double> grid(double a,double b,unsigned n){std::vector<double>x(n+1);for(unsigned i=0;i<=n;++i)x[i]=a+(b-a)*i/n;return x;}
C H(unsigned m,double x){return {std::cyl_bessel_j(static_cast<double>(m),x),std::cyl_neumann(static_cast<double>(m),x)};}
double err(unsigned m,unsigned n){
 auto x=grid(2,10,n);auto r=solve_radial_helmholtz(x,m);double s=0;
 for(unsigned i=0;i<=n;++i)s=std::max(s,std::abs(r.scalar_field[i]-H(m,x[i])/H(m,x[0])));
 req(r.analytic_boundary_reflection==C{}&&r.outer_flux>0&&r.relative_free_residual<1e-14&&r.relative_flux_balance<1e-9,"outgoing/flux audit");
 return s;
}
int main(){try{
 for(unsigned m:{0u,2u,5u}){
  double e1=err(m,64),e2=err(m,128),e3=err(m,256);req(e2<e1*.32&&e3<e2*.32,"second-order radial convergence");
 }
 auto x=grid(2,20,512);for(unsigned m:{0u,3u,8u}){
  auto a=solve_radial_helmholtz(x,m,RadialRadiationBoundary::Sommerfeld),b=solve_radial_helmholtz(x,m,RadialRadiationBoundary::CurvatureCorrected),c=solve_radial_helmholtz(x,m,RadialRadiationBoundary::AngularAsymptotic);
  req(std::abs(c.analytic_boundary_reflection)<std::abs(b.analytic_boundary_reflection)&&std::abs(c.analytic_boundary_reflection)<std::abs(a.analytic_boundary_reflection),"angular correction reflection");
  req(c.outer_flux>0&&c.relative_free_residual<1e-14,"passive approximated boundary");
 }
 auto pivot=solve_radial_helmholtz(grid(2,8,4),0);
 req(pivot.pivot_row_swaps>0&&pivot.relative_free_residual<1e-14,"actual adjacent row-pivot branch");
 bool bad=false;try{(void)solve_radial_helmholtz(grid(1,3,5),3,RadialRadiationBoundary::AngularAsymptotic);}catch(const std::invalid_argument&){bad=true;}req(bad,"asymptotic domain");
 bad=false;try{(void)solve_radial_helmholtz(std::vector<double>{1,1,2},0);}catch(const std::invalid_argument&){bad=true;}req(bad,"mesh rejection");
 bad=false;try{(void)solve_radial_helmholtz(x,33);}catch(const std::invalid_argument&){bad=true;}req(bad,"mode limit");
 // Exact outgoing derivative in a near-evanescent high angular mode:
 // the Wronskian imaginary part remains positive, no direct-quotient loss.
 auto high=solve_radial_helmholtz(grid(.5,2.,128),16);
 req(high.outer_log_derivative.imag()>0&&std::isfinite(high.outer_flux),"Wronskian positive flux");
 std::cout<<"Radial scalar convergence, passive boundary, Wronskian and invalid controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
