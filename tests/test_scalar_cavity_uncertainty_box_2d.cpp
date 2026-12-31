#include "robust_scalar_cavity_layout_fixture.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace fixture;
static void require(bool a,const char* what){if(!a)throw std::runtime_error(what);}
int main(){try{
 auto m=mesh();auto o=options(m,0);auto e=eigen();
 auto x=std::vector<double>{.3,.6,.3};
 ScalarCavityUncertaintyBox2D b{{.8,3.2,.2},{1.3,5.,.8},1,200,1e-6};
 auto r=screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,b,e);
 require(r.endpoint_solve_attempts==2&&r.status==ScalarCavityBoxScreenStatus2D::ScreenedInsideWindow,"two corners");
 require(*r.padded_min_scaled_eigenvalue<r.minimum_eigenvalue_corner.scaled_eigenvalue&&*r.padded_max_scaled_eigenvalue>r.maximum_eigenvalue_corner.scaled_eigenvalue,"padding");
 auto q=o;q.scenarios={b.minimum,b.maximum};auto ff=evaluate_robust_scalar_cavity_layout_2d(m,x,q,e);
 require(r.minimum_eigenvalue_corner.scaled_eigenvalue==ff.scenarios[1].scaled_eigenvalue&&r.maximum_eigenvalue_corner.scaled_eigenvalue==ff.scenarios[0].scaled_eigenvalue,"exact native finite endpoints");
 b.acceptable_max_scaled_eigenvalue=r.minimum_eigenvalue_corner.scaled_eigenvalue;
 require(screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,b,e).status==ScalarCavityBoxScreenStatus2D::EndpointOutsideWindow,"outside");
 b.acceptable_max_scaled_eigenvalue=r.maximum_eigenvalue_corner.scaled_eigenvalue;
 require(screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,b,e).status==ScalarCavityBoxScreenStatus2D::GuardBand,"guard");
 auto bad=o.nominal;bad.min_relative_gap=10;
 auto u=screen_scalar_cavity_uncertainty_box_2d(m,x,bad,b,e);
 require(u.status==ScalarCavityBoxScreenStatus2D::UnresolvedEndpoint&&!u.padded_min_scaled_eigenvalue&&!u.padded_max_scaled_eigenvalue,"gap fails closed");
 auto short_eigen=e;short_eigen.max_subspace=2;
 auto failed=screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,b,short_eigen);
 require(failed.status==ScalarCavityBoxScreenStatus2D::UnresolvedEndpoint&&failed.endpoint_solve_attempts==2&&!failed.padded_min_scaled_eigenvalue&&!failed.minimum_eigenvalue_corner.diagnostic.empty(),"native truncated spectral solve fails closed");
 auto rejects=[&](auto bx){try{(void)screen_scalar_cavity_uncertainty_box_2d(m,x,o.nominal,bx,e);return false;}catch(const std::invalid_argument&){return true;}};
 auto z=b;z.minimum.high_permittivity=1.1;require(rejects(z),"crossed material intervals");
 z=b;z.maximum.realized_area_fraction=.1;require(rejects(z),"reversed area");
 z=b;z.numerical_relative_guard=0;require(rejects(z),"zero guard");
 z=b;z.minimum.low_permittivity=std::numeric_limits<double>::quiet_NaN();require(rejects(z),"nan");
 z=b;z.acceptable_max_scaled_eigenvalue=.01;require(rejects(z),"reversed window");
 for(double f:{0.,1.}){
   auto opt=o.nominal;opt.high_material_area_fraction=f;
   z=b;z.minimum.realized_area_fraction=0;z.maximum.realized_area_fraction=1;
   z.acceptable_max_scaled_eigenvalue=200;
   auto t=screen_scalar_cavity_uncertainty_box_2d(m,std::vector<double>(3,f),opt,z,e);
   require(t.status==ScalarCavityBoxScreenStatus2D::ScreenedInsideWindow&&t.minimum_eigenvalue_corner.realized_area_fraction==1&&t.maximum_eigenvalue_corner.realized_area_fraction==0,"extreme nominal and realization");
 }
 std::cout<<"Native uncertainty box v1: corner identity, statuses, bounds and input guards passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
