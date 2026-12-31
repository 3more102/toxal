#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
using namespace toxal::physics;using C=std::complex<double>;
int main(){
 auto mesh=toxal::fem::make_box_mesh_3d(0,1,0,1,0,1,1,1,1).mesh;
 ClosedMaxwellResponse3D m(mesh,std::vector<MaxwellCellMaterial3D>(mesh.elements.size(),{{2.,0.},1.}));
 const auto&a=m.matrices();size_t i=a.free_edges[0];double K=a.stiffness.at(0,0),M=a.mass.at(0,0);
 std::cout<<std::setprecision(17)<<"K,M,k,tau,b_re,b_im,x_re,x_im,rn,dual_upper,dual_lower,coef_bound,m_bound,km_bound\n";
 for(double tau:{1e-12,1e-10,1e-8,1e-6,1e-4,1e-2})for(double ratio:{.8,1.,1.2}){
  double k=std::sqrt(K/M)*ratio;std::vector<C> load(a.edges.size()),trial(a.edges.size());C u={.7,.3};
  load[i]=C(K-k*k*M,-tau*k*k*M)*u;trial[i]=u+C(.02,.01);
  auto a0=m.audit_error_bound({k,tau},load,trial,{10});
  std::cout<<K<<','<<M<<','<<k<<','<<tau<<','<<load[i].real()<<','<<load[i].imag()<<','<<trial[i].real()<<','<<trial[i].imag()<<','<<a0.residual_euclidean<<','<<a0.residual_mass_dual_upper<<','<<a0.residual_mass_dual_lower<<','<<a0.coefficient_error_upper<<','<<a0.weighted_electric_l2_error_upper<<','<<a0.weighted_curl_plus_mass_error_upper<<'\n';
 }
}
