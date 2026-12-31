#include "toxal/physics/scalar_cavity_sensitivity_2d.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace toxal::optics;
void req(bool b,const char*m){if(!b)throw std::runtime_error(m);}
ScalarCavityProblem2D rectangle(unsigned n,double aspect=1.){
 auto box=toxal::fem::make_rectangle_mesh_2d(0,aspect*1e-6,0,1e-6,n,n);
 return {box.mesh,std::vector<double>(box.mesh.elements.size(),2.)};
}
double fd_error(const ScalarCavitySensitivity2D&a,const ScalarCavitySensitivity2D&l,const ScalarCavitySensitivity2D&r,double h){
 double err=0.,mag=0.;for(size_t i=0;i<a.projector.size();++i){
  double v=(r.projector[i]-l.projector[i])/(2*h);err=std::max(err,std::abs(v-a.projector_derivative[i]));mag=std::max(mag,std::abs(v));}
 return err/std::max(1e-8,mag);
}
int main(){try{
 auto p=rectangle(6,1.4);std::vector<double>d(p.cell_relative_permittivity.size(),.4);
 auto a=scalar_optical_cavity_sensitivity_2d(p,d,0);
 req(a.status==ScalarCavitySensitivityStatus2D::SeparatedMode&&a.separated_scaled_eigenvalue_derivative.has_value(),"separated uniform");
 req(std::abs(*a.separated_scaled_eigenvalue_derivative/a.centroid_scaled_eigenvalue+.2)<1e-10,"analytic uniform slope");
 double maxdp=0.;for(auto x:a.projector_derivative)maxdp=std::max(maxdp,std::abs(x));req(maxdp<1e-9,"uniform scaling projector zero");
 for(size_t i=0;i<a.separated_field.size();++i)req(std::abs(a.separated_field_derivative[i]+.1*a.separated_field[i])<1e-8,"analytic gauge derivative");
 req(a.separated_derivative_residual<1e-10&&a.normalization_derivative_defect<1e-10,"derivative audit");
 for(size_t i=0;i<d.size();++i)d[i]=.4*std::sin(.2*static_cast<double>(i));
 a=scalar_optical_cavity_sensitivity_2d(p,d,0);auto l=p,r=p;const double h=1e-4;
 for(size_t i=0;i<d.size();++i){l.cell_relative_permittivity[i]-=h*d[i];r.cell_relative_permittivity[i]+=h*d[i];}
 auto al=scalar_optical_cavity_sensitivity_2d(l,d,0),ar=scalar_optical_cavity_sensitivity_2d(r,d,0);
 req(fd_error(a,al,ar,h)<1e-5,"nonuniform projector finite derivative");
 req(std::abs((ar.centroid_scaled_eigenvalue-al.centroid_scaled_eigenvalue)/(2*h)-a.centroid_derivative)<1e-6,"nonuniform eigenvalue finite derivative");
 // Two identical disconnected scalar cavities produce an exactly repeated
 // pair. Signed, nonuniform profiles split it; no individual derivative.
 auto q=rectangle(4);const auto old=q.mesh;const size_t n=old.nodes.size();
 for(auto x:old.nodes){x.x+=3e-6;q.mesh.nodes.push_back(x);}for(auto t:old.elements){for(auto& x:t)x+=n;q.mesh.elements.push_back(t);}
 q.cell_relative_permittivity.resize(q.mesh.elements.size(),2.);
 d.resize(q.mesh.elements.size());for(size_t i=0;i<d.size();++i)d[i]=i<d.size()/2?.1+.2*std::sin(i):-.1+.1*std::cos(i);
 a=scalar_optical_cavity_sensitivity_2d(q,d,0);
 req(a.status==ScalarCavitySensitivityStatus2D::ClusterOnly&&a.cluster_mode_indices.size()==2&&!a.separated_scaled_eigenvalue_derivative&&a.separated_field_derivative.empty(),"repeated pair abstention");
 l=q;r=q;for(size_t i=0;i<d.size();++i){l.cell_relative_permittivity[i]-=h*d[i];r.cell_relative_permittivity[i]+=h*d[i];}
 al=scalar_optical_cavity_sensitivity_2d(l,d,0);ar=scalar_optical_cavity_sensitivity_2d(r,d,0);
 req(fd_error(a,al,ar,h)<1e-5&&a.projector_derivative_identity_defect<1e-9,"repeated cluster projector derivative");
 req(std::abs((ar.centroid_scaled_eigenvalue-al.centroid_scaled_eigenvalue)/(2*h)-a.centroid_derivative)<1e-6,"cluster centroid derivative");
 bool bad=false;try{(void)scalar_optical_cavity_sensitivity_2d(q,std::span<const double>(d.data(),d.size()-1),0);}catch(const std::invalid_argument&){bad=true;}req(bad,"derivative size reject");
 ScalarCavitySensitivityOptions2D o;o.eigen.max_sweeps=1;auto held=scalar_optical_cavity_sensitivity_2d(q,d,0,o);
 req(held.status==ScalarCavitySensitivityStatus2D::UnresolvedSpectrum&&held.projector.empty(),"nonconverged abstention");
 std::cout<<"Scalar separated sensitivity, analytic scaling, projector/centroid derivative and repeated-pair abstention controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
