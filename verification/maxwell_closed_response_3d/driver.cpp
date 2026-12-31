#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include "toxal/fem/simplex_quadrature.hpp"
#include <numbers>
#include <cmath>
#include <iostream>
#include <chrono>
#include <iomanip>
using namespace toxal::physics;
using C=std::complex<double>;
int main(int argc,char**){
 std::cout<<std::setprecision(17);
 const double L=1e-6,lambda=2*std::numbers::pi*std::numbers::pi/(L*L);
 int sid=0;
 for(int n:{2,3,4,5,6}){
  auto start=std::chrono::steady_clock::now();
  auto mesh=toxal::fem::make_box_mesh_3d(0,L,0,L,0,L,n,n,n).mesh;
  ClosedMaxwellResponse3D p(mesh,std::vector<MaxwellCellMaterial3D>(mesh.elements.size(),{{2.,0.},1.}));
  double assembly=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  const auto& a=p.matrices();std::vector<C> F(a.edges.size());
  // Smooth mathematical forcing fixture. Uses existing degree-three simplex
  // quadrature; not proposed as a new production spatial-source API.
  for(size_t i=0;i<mesh.elements.size();i++){
   auto cell=toxal::fem::make_nedelec_tetrahedron_3d(mesh,i);
   for(auto q:toxal::fem::tetrahedron_degree_three_quadrature){
    double x=0,y=0;for(size_t j=0;j<4;j++){auto v=mesh.nodes[mesh.elements[i][j]];x+=q.shape[j]*v.x;y+=q.shape[j]*v.y;}
    double f=lambda*std::sin(std::numbers::pi*x/L)*std::sin(std::numbers::pi*y/L);
    auto w=toxal::fem::evaluate_nedelec_basis_3d(cell,q.shape[1],q.shape[2],q.shape[3]);
    for(size_t j=0;j<6;j++){auto idx=std::lower_bound(a.edges.begin(),a.edges.end(),cell.edges[j])-a.edges.begin();F[idx]+=6*cell.volume*q.weight*f*w[j][2];}
   }
  }
  if(argc==1){
   std::cout<<"R,"<<n<<","<<L<<","<<mesh.nodes.size()<<","<<mesh.elements.size()<<","<<a.edges.size()<<","<<a.free_edges.size()<<"\n";
   for(size_t i=0;i<mesh.nodes.size();i++){auto z=mesh.nodes[i];std::cout<<"N,"<<n<<","<<i<<","<<z.x<<","<<z.y<<","<<z.z<<"\n";}
   for(size_t i=0;i<mesh.elements.size();i++){auto t=mesh.elements[i];std::cout<<"T,"<<n<<","<<i;for(auto z:t)std::cout<<","<<z;std::cout<<"\n";}
   for(size_t i=0;i<a.edges.size();i++)std::cout<<"E,"<<n<<","<<i<<","<<a.edges[i][0]<<","<<a.edges[i][1]<<","<<F[i].real()<<","<<F[i].imag()<<"\n";
   for(size_t i=0;i<a.free_edges.size();i++)std::cout<<"I,"<<n<<","<<i<<","<<a.free_edges[i]<<"\n";
   a.stiffness.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"K,"<<n<<","<<i<<","<<j<<","<<v<<"\n";});
   a.mass.for_each_nonzero([&](size_t i,size_t j,double v){std::cout<<"M,"<<n<<","<<i<<","<<j<<","<<v<<"\n";});
  }
  auto run=[&](double ratio,double tau,size_t maxit,size_t restart){
   toxal::linalg::GmresOptions o;o.restart=restart;o.solver.max_iterations=maxit;o.solver.relative_tolerance=1e-8;o.solver.absolute_tolerance=0;
   const double k=std::sqrt(lambda/2)*ratio;
   auto t=std::chrono::steady_clock::now();auto r=p.solve({k,tau},F,o);
   double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
   if(argc>1){std::cout<<sid++<<","<<n<<","<<a.free_edges.size()<<","<<r.field.diagnostics.iterations<<","<<assembly<<","<<elapsed<<"\n";return;}
   std::cout<<"S,"<<n<<","<<sid<<","<<ratio<<","<<tau<<","<<k<<","<<maxit<<","<<restart<<","<<r.converged_original<<","<<r.field.diagnostics.iterations<<","<<r.original_relative_residual<<","<<r.power.source_power<<","<<r.power.operator_absorbed_power<<","<<r.power.cell_absorbed_power<<","<<r.power.relative_power_imbalance<<","<<r.power.relative_operator_cell_mismatch<<","<<r.minimum_complex_diagonal_magnitude<<","<<r.maximum_complex_diagonal_magnitude<<","<<r.mass_loss_coefficient<<"\n";
   for(size_t i=0;i<r.field.edge_field.size();i++)std::cout<<"V,"<<n<<","<<sid<<","<<i<<","<<r.field.edge_field[i].real()<<","<<r.field.edge_field[i].imag()<<"\n";
   sid++;
  };
  for(double ratio:{.8,1.,1.2})run(ratio,.2,2500,320);
  if(n==3)for(double tau:{.05,.1,.4})run(1.,tau,2500,320);
  if(n==6)run(1.,.2,1,1);
 }
}
