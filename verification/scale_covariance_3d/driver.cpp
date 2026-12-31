#include "toxal/physics/maxwell_3d.hpp"
#include "toxal/physics/electrostatics_3d.hpp"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
using namespace toxal::fem;
using namespace toxal::physics;
int main() {
 std::cout<<std::setprecision(17);
 for(double L:{1e-100,1e-90,1e-80,1e-70,1e-9,1e-6,1e-3,1.,1e3,1e70,1e80,1e90,1e100}) for(int shape=0;shape<3;++shape){
  TetrahedralMesh3D mesh{{{0,0,0},{L,0,0},{shape*.125*L,L,0},{.125*L,shape*.125*L,L}},{{0,1,2,3}}};
  try {mesh.validate(); auto cell=make_nedelec_tetrahedron_3d(mesh,0);auto m=nedelec_element_matrices_3d(cell);
   for(int i=0;i<6;i++) for(int j=0;j<6;j++)std::cout<<"M,"<<L<<","<<shape<<","<<i<<","<<j<<","<<m.mass[i][j]/L<<","<<m.curl_curl[i][j]*L<<"\n";
   const std::array<MaxwellCellMaterial3D,1> materials{{{{2.,.6},1.2}}};
   auto A=assemble_maxwell_3d(mesh,materials,2.3/L,false);
   for(int i=0;i<12;i++)for(int j=0;j<12;j++)std::cout<<"A,"<<L<<","<<shape<<","<<i<<","<<j<<","<<A.real_block.at(i,j)*L<<",0\n";
  } catch(const std::exception& e){std::cout<<"E,"<<L<<","<<shape<<",0,0,0,0\n";}
 }
 for(double L:{1e-9,1e-6,1e-3,1.,1e3,1e6})for(int n:{1,2,3}){
  auto mesh=make_box_mesh_3d(0,L,0,L,0,L,n,n,n).mesh;
  toxal::linalg::SolverOptions opts;opts.absolute_tolerance=0; opts.relative_tolerance=1e-12;opts.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
  ScalarDiffusion3DProblem thermal;thermal.mesh=mesh;thermal.diffusivity=[](auto...){return 2.;};
  Electrostatics3DProblem es;es.mesh=mesh;es.permittivity=[](auto...){return 8.8541878128e-12;};
  for(size_t i=0;i<mesh.nodes.size();++i){auto p=mesh.nodes[i];if(p.x==0||p.x==L){thermal.dirichlet_constraints.push_back({i,300+20*p.x/L});es.potential_constraints.push_back({i,2*p.x/L});}}
  auto t=solve_scalar_diffusion_3d(thermal,opts);auto e=solve_electrostatics_3d(es,opts);
  double te=0,ee=0;for(size_t i=0;i<mesh.nodes.size();++i){te=std::max(te,std::abs(t.values[i]-(300+20*mesh.nodes[i].x/L)));ee=std::max(ee,std::abs(e.potential[i]-2*mesh.nodes[i].x/L));}
  using C=std::complex<double>; C eps(2,.6); double k=2.3/L;
  ComplexVector3D exact{C(1,.2)/L,C(-.3,.4)/L,C(.5,-.1)/L}, f{};
  for(int d=0;d<3;d++)f[d]=-k*k*eps*exact[d];
  auto sys=assemble_maxwell_3d(mesh,std::vector<MaxwellCellMaterial3D>(mesh.elements.size(),{eps,1.}),k,false);
  auto load=assemble_maxwell_cell_load_3d(mesh,std::vector<ComplexVector3D>(mesh.elements.size(),f),sys);
  toxal::linalg::GmresOptions go;go.solver=opts;go.solver.max_iterations=5000;
  auto s=solve_maxwell_3d(sys,load,go);double me=0;
  for(size_t i=0;i<sys.edges.size();i++){auto a=mesh.nodes[sys.edges[i][0]],b=mesh.nodes[sys.edges[i][1]];C val=exact[0]*(b.x-a.x)+exact[1]*(b.y-a.y)+exact[2]*(b.z-a.z);me=std::max(me,std::abs(s.edge_field[i]-val));}
  std::cout<<"S,"<<L<<","<<n<<","<<t.linear_solver.converged<<","<<e.linear_solver.converged<<","<<s.diagnostics.converged<<","<<te<<","<<ee<<","<<me<<","<<e.stored_energy_joules/L<<","<<t.linear_solver.iterations<<","<<e.linear_solver.iterations<<","<<s.diagnostics.iterations<<"\n";
 }
}
