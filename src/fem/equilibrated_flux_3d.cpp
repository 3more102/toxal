#include "toxal/fem/equilibrated_flux_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <set>
#include <stdexcept>
#include <limits>
namespace toxal::fem {
namespace {
using W=long double;using V=std::array<W,3>;
V vec(Point3D p){return {p.x,p.y,p.z};}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V scale(V a,W x){return {a[0]*x,a[1]*x,a[2]*x};}
W dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
W norm(V a){return std::hypot(a[0],a[1],a[2]);}
double narrow(W x){auto y=static_cast<double>(x);if(!std::isfinite(y))throw std::overflow_error("Equilibrated flux numerical range.");return y;}
Point3D point(V x){return {narrow(x[0]),narrow(x[1]),narrow(x[2])};}
bool pos(double x){return std::isfinite(x)&&x>0.;}
bool nn(double x){return std::isfinite(x)&&x>=0.;}
struct Owner{std::size_t cell,opposite;};
struct Face{std::vector<Owner> owners;V normal{};W area{},conductance{},preliminary{},flux{};bool dirichlet{};};
}
EquilibratedFluxResult3D reconstruct_equilibrated_flux_3d(const TetrahedralMesh3D&mesh,std::span<const double> k,
 std::span<const double> f,std::span<const double> u,std::span<const BoundaryFace3D> df,const EquilibratedFluxOptions3D&o){
 mesh.validate();const auto N=mesh.elements.size();
 if(k.size()!=N||f.size()!=N||u.size()!=mesh.nodes.size()||df.empty()||
    !nn(o.absolute_balance_tolerance_W)||!nn(o.relative_balance_tolerance)||
    !std::all_of(k.begin(),k.end(),pos)||!std::all_of(f.begin(),f.end(),[](double x){return std::isfinite(x);}))
  throw std::invalid_argument("Invalid equilibrated flux inputs.");
 ScalarDiffusion3DProblem problem;problem.mesh=mesh;problem.cell_diffusivity.assign(k.begin(),k.end());
 const auto raw=evaluate_p1_tetrahedral_flux_3d(problem,u);
 std::map<BoundaryFace3D,Face> face_map;
 std::vector<V> centers(N);
 std::vector<W> volume(N),source(N);
 for(std::size_t i=0;i<N;++i){
  const auto t=mesh.elements[i];auto a=vec(mesh.nodes[t[0]]);
  V c=a;for(std::size_t j=1;j<4;++j)c=add(c,scale(sub(vec(mesh.nodes[t[j]]),a),.25L));centers[i]=c;
  volume[i]=std::abs(dot(sub(vec(mesh.nodes[t[1]]),a),cross(sub(vec(mesh.nodes[t[2]]),a),sub(vec(mesh.nodes[t[3]]),a))))/6;
  if(!(volume[i]>0.)||!std::isfinite(volume[i]))throw std::invalid_argument("Invalid equilibrated tetra volume.");
  source[i]=volume[i]*f[i];
  for(std::size_t j=0;j<4;++j){BoundaryFace3D face{};unsigned l=0;for(unsigned q=0;q<4;++q)if(q!=j)face[l++]=t[q];std::sort(face.begin(),face.end());face_map[face].owners.push_back({i,j});}
 }
 std::set<BoundaryFace3D> declared;
 for(auto face:df){std::sort(face.begin(),face.end());auto it=face_map.find(face);if(it==face_map.end()||it->second.owners.size()!=1||!declared.insert(face).second)throw std::invalid_argument("Invalid or duplicate equilibrated Dirichlet face.");it->second.dirichlet=true;}
 EquilibratedFluxResult3D out;std::vector<Face*> faces;
 std::vector<std::vector<std::pair<std::size_t,int>>> cell_faces(N);
 std::vector<std::vector<std::pair<std::size_t,std::size_t>>> adjacent(N);
 const auto invalid=std::numeric_limits<std::size_t>::max();
 std::vector<std::size_t> root_face(N,invalid);
 std::vector<linalg::Triplet> graph;
 for(auto&[nodes,fc]:face_map){
  if(fc.owners.empty()||fc.owners.size()>2)throw std::invalid_argument("Invalid equilibrated face incidence.");
  const auto a=vec(mesh.nodes[nodes[0]]),b=vec(mesh.nodes[nodes[1]]),c=vec(mesh.nodes[nodes[2]]);
  auto n=cross(sub(b,a),sub(c,a));const auto length=norm(n);if(!(length>0.))throw std::invalid_argument("Invalid equilibrated face area.");
  const auto i=fc.owners[0].cell;
  if(dot(n,sub(vec(mesh.nodes[mesh.elements[i][fc.owners[0].opposite]]),a))>0)n=scale(n,-1.);
  fc.normal=scale(n,1./length);fc.area=length/2;
  const auto first=dot(vec(raw[i].flux),fc.normal)*fc.area;
  W second=0.;std::optional<std::size_t> other;
  const auto id=faces.size();faces.push_back(&fc);cell_faces[i].push_back({id,1});
  if(fc.owners.size()==2){
   const auto j=fc.owners[1].cell;other=j;cell_faces[j].push_back({id,-1});
   second=dot(vec(raw[j].flux),fc.normal)*fc.area;
   const W harmonic=2.L/(1.L/k[i]+1.L/k[j]);
   const auto distance=std::abs(dot(sub(centers[j],centers[i]),fc.normal));
   if(!(distance>0.))throw std::invalid_argument("Invalid equilibrated adjacent centroid separation.");
   fc.conductance=harmonic*fc.area/distance;fc.preliminary=(first+second)/2;
   const auto jump=narrow(std::abs(first-second)/fc.area);
   out.maximum_raw_interior_jump_W_m2=std::max(out.maximum_raw_interior_jump_W_m2,jump);
   if(k[i]!=k[j])out.maximum_raw_material_jump_W_m2=std::max(out.maximum_raw_material_jump_W_m2,jump);
   const double w=narrow(fc.conductance);if(!pos(w))throw std::overflow_error("Equilibrated graph weight out of range.");
   graph.push_back({i,i,w});graph.push_back({j,j,w});graph.push_back({i,j,-w});graph.push_back({j,i,-w});
   adjacent[i].push_back({j,id});adjacent[j].push_back({i,id});
  }else if(fc.dirichlet){
   const auto distance=std::abs(dot(sub(centers[i],a),fc.normal));
   if(!(distance>0.))throw std::invalid_argument("Invalid equilibrated boundary centroid separation.");
   fc.conductance=static_cast<W>(k[i])*fc.area/distance;fc.preliminary=first;
   const double w=narrow(fc.conductance);if(!pos(w))throw std::overflow_error("Equilibrated graph weight out of range.");
   graph.push_back({i,i,w});if(root_face[i]==invalid)root_face[i]=id;
  }
  fc.flux=fc.preliminary;
  out.faces.push_back({nodes,i,other,point(fc.normal),narrow(fc.area),narrow(first),narrow(second),narrow(fc.preliminary),0.,fc.dirichlet});
 }
 // Deterministic forest rooted in cells with a declared Dirichlet face.
 std::vector<std::size_t> parent(N,invalid),parent_face(N,invalid),order;
 std::queue<std::size_t> pending;
 for(std::size_t i=0;i<N;++i)if(root_face[i]!=invalid){parent[i]=i;parent_face[i]=root_face[i];pending.push(i);}
 while(!pending.empty()){auto i=pending.front();pending.pop();order.push_back(i);for(auto[j,face]:adjacent[i])if(parent[j]==invalid){parent[j]=i;parent_face[j]=face;pending.push(j);}}
 if(order.size()!=N)throw std::invalid_argument("Equilibrated reconstruction has unanchored cell component.");
 const auto balance=[&](std::size_t i){W r=source[i];for(auto[j,sign]:cell_faces[i])r-=sign*faces[j]->flux;return r;};
 std::vector<double> rhs(N);
 for(std::size_t i=0;i<N;++i){rhs[i]=narrow(balance(i));out.maximum_preliminary_balance_W=std::max(out.maximum_preliminary_balance_W,std::abs(rhs[i]));}
 const auto A=linalg::CsrMatrix::from_triplets(N,N,graph);
 out.graph_solver=linalg::solve_conjugate_gradient(A,rhs,o.graph_solver);
 if(out.graph_solver.solution.size()!=N)throw std::runtime_error("Equilibrated graph solution unavailable.");
 for(auto fc:faces)if(fc->conductance>0.){
  W delta=out.graph_solver.solution[fc->owners[0].cell];
  if(fc->owners.size()==2)delta-=out.graph_solver.solution[fc->owners[1].cell];
  fc->flux+=fc->conductance*delta;
 }
 std::vector<W> residual(N);
 for(std::size_t i=0;i<N;++i)residual[i]=balance(i);
 for(auto it=order.rbegin();it!=order.rend();++it){
  const auto i=*it;auto fc=faces[parent_face[i]];const int sign=fc->owners[0].cell==i?1:-1;
  const auto correction=residual[i];fc->flux+=sign*correction;
  out.maximum_tree_repair_W=std::max(out.maximum_tree_repair_W,narrow(std::abs(correction)));
  if(parent[i]!=i)residual[parent[i]]+=correction;
 }
 // Narrow once, then evaluate the ACTUAL returned face field.
 for(std::size_t j=0;j<faces.size();++j){out.faces[j].equilibrated_flux_W=narrow(faces[j]->flux);faces[j]->flux=out.faces[j].equilibrated_flux_W;}
 W total=0.;out.balance_pass=true;
 for(std::size_t i=0;i<N;++i){
  W net=0.,magnitude=std::abs(source[i]);V qc{};
  for(auto[j,sign]:cell_faces[i]){
   const auto fc=faces[j];const auto owner=fc->owners[0].cell==i?fc->owners[0]:fc->owners[1];
   const auto F=sign*fc->flux;net+=F;magnitude+=std::abs(F);
   qc=add(qc,scale(sub(centers[i],vec(mesh.nodes[mesh.elements[i][owner.opposite]])),F/(3*volume[i])));
  }
  const auto defect=net-source[i];
  out.maximum_final_balance_W=std::max(out.maximum_final_balance_W,narrow(std::abs(defect)));
  out.balance_pass=out.balance_pass&&std::abs(defect)<=o.absolute_balance_tolerance_W+o.relative_balance_tolerance*magnitude;
  const auto slope=net/(3*volume[i]);W variance=0.;
  for(auto j:mesh.elements[i]){const auto d=sub(vec(mesh.nodes[j]),centers[i]);variance+=dot(d,d)/20;}
  const auto diff=sub(qc,vec(raw[i].flux));const W gap=volume[i]/k[i]*(dot(diff,diff)+slope*slope*variance);
  total+=gap;
  out.cells.push_back({point(centers[i]),point(qc),narrow(slope),narrow(source[i]),narrow(defect),narrow(gap)});
 }
 out.constitutive_gap_sqrt_W_K=narrow(std::sqrt(total));return out;
}
}
