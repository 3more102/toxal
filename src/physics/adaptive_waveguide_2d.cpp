#include "toxal/physics/adaptive_waveguide_2d.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numbers>
#include <numeric>
#include <set>
#include <stdexcept>
#include <limits>
namespace toxal::physics {
namespace {
using Edge=fem::BoundaryEdge2D;
Edge edge(std::size_t i,std::size_t j){return {std::min(i,j),std::max(i,j)};}
using Incidence=std::map<Edge,std::vector<std::size_t>>;
Incidence edges(const fem::TriangleMesh2D&m){
 Incidence out;for(std::size_t i=0;i<m.elements.size();++i){auto e=m.elements[i];for(std::size_t j=0;j<3;++j)out[edge(e[j],e[(j+1)%3])].push_back(i);}
 for(const auto&[e,c]:out)if(c.empty()||c.size()>2)throw std::invalid_argument("Invalid waveguide edge incidence.");
 return out;
}
std::vector<bool> fixed(const WaveguideModeProblem2D&p,const Incidence& ed){
 std::vector<bool>b(p.mesh.nodes.size()),f(b.size());
 for(auto&[e,c]:ed)if(c.size()==1)b[e[0]]=b[e[1]]=true;
 if(p.dirichlet_boundary_nodes.empty())return b;
 for(auto i:p.dirichlet_boundary_nodes){if(i>=b.size()||!b[i]||f[i])throw std::invalid_argument("Invalid waveguide Dirichlet node.");f[i]=true;}
 return f;
}
bool positive(double x){return std::isfinite(x)&&x>0.;}
void validate(const WaveguideModeProblem2D&p){
 p.mesh.validate();
 if(p.materials.size()!=p.mesh.elements.size()||!positive(p.vacuum_wavelength_m)||!positive(p.cladding_index)||
   (p.polarization!=WaveguidePolarization2D::TE_Ez&&p.polarization!=WaveguidePolarization2D::TM_Hz))
  throw std::invalid_argument("Invalid waveguide refinement problem.");
 for(auto m:p.materials)if(!positive(m.relative_permittivity)||!positive(m.relative_permeability))
  throw std::invalid_argument("Invalid waveguide refinement material.");
}
double narrow(long double x){double d=static_cast<double>(x);if(!std::isfinite(d))throw std::overflow_error("Waveguide indicator range exceeded.");return d;}
long double area(const fem::TriangleMesh2D&m,const fem::Triangle2D&e){
 const auto a=m.nodes[e[0]],b=m.nodes[e[1]],c=m.nodes[e[2]];
 return std::abs((static_cast<long double>(b.x)-a.x)*(static_cast<long double>(c.y)-a.y)-
  (static_cast<long double>(b.y)-a.y)*(static_cast<long double>(c.x)-a.x))/2;
}
}
WaveguideResidualIndicator2D estimate_waveguide_residual_2d(const WaveguideModeProblem2D&p,const WaveguideMode2D&m){
 validate(p);const auto ed=edges(p.mesh);const auto f=fixed(p,ed);
 if(m.scalar_field.size()!=p.mesh.nodes.size()||!positive(m.light_line_index_squared_gap))throw std::invalid_argument("Invalid waveguide mode for indicator.");
 double uscale=0.;for(std::size_t i=0;i<f.size();++i){double u=m.scalar_field[i];if(!std::isfinite(u)||(f[i]&&u!=0.))throw std::invalid_argument("Invalid waveguide field.");uscale=std::max(uscale,std::abs(u));}
 if(!(uscale>0.))throw std::invalid_argument("Zero waveguide mode.");
 const long double k=2.L*std::numbers::pi_v<long double>/p.vacuum_wavelength_m;
 const long double cl=static_cast<long double>(p.cladding_index)*p.cladding_index;
 std::vector<std::array<long double,2>> flux(p.mesh.elements.size());
 std::vector<long double> eta(p.mesh.elements.size());
 long double vtotal=0.,jtotal=0.,btotal=0.,mass=0.;
 for(std::size_t i=0;i<p.mesh.elements.size();++i){
  auto e=p.mesh.elements[i];auto a=p.mesh.nodes[e[0]],b=p.mesh.nodes[e[1]],c=p.mesh.nodes[e[2]];
  const auto x=k*(static_cast<long double>(b.x)-a.x),y=k*(static_cast<long double>(b.y)-a.y),
   z=k*(static_cast<long double>(c.x)-a.x),w=k*(static_cast<long double>(c.y)-a.y);
  const auto det=x*w-y*z,A=std::abs(det)/2;
  if(!(A>0.)||!std::isfinite(A))throw std::invalid_argument("Degenerate normalized triangle.");
  const long double h=std::max({std::hypot(x,y),std::hypot(z,w),std::hypot(x-z,y-w)});
  const long double u0=m.scalar_field[e[0]]/uscale,u1=m.scalar_field[e[1]]/uscale,u2=m.scalar_field[e[2]]/uscale;
  const auto mat=p.materials[i];const long double acoef=1.L/(p.polarization==WaveguidePolarization2D::TE_Ez?mat.relative_permeability:mat.relative_permittivity);
  flux[i]={acoef*((u1-u0)*w-(u2-u0)*y)/det,acoef*(-(u1-u0)*z+(u2-u0)*x)/det};
  const auto u2integral=A/12*((u0+u1+u2)*(u0+u1+u2)+u0*u0+u1*u1+u2*u2);
  const auto r=acoef*(static_cast<long double>(mat.relative_permittivity)*mat.relative_permeability-cl-m.light_line_index_squared_gap);
  eta[i]=h*h*r*r*u2integral;vtotal+=eta[i];mass+=acoef*u2integral;
 }
 for(auto&[e,c]:ed){
  auto a=p.mesh.nodes[e[0]],b=p.mesh.nodes[e[1]];const auto x=k*(static_cast<long double>(b.x)-a.x),y=k*(static_cast<long double>(b.y)-a.y);
  // h_e * integral of constant flux jump squared = length^2 * jump^2;
  // use the unnormalized transverse edge vector directly.
  if(c.size()==2){const auto dx=flux[c[0]][0]-flux[c[1]][0],dy=flux[c[0]][1]-flux[c[1]][1];
   const auto j=dx*y-dy*x,q=j*j;eta[c[0]]+=q/2;eta[c[1]]+=q/2;jtotal+=q;}
  else if(!(f[e[0]]&&f[e[1]])){const auto j=flux[c[0]][0]*y-flux[c[0]][1]*x,q=j*j;eta[c[0]]+=q;btotal+=q;}
 }
 if(!(mass>0.))throw std::invalid_argument("Zero waveguide weighted mass.");
 WaveguideResidualIndicator2D out;
 // Report terms for amplitude-normalized field; final indicator is invariant.
 for(auto e:eta)out.element_squared.push_back(narrow(e));
 out.volume_squared=narrow(vtotal);out.interior_jump_squared=narrow(jtotal);out.natural_boundary_squared=narrow(btotal);out.weighted_field_squared=narrow(mass);
 out.relative_indicator=narrow(std::sqrt((vtotal+jtotal+btotal)/mass));
 return out;
}
WaveguideRefinement2D refine_waveguide_cells_2d(const WaveguideModeProblem2D&p,std::span<const std::size_t> marked){
 validate(p);const auto ed=edges(p.mesh);const auto f=fixed(p,ed);
 if(marked.empty())throw std::invalid_argument("No waveguide cells marked.");
 WaveguideRefinement2D out;out.problem=p;out.problem.mesh.elements.clear();out.problem.materials.clear();
 out.coarse_node_count=p.mesh.nodes.size();
 std::set<std::size_t> seen;std::map<Edge,std::size_t> midpoint;
 for(auto i:marked){if(i>=p.mesh.elements.size()||!seen.insert(i).second)throw std::invalid_argument("Invalid marked cell.");
  auto e=p.mesh.elements[i];for(std::size_t j=0;j<3;++j)midpoint.emplace(edge(e[j],e[(j+1)%3]),0);}
 for(auto&[e,i]:midpoint){
  auto a=p.mesh.nodes[e[0]],b=p.mesh.nodes[e[1]];
  fem::Point2D x{std::midpoint(a.x,b.x),std::midpoint(a.y,b.y)};
  if((x.x==a.x&&x.y==a.y)||(x.x==b.x&&x.y==b.y))throw std::runtime_error("Waveguide midpoint unrepresentable.");
  i=out.problem.mesh.nodes.size();out.problem.mesh.nodes.push_back(x);out.midpoint_parent_edges.push_back(e);
  if(!p.dirichlet_boundary_nodes.empty()&&ed.at(e).size()==1&&f[e[0]]&&f[e[1]])out.problem.dirichlet_boundary_nodes.push_back(i);
 }
 const auto child=[&](std::size_t parent,fem::Triangle2D e){
  out.problem.mesh.elements.push_back(e);out.problem.materials.push_back(p.materials[parent]);out.parent_elements.push_back(parent);};
 for(std::size_t i=0;i<p.mesh.elements.size();++i){
  auto e=p.mesh.elements[i];std::array<std::size_t,3> m{};std::array<bool,3>b{};unsigned n=0;
  for(unsigned j=0;j<3;++j)if(auto it=midpoint.find(edge(e[j],e[(j+1)%3]));it!=midpoint.end()){m[j]=it->second;b[j]=true;++n;}
  if(n==0)child(i,e);
  else if(n==3){child(i,{e[0],m[0],m[2]});child(i,{m[0],e[1],m[1]});child(i,{m[2],m[1],e[2]});child(i,{m[0],m[1],m[2]});}
  else if(n==1){unsigned j=b[0]?0:b[1]?1:2;child(i,{e[j],m[j],e[(j+2)%3]});child(i,{m[j],e[(j+1)%3],e[(j+2)%3]});}
  else{
   unsigned j=!b[2]?0:!b[0]?1:2; // consecutive split edges j and j+1
   const auto a=e[j],v=e[(j+1)%3],c=e[(j+2)%3],ab=m[j],bc=m[(j+1)%3];
   child(i,{ab,v,bc});
   const auto length=[&](auto u,auto z){auto x=out.problem.mesh.nodes[u],y=out.problem.mesh.nodes[z];return std::hypot(static_cast<long double>(x.x)-y.x,static_cast<long double>(x.y)-y.y);};
   if(length(a,bc)<=length(ab,c)){child(i,{a,ab,bc});child(i,{a,bc,c});}
   else{child(i,{a,ab,c});child(i,{ab,bc,c});}
  }
 }
 out.problem.mesh.validate();(void)edges(out.problem.mesh);return out;
}
std::vector<double> prolong_waveguide_field_2d(const WaveguideRefinement2D&r,std::span<const double> u){
 if(u.size()!=r.coarse_node_count||r.problem.mesh.nodes.size()!=u.size()+r.midpoint_parent_edges.size())throw std::invalid_argument("Invalid waveguide prolongation.");
 std::vector<double> v(u.begin(),u.end());
 for(auto x:v)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite waveguide prolongation field.");
 for(auto e:r.midpoint_parent_edges){if(e[0]>=u.size()||e[1]>=u.size())throw std::invalid_argument("Invalid midpoint parents.");v.push_back(std::midpoint(u[e[0]],u[e[1]]));}
 return v;
}
double waveguide_field_squared_overlap_2d(const fem::TriangleMesh2D&m,std::span<const double>a,std::span<const double>b){
 m.validate();if(a.size()!=m.nodes.size()||b.size()!=a.size())throw std::invalid_argument("Invalid waveguide overlap dimensions.");
 double sa=0.,sb=0.;for(std::size_t i=0;i<a.size();++i){if(!std::isfinite(a[i])||!std::isfinite(b[i]))throw std::invalid_argument("Nonfinite overlap field.");sa=std::max(sa,std::abs(a[i]));sb=std::max(sb,std::abs(b[i]));}
 if(!(sa>0.&&sb>0.))throw std::invalid_argument("Zero overlap field.");
 long double aa=0.,bb=0.,ab=0.;
 for(auto e:m.elements){const auto A=area(m,e)/12;for(unsigned i=0;i<3;++i)for(unsigned j=0;j<3;++j){
  const long double w=A*(i==j?2:1),x=a[e[i]]/sa,y=b[e[i]]/sb,z=a[e[j]]/sa,t=b[e[j]]/sb;aa+=w*x*z;bb+=w*y*t;ab+=w*x*t;}}
 if(!(aa>0.&&bb>0.))throw std::invalid_argument("Invalid overlap norm.");
 return std::clamp(narrow((ab/std::sqrt(aa)/std::sqrt(bb))*(ab/std::sqrt(aa)/std::sqrt(bb))),0.,1.);
}
AdaptiveWaveguideResult2D solve_adaptive_waveguide_2d(const WaveguideModeProblem2D&p,const AdaptiveWaveguideOptions2D&o){
 validate(p);
 if(o.maximum_refinements>16||o.maximum_cells<p.mesh.elements.size()||o.maximum_cells>1000000||
    !positive(o.marking_fraction)||o.marking_fraction>1||!positive(o.target_relative_indicator)||
    !positive(o.minimum_squared_overlap)||o.minimum_squared_overlap>1||!positive(o.minimum_mode_gap))
  throw std::invalid_argument("Invalid adaptive waveguide options.");
 AdaptiveWaveguideResult2D out;auto current=p;std::vector<double> previous;
 for(std::size_t step=0;step<=o.maximum_refinements;++step){
  auto r=solve_waveguide_modes_2d(current,2,o.eigen);++out.eigensolves;
  if(!r.converged||r.modes.empty()||r.unresolved_light_line_candidates||
     (r.modes.size()>1&&r.modes[0].light_line_index_squared_gap-r.modes[1].light_line_index_squared_gap<=o.minimum_mode_gap+r.modes[0].light_line_gap_residual_bound+r.modes[1].light_line_gap_residual_bound)){
    out.status=AdaptiveWaveguideStatus2D::UnresolvedMode;return out;}
  auto& m=r.modes[0];const double overlap=previous.empty()?1.:waveguide_field_squared_overlap_2d(current.mesh,previous,m.scalar_field);
  if(overlap<o.minimum_squared_overlap){out.status=AdaptiveWaveguideStatus2D::OverlapRejected;return out;}
  const auto estimate=estimate_waveguide_residual_2d(current,m);
  out.problem=current;out.fundamental=m;
  out.history.push_back({current.mesh.nodes.size(),current.mesh.elements.size(),0,r.subspace_dimension,r.mass_solve_iterations,m.effective_index,estimate.relative_indicator,m.relative_residual,overlap});
  if(estimate.relative_indicator<=o.target_relative_indicator){out.status=AdaptiveWaveguideStatus2D::IndicatorReached;return out;}
  if(step==o.maximum_refinements){out.status=AdaptiveWaveguideStatus2D::RefinementLimit;return out;}
  std::vector<std::size_t> order(current.mesh.elements.size());std::iota(order.begin(),order.end(),0);
  std::stable_sort(order.begin(),order.end(),[&](auto a,auto b){return estimate.element_squared[a]>estimate.element_squared[b];});
  const long double total=std::accumulate(estimate.element_squared.begin(),estimate.element_squared.end(),0.L);
  long double sum=0.;std::vector<std::size_t> marked;
  for(auto i:order){marked.push_back(i);sum+=estimate.element_squared[i];if(sum>=o.marking_fraction*total)break;}
  out.history.back().marked_cells=marked.size();
  // Every split edge raises adjacent triangle child count by exactly one.
  // Check the exact conforming size before allocating the refinement.
  const auto incidence=edges(current.mesh);
  std::set<Edge> split_edges;
  for(auto i:marked){const auto t=current.mesh.elements[i];for(unsigned j=0;j<3;++j)split_edges.insert(edge(t[j],t[(j+1)%3]));}
  std::size_t predicted=current.mesh.elements.size();
  for(auto e:split_edges){const auto count=incidence.at(e).size();if(count>o.maximum_cells-predicted){out.status=AdaptiveWaveguideStatus2D::CellLimit;return out;}predicted+=count;}
  auto refined=refine_waveguide_cells_2d(current,marked);
  if(refined.problem.mesh.elements.size()!=predicted)throw std::runtime_error("Conforming waveguide refinement count mismatch.");
  previous=prolong_waveguide_field_2d(refined,m.scalar_field);current=std::move(refined.problem);
 }
 return out;
}
}
