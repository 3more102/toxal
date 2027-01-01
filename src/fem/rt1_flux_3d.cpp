#include "toxal/fem/rt1_flux_3d.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <limits>
#include <stdexcept>
namespace toxal::fem {
namespace {
using W=long double;using V=std::array<W,3>;
V v(Point3D a){return {a.x,a.y,a.z};}
V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V mul(V a,W b){return {a[0]*b,a[1]*b,a[2]*b};}
W dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
W norm(V a){return std::hypot(a[0],a[1],a[2]);}
double d(W a){double x=static_cast<double>(a);if(!std::isfinite(x))throw std::overflow_error("RT1 numerical range exceeded.");return x;}
Point3D point(V a){return {d(a[0]),d(a[1]),d(a[2])};}
V solve(V a,V b,V c,V y){auto det=dot(a,cross(b,c));if(!std::isfinite(det)||det==0)throw std::invalid_argument("RT1 singular local normal system.");return mul(add(add(mul(cross(b,c),y[0]),mul(cross(c,a),y[1])),mul(cross(a,b),y[2])),1/det);}
struct Geometry{std::array<V,4> grad,delta;W volume;};
Geometry geometry(const std::array<Point3D,4>&x){
 Geometry g{};for(int i=1;i<4;++i)g.delta[i]=sub(v(x[i]),v(x[0]));
 auto a=g.delta[1],b=g.delta[2],c=g.delta[3];W det=dot(a,cross(b,c));
 if(!std::isfinite(det)||det==0)throw std::invalid_argument("RT1 singular tetrahedron.");
 g.volume=std::abs(det)/6;
 g.grad[1]=mul(cross(b,c),1/det);g.grad[2]=mul(cross(c,a),1/det);g.grad[3]=mul(cross(a,b),1/det);g.grad[0]=mul(add(add(g.grad[1],g.grad[2]),g.grad[3]),-1);return g;
}
void bary(const std::array<double,4>&b){W s=0;for(auto a:b){if(!std::isfinite(a)||a<0||a>1)throw std::invalid_argument("RT1 invalid barycentric point.");s+=a;}if(std::abs(s-1)>32*std::numeric_limits<double>::epsilon())throw std::invalid_argument("RT1 barycentric sum must equal one.");}
W divergence(const RT1FluxCell3D&c,const Geometry&g,const std::array<double,4>&b){W z=0;W f0=c.affine_source_at_vertices_W_m3[0];for(unsigned i=0;i<4;++i){auto df=static_cast<W>(c.affine_source_at_vertices_W_m3[i])-f0;z+=dot(v(c.flux_at_vertices_W_m2[i]),g.grad[i])-dot(g.delta[i],g.grad[i])*df/4+b[i]*df;}return z;}
}
std::vector<RT1FluxFaceGeometry3D> enumerate_rt1_flux_faces_3d(const TetrahedralMesh3D&m){
 m.validate();using Owner=std::pair<std::size_t,std::size_t>;std::map<BoundaryFace3D,std::vector<Owner>> fs;
 for(std::size_t i=0;i<m.elements.size();++i)for(unsigned j=0;j<4;++j){BoundaryFace3D f{};unsigned l=0;for(unsigned k=0;k<4;++k)if(j!=k)f[l++]=m.elements[i][k];std::sort(f.begin(),f.end());fs[f].push_back({i,j});}
 std::vector<RT1FluxFaceGeometry3D> out;out.reserve(fs.size());
 for(auto&[f,o]:fs){if(o.size()>2)throw std::invalid_argument("RT1 nonmanifold face.");auto a=v(m.nodes[f[0]]);auto n=cross(sub(v(m.nodes[f[1]]),a),sub(v(m.nodes[f[2]]),a));W l=norm(n);if(!(l>0)||!std::isfinite(l))throw std::invalid_argument("RT1 invalid face.");if(dot(n,sub(v(m.nodes[m.elements[o[0].first][o[0].second]]),a))>0)n=mul(n,-1);out.push_back({f,o[0].first,o.size()==2?std::optional(o[1].first):std::nullopt,point(mul(n,1/l)),d(l/2)});}
 return out;
}
Point3D evaluate_rt1_flux_3d(const RT1FluxCell3D&c,const std::array<double,4>&b){
 bary(b);V x{},q{},linear{};W df=0,f0=c.affine_source_at_vertices_W_m3[0];
 for(unsigned i=0;i<4;++i){auto dx=sub(v(c.vertices[i]),v(c.vertices[0]));W fi=static_cast<W>(c.affine_source_at_vertices_W_m3[i])-f0;x=add(x,mul(dx,b[i]));df+=b[i]*fi;linear=add(linear,mul(dx,b[i]*fi));q=add(q,mul(v(c.flux_at_vertices_W_m2[i]),b[i]));}
 return point(add(q,mul(sub(mul(x,df),linear),.25L)));
}
double evaluate_rt1_divergence_3d(const RT1FluxCell3D&c,const std::array<double,4>&b){bary(b);return d(divergence(c,geometry(c.vertices),b));}
RT1FluxResult3D reconstruct_rt1_flux_3d(const TetrahedralMesh3D&m,std::span<const std::array<double,3>> traces,std::span<const std::array<double,4>> source,const RT1FluxOptions3D&o){
 RT1FluxResult3D out;out.faces=enumerate_rt1_flux_faces_3d(m);
 auto nonneg=[](double a){return std::isfinite(a)&&a>=0;};
 if(traces.size()!=out.faces.size()||source.size()!=m.elements.size()||!nonneg(o.absolute_balance_tolerance_W)||!nonneg(o.relative_balance_tolerance)||!nonneg(o.absolute_trace_tolerance_W_m2)||!nonneg(o.relative_trace_tolerance))throw std::invalid_argument("RT1 invalid data dimensions or tolerance.");
 using Trace=std::pair<V,W>;struct CellData{std::array<std::vector<Trace>,4> rows;W net{},magnitude{};};std::vector<CellData> data(m.elements.size());
 for(std::size_t i=0;i<out.faces.size();++i){const auto&f=out.faces[i];W mean=0;for(double a:traces[i]){if(!std::isfinite(a))throw std::invalid_argument("RT1 nonfinite trace.");mean+=static_cast<W>(a)/3;}
  auto append=[&](std::size_t c,int sign){auto&d=data[c];d.net+=sign*mean*f.area_m2;d.magnitude+=std::abs(mean)*f.area_m2;for(unsigned j=0;j<3;++j){auto it=std::find(m.elements[c].begin(),m.elements[c].end(),f.nodes[j]);if(it==m.elements[c].end())throw std::logic_error("RT1 internal incidence.");auto k=it-m.elements[c].begin();d.rows[k].push_back({mul(v(f.first_outward_unit_normal),sign),static_cast<W>(traces[i][j])*sign});}};
  append(f.first_cell,1);if(f.second_cell)append(*f.second_cell,-1);
 }
 out.audit_pass=true;out.cells.reserve(data.size());
 for(std::size_t i=0;i<data.size();++i){auto&cdata=data[i];RT1FluxCell3D c;W mean=0;
  for(unsigned j=0;j<4;++j){c.vertices[j]=m.nodes[m.elements[i][j]];const double a=source[i][j];if(!std::isfinite(a))throw std::invalid_argument("RT1 nonfinite source.");c.affine_source_at_vertices_W_m3[j]=a;mean+=static_cast<W>(a)/4;}
  auto g=geometry(c.vertices);W power=mean*g.volume;W tol=o.absolute_balance_tolerance_W+o.relative_balance_tolerance*(std::abs(power)+cdata.magnitude);W defect=cdata.net-power;
  if(std::abs(defect)>tol)throw std::invalid_argument("RT1 incompatible cell mean divergence and face traces.");
  out.maximum_cell_balance_defect_W=std::max(out.maximum_cell_balance_defect_W,d(std::abs(defect)));
  for(unsigned j=0;j<4;++j){auto&r=cdata.rows[j];if(r.size()!=3)throw std::logic_error("RT1 missing vertex constraints.");c.flux_at_vertices_W_m2[j]=point(solve(r[0].first,r[1].first,r[2].first,{r[0].second,r[1].second,r[2].second}));
   for(auto&[n,f]:r){W actual=dot(n,v(c.flux_at_vertices_W_m2[j])),err=std::abs(actual-f);out.maximum_normal_trace_defect_W_m2=std::max(out.maximum_normal_trace_defect_W_m2,d(err));out.audit_pass &= err<=o.absolute_trace_tolerance_W_m2+o.relative_trace_tolerance*(std::abs(actual)+std::abs(f));}}
  for(unsigned j=0;j<4;++j){std::array<double,4>b{};b[j]=1;W err=std::abs(divergence(c,g,b)-source[i][j]);out.maximum_divergence_defect_W_m3=std::max(out.maximum_divergence_defect_W_m3,d(err));out.audit_pass &= err*g.volume<=tol;}
  out.cells.push_back(c);
 }
 return out;
}
}
