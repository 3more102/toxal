#include "toxal/fem/rt1_flux_3d.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <cmath>
using namespace toxal::fem;
Point3D add(Point3D a,Point3D b){return {a.x+b.x,a.y+b.y,a.z+b.z};}Point3D mul(Point3D a,double b){return {a.x*b,a.y*b,a.z*b};}Point3D sub(Point3D a,Point3D b){return add(a,mul(b,-1));}
double dot3(Point3D a,Point3D b){return a.x*b.x+a.y*b.y+a.z*b.z;} Point3D cross3(Point3D a,Point3D b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
Point3D q(Point3D p,double k){return mul({p.x*p.x,p.y*p.y,p.z*p.z},k);} double f(Point3D p,double k){return 2*k*(p.x+p.y+p.z);}
template<std::size_t N>Point3D map(const std::array<Point3D,N>&v,const std::array<double,N>&b){Point3D p{};for(unsigned i=0;i<N;++i)p=add(p,mul(v[i],b[i]));return p;}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::path p=argv[1];std::filesystem::create_directories(p);std::ofstream summary(p/"summary.csv"),nodes(p/"nodes.csv"),cells(p/"cells.csv"),faces(p/"faces.csv"),samples(p/"samples.csv"),timing(p/"timing.csv");for(auto*s:{&summary,&nodes,&cells,&faces,&samples,&timing})*s<<std::setprecision(17);
 summary<<"case,n,k,nodes,cells,faces,pass,balance,divergence,trace,rt1_l2,rt0_l2\n";nodes<<"case,node,x,y,z\n";cells<<"case,cell,n0,n1,n2,n3\n";faces<<"case,face,n0,n1,n2,first,second,nx,ny,nz,area,t0,t1,t2\n";samples<<"case,cell,i,b0,b1,b2,b3,x,y,z,qx,qy,qz,div,rt0x,rt0y,rt0z,ex,ey,ez,w\n";timing<<"case,seconds\n";
 unsigned id=0;
 // 11-point tetrahedral degree-four quadrature integrates quadratic squared
 // errors exactly; signed centroid weight is legitimate for exact integrals.
 std::vector<std::pair<std::array<double,4>,double>> tq{{{.25,.25,.25,.25},-74./5625}};
 for(unsigned i=0;i<4;++i){std::array<double,4>b{1./14,1./14,1./14,1./14};b[i]=11./14;tq.push_back({b,343./45000});}
 const double a=(1+std::sqrt(5./14))/4,b=(1-std::sqrt(5./14))/4;
 for(unsigned i=0;i<4;++i)for(unsigned j=i+1;j<4;++j){std::array<double,4> x{b,b,b,b};x[i]=x[j]=a;tq.push_back({x,56./2250});}
 const double ws=0.16666666666666667;
 for(double k:{.2,1.,15.})for(unsigned n:{2,4,8,12}){
  ++id;auto m=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
  for(unsigned i=0;i<m.elements.size();i+=2)std::swap(m.elements[i][1],m.elements[i][2]);
  for(auto&x:m.nodes)x={x.x+.19*x.y,x.y-.14*x.z,x.z+.09*x.x};
  for(unsigned i=0;i<m.nodes.size();++i){auto x=m.nodes[i];nodes<<id<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z<<'\n';}
  auto fs=enumerate_rt1_flux_faces_3d(m);std::vector<std::array<double,3>> tr;std::vector<std::vector<std::pair<std::size_t,double>>> adj(m.elements.size());
  for(unsigned i=0;i<fs.size();++i){auto g=fs[i];std::array<Point3D,3>x{};for(unsigned j=0;j<3;++j)x[j]=m.nodes[g.nodes[j]];std::array<double,3> moment{},t{};
   auto accumulate=[&](std::array<double,3> b,double w){double v=dot3(q(map(x,b),k),g.first_outward_unit_normal);for(unsigned j=0;j<3;++j)moment[j]+=w*b[j]*v;};
   accumulate({1./3,1./3,1./3},-9./16);
   for(unsigned j=0;j<3;++j){std::array<double,3>b{.2,.2,.2};b[j]=.6;accumulate(b,25./48);}
   for(unsigned j=0;j<3;++j)t[j]=12*moment[j]-3*(moment[0]+moment[1]+moment[2]);tr.push_back(t);
   adj[g.first_cell].push_back({i,1});if(g.second_cell)adj[*g.second_cell].push_back({i,-1});
   faces<<id<<','<<i;for(auto j:g.nodes)faces<<','<<j;faces<<','<<g.first_cell<<','<<(g.second_cell?static_cast<long>(*g.second_cell):-1)<<','<<g.first_outward_unit_normal.x<<','<<g.first_outward_unit_normal.y<<','<<g.first_outward_unit_normal.z<<','<<g.area_m2;for(auto v:t)faces<<','<<v;faces<<'\n';
  }
  std::vector<std::array<double,4>> src;for(auto c:m.elements){std::array<double,4>s{};for(unsigned j=0;j<4;++j)s[j]=f(m.nodes[c[j]],k);src.push_back(s);}
  auto t=std::chrono::steady_clock::now();auto r=reconstruct_rt1_flux_3d(m,tr,src);double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();if(!r.audit_pass)return 3;
  double e1=0,e0=0;
  for(unsigned i=0;i<r.cells.size();++i){auto c=r.cells[i];auto ns=m.elements[i];cells<<id<<','<<i;for(auto j:ns)cells<<','<<j;cells<<'\n';
   double volume=std::abs(dot3(sub(c.vertices[1],c.vertices[0]),cross3(sub(c.vertices[2],c.vertices[0]),sub(c.vertices[3],c.vertices[0]))))/6;
   unsigned j=0;for(auto [b,w]:tq){auto x=map(c.vertices,b),e=q(x,k),a=evaluate_rt1_flux_3d(c,b);Point3D z{};
    for(auto [fid,sign]:adj[i]){auto fg=fs[fid];unsigned o=0;for(;o<4;++o)if(ns[o]!=fg.nodes[0]&&ns[o]!=fg.nodes[1]&&ns[o]!=fg.nodes[2])break;double F=sign*fg.area_m2*(tr[fid][0]+tr[fid][1]+tr[fid][2])/3;z=add(z,mul(sub(x,c.vertices[o]),F/(3*volume)));}
    auto d1=sub(a,e),d0=sub(z,e);double ww=w/ws*volume;e1+=ww*dot3(d1,d1);e0+=ww*dot3(d0,d0);
    samples<<id<<','<<i<<','<<j++;for(auto v:b)samples<<','<<v;for(auto v:{x.x,x.y,x.z,a.x,a.y,a.z,evaluate_rt1_divergence_3d(c,b),z.x,z.y,z.z,e.x,e.y,e.z,ww})samples<<','<<v;samples<<'\n';
   }
  }
  summary<<id<<','<<n<<','<<k<<','<<m.nodes.size()<<','<<m.elements.size()<<','<<fs.size()<<','<<r.audit_pass<<','<<r.maximum_cell_balance_defect_W<<','<<r.maximum_divergence_defect_W_m3<<','<<r.maximum_normal_trace_defect_W_m2<<','<<std::sqrt(e1)<<','<<std::sqrt(e0)<<'\n';timing<<id<<','<<elapsed<<'\n';
 }
}
