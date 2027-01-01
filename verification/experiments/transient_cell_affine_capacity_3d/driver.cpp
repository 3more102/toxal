#include "toxal/fem/transient_heat_3d.hpp"
#include "../../../src/fem/transient_heat_3d_internal.hpp"
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>
using namespace toxal::fem;
int main(int argc,char** argv){
 if(argc!=2)return 1;
 const std::filesystem::path out=argv[1];
 std::ofstream nodes(out/"nodes.csv"),cells(out/"cells.csv"),mass(out/"mass.csv"),stiffness(out/"stiffness.csv"),
   field(out/"field.csv"),ledger(out/"ledger.csv");
 for(auto* f:{&nodes,&cells,&mass,&stiffness,&field,&ledger})*f<<std::setprecision(17);
 nodes<<"n,node,x,y,z,initial\n";
 cells<<"n,cell,i0,i1,i2,i3,c0,c1,c2,c3,k,q\n";
 mass<<"n,i,j,value\n";stiffness<<"n,i,j,value\n";
 field<<"n,mode,scheme,step,node,temperature\n";
 ledger<<"n,mode,scheme,step,heat,source,balance\n";
 for(std::size_t n:{1,2,4}){
   TransientHeat3DProblem p;
   p.diffusion.mesh=make_box_mesh_3d(0,1,0,1,0,1,n,n,n).mesh;
   const auto& m=p.diffusion.mesh;
   for(std::size_t i=0;i<m.nodes.size();++i){
      const auto x=m.nodes[i];p.initial_temperature.push_back(2+x.x-.5*x.y+.25*x.z);
      nodes<<n<<','<<i<<','<<x.x<<','<<x.y<<','<<x.z<<','<<p.initial_temperature.back()<<'\n';
   }
   for(std::size_t e=0;e<m.elements.size();++e){
      const auto cell=m.elements[e];
      std::array<double,4> c{};
      for(std::size_t i=0;i<4;++i)c[i]=1+static_cast<double>(e%5)+static_cast<double>((i+e)%4)*.5;
      const double k=1+static_cast<double>(e%3)*.25,q=.5+static_cast<double>(e%4)*.125;
      p.cell_affine_volumetric_capacity.push_back(c);p.diffusion.cell_diffusivity.push_back(k);p.diffusion.cell_source.push_back(q);
      cells<<n<<','<<e;for(auto i:cell)cells<<','<<i;for(double x:c)cells<<','<<x;cells<<','<<k<<','<<q<<'\n';
   }
   const auto prep=detail::prepare_transient_heat_3d(p,0);
   prep.mass->for_each_nonzero([&](auto i,auto j,double v){mass<<n<<','<<i<<','<<j<<','<<v<<'\n';});
   prep.stiffness->for_each_nonzero([&](auto i,auto j,double v){stiffness<<n<<','<<i<<','<<j<<','<<v<<'\n';});
   auto means=p;
   means.cell_affine_volumetric_capacity.clear();
   for(const auto& c:p.cell_affine_volumetric_capacity)means.cell_volumetric_capacity.push_back(std::accumulate(c.begin(),c.end(),0.)/4);
   for(const bool affine:{true,false})for(const bool cn:{false,true}){
      const char* mode=affine?"affine":"mean";const char* scheme=cn?"CN":"BE";
      TransientHeat3DOptions o;o.scheme=cn?TransientHeat3DScheme::CrankNicolson:TransientHeat3DScheme::BackwardEuler;
      o.time_step=.125;o.steps=3;o.solver_options.relative_tolerance=1e-13;
      o.on_step=[&](std::size_t step,double,const std::vector<double>& v){for(std::size_t i=0;i<v.size();++i)field<<n<<','<<mode<<','<<scheme<<','<<step<<','<<i<<','<<v[i]<<'\n';};
      const auto r=solve_transient_heat_3d(affine?p:means,o);
      for(std::size_t i=0;i<r.diagnostics.size();++i){const auto& d=r.diagnostics[i];ledger<<n<<','<<mode<<','<<scheme<<','<<i+1<<','<<d.heat_content<<','<<d.source_energy<<','<<d.balance_residual<<'\n';}
   }
 }
}
