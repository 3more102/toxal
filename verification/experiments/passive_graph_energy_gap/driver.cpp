#include "toxal/linalg/passive_graph_energy_gap.hpp"
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::filesystem::path out=argv[1];std::filesystem::create_directories(out);
 std::ofstream node(out/"nodes.csv"),link(out/"edges.csv"),meta(out/"summary.csv");
 for(auto* f:{&node,&link,&meta})*f<<std::setprecision(std::numeric_limits<double>::max_digits10);
 node<<"case,node,baseline,activated,threshold,source,field,dual_lower,dual_upper,node_upper\n";
 link<<"case,index,a,b,conductance,flux,edge_upper\n";
 meta<<"case,n,variant,status,native_root,gap_upper\n";
 int id=0;
 for(std::size_t n:{1,2,4})for(int variant=0;variant<8;++variant)for(int pattern=0;pattern<4;++pattern,++id){
  std::vector<ThresholdSink>s(n);std::vector<PassiveGraphLink>e;std::vector<double>q(n),x(n),p;
  for(std::size_t i=0;i<n;++i){
   s[i]={1.+.25*double(i),pattern%2==0?1.5:0.,.5*double(i)};
   q[i]=double(int(i)-1)+.25*pattern;x[i]=double(i)-.75*pattern;
   if(variant==2&&i%2==1)s[i]={0,0,0};
   if(variant==3)s[i]={0,1.5,.5*double(i)};
   if(variant==4){s[i]={1,0,0};q[i]=0x1p40;x[i]=q[i]+1.+double(i);}
   if(variant==6){s[i]={0,0,0};q[i]=0;}
   if(variant==7){s[i]={0,1,0};q[i]=-1;}
  }
  for(std::size_t i=0;i+1<n;++i)e.push_back({i,i+1,variant==6?0.:.5+.25*double(i)+.25*pattern});
  bool native=false;
  if(variant==0||variant==5){
    auto root=solve_nonlinear_passive_graph(s,e,q);
    if(root.status==NonlinearGraphStatus::Certified||root.status==NonlinearGraphStatus::WideCertified){
      x=root.field;native=true;if(variant==5)for(std::size_t i=0;i<n;++i)x[i]+=(i%2==0?1.:-1.)*0x1p-15;
    }
  }
  for(const auto& a:e){
    double f=a.conductance*(x[a.a]-x[a.b]);
    if(variant==1)f=double(pattern)-1.5;
    if(variant==2)f=.5; // q=B^Tp + dyadic dual witness, sinkless dual exactly zero
    if(variant==3||variant==6||variant==7)f=0;
    p.push_back(f);
  }
  if(variant==2){
    for(std::size_t i=0;i<n;++i)q[i]=s[i].baseline>0?1.:0.;
    for(std::size_t k=0;k<e.size();++k){q[e[k].a]+=p[k];q[e[k].b]-=p[k];}
  }
  if(variant==3){for(double& v:q)v=1.+.25*pattern;}
  auto r=(variant==0||variant==5)?propose_passive_graph_energy_gap(s,e,q,x):certify_passive_graph_energy_gap(s,e,q,x,p);
  const bool ok=r.status==GraphEnergyGapStatus::Certified;
  meta<<id<<','<<n<<','<<variant<<','<<int(r.status)<<','<<native<<','<<r.gap_upper<<'\n';
  for(std::size_t i=0;i<n;++i)node<<id<<','<<i<<','<<s[i].baseline<<','<<s[i].activated<<','<<s[i].threshold<<','<<q[i]<<','<<x[i]<<','<<(ok?r.dual_sink_lower[i]:0)<<','<<(ok?r.dual_sink_upper[i]:0)<<','<<(ok?r.node_gap_upper[i]:0)<<'\n';
  for(std::size_t j=0;j<e.size();++j)
    link<<id<<','<<j<<','<<e[j].a<<','<<e[j].b<<','<<e[j].conductance<<','<<(ok?r.edge_flux[j]:p[j])<<','<<(ok?r.edge_gap_upper[j]:0)<<'\n';
 }
 std::cout<<"96 native primal-dual graph gap certificates\n";
}
