#include "toxal/linalg/passive_graph_source_response.hpp"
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
 std::ofstream nodes(out/"nodes.csv"),edges(out/"edges.csv"),bounds(out/"bounds.csv"),meta(out/"summary.csv");
 for(auto* f:{&nodes,&edges,&bounds,&meta})*f<<std::setprecision(std::numeric_limits<double>::max_digits10);
 nodes<<"case,node,baseline,activated,threshold,source_before,source_after\n";
 edges<<"case,a,b,conductance\n";bounds<<"case,node,lower,upper,direct_lower,direct_upper,secant_lower,secant_upper\n";
 meta<<"case,n,variant,status,endpoint_solves,comparison_solves,inactive,active,crossing,ambiguous\n";
 int id=0;
 for(std::size_t n:{1,2,4})for(int variant=0;variant<8;++variant)for(int pattern=0;pattern<4;++pattern,++id){
  std::vector<ThresholdSink>s(n);std::vector<double>a(n),b(n);std::vector<PassiveGraphLink>e;
  for(std::size_t i=0;i<n;++i){
   s[i]={1.25+.25*double(i),pattern%2==0?1.5+.5*double(i):0.,.5*double(i)};
   if(variant==6&&i>0)s[i].baseline=0;
   a[i]=double(int(i)-1)+.25*pattern;
   if(variant==0)b[i]=a[i]+.125;
   else if(variant==1)b[i]=a[i]-.25;
   else if(variant==2)b[i]=a[i]+(i%2==0?1.:-2.);
   else if(variant==3){a[i]=0x1p40+double(i)*.5;b[i]=std::nextafter(a[i],i%2==0?std::numeric_limits<double>::infinity():-std::numeric_limits<double>::infinity());}
   else if(variant==4){a[i]=-4.-double(i);b[i]=5.+double(i);}
   else if(variant==5){b[i]=a[i];}
   else if(variant==6){a[i]=i%2==0?0x1p-100:-0x1p-100;b[i]=i%2==0?1.:-1.;}
   else {b[i]=a[i]+1.;}
   nodes<<id<<','<<i<<','<<s[i].baseline<<','<<s[i].activated<<','<<s[i].threshold<<','<<a[i]<<','<<b[i]<<'\n';
  }
  for(std::size_t i=0;i+1<n;++i){double g=.5+.25*double(i)+.25*pattern;e.push_back({i,i+1,g});edges<<id<<','<<i<<','<<i+1<<','<<g<<'\n';}
  GraphSourceResponseOptions o;if(variant==7)o.maximum_comparison_solves=0;
  const auto r=enclose_nonlinear_graph_source_response(s,e,a,b,o);
  meta<<id<<','<<n<<','<<variant<<','<<int(r.status)<<','<<r.endpoint_solves<<','<<r.comparison_solves<<','<<r.inactive<<','<<r.active<<','<<r.crossing<<','<<r.ambiguous<<'\n';
  if(r.status==GraphSourceResponseStatus::CertifiedComparison||r.status==GraphSourceResponseStatus::CertifiedDirectOnly){
   for(std::size_t i=0;i<n;++i){
    const bool c=r.status==GraphSourceResponseStatus::CertifiedComparison;
    bounds<<id<<','<<i<<','<<r.lower[i]<<','<<r.upper[i]<<','<<r.direct_lower[i]<<','<<r.direct_upper[i]<<','<<(c?r.secant_sink_lower[i]:0)<<','<<(c?r.secant_sink_upper[i]:0)<<'\n';
   }
  }
 }
 std::cout<<"96 native nonlinear finite source response cases\n";
}
