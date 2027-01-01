#include "toxal/physics/optical_repeated_stack_log.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
void require(bool x,const char*m){if(!x)throw std::runtime_error(m);}
int main(){
 try{
  constexpr double w=650e-9,pi=std::numbers::pi_v<double>;
  std::array<Layer,1>a{{{1.,w*.125}}};
  auto r=normal_incidence_repeated_stack_log(w,1,a,1000000);
  require(r.status==RepeatedStackStatus::Resolved&&r.compositions<40&&std::abs(r.left->log_transmittance)<1e-8&&std::abs(r.left->reflection)<1e-8,"million matched cells");
  a[0]={Complex{1.3,4.},w*.4};
  r=normal_incidence_repeated_stack_log(w,1,a,100000);
  require(r.status==RepeatedStackStatus::Resolved&&r.left->transmittance==0&&std::isfinite(r.left->log_transmittance)&&r.compositions<40,"opaque repeated stack");
  std::array<Layer,2>b{{{3.6,w/(4*3.6)},{1.4,w/(4*1.4)}}};
  r=normal_incidence_repeated_stack_log(w,1,b,32);
  std::vector<Layer> expanded;for(int j=0;j<32;++j)expanded.insert(expanded.end(),b.begin(),b.end());
  auto q=normal_incidence_log_stack(w,1,1,expanded);
  require(r.status==RepeatedStackStatus::Resolved&&std::abs(r.left->log_transmittance-q.log_transmittance)<1e-10&&std::abs(r.left->reflection-q.reflection)<1e-10,"expanded Bragg comparison");
  a[0]={1e8,w/(4e8)};
  r=normal_incidence_repeated_stack_log(w,1,a,2);
  require(r.status==RepeatedStackStatus::CavityUnresolved&&!r.left,"near singular high contrast cavity abstention");
  a[0]={1.,w*.125};r=normal_incidence_repeated_stack_log(w,1,a,1000000000000ULL);
  require(r.status==RepeatedStackStatus::DiagnosticUnresolved&&!r.left,"accumulated diagnostic abstention");
  r=normal_incidence_repeated_stack_log(w,1,b,1);
  q=normal_incidence_log_stack(w,1,1,b);
  require(r.status==RepeatedStackStatus::Resolved&&r.compositions==0&&r.left->log_transmittance==q.log_transmittance,"single cell");
  bool invalid=false;try{(void)normal_incidence_repeated_stack_log(w,1,b,0);}catch(const std::invalid_argument&){invalid=true;}
  require(invalid,"zero repeats rejected");
  std::cout<<"7 repeated coherent stack log groups passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
