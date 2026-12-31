#include "toxal/physics/optical_stack_batch.hpp"
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace toxal::optics;
unsigned checks=0;
void require(bool x,const char*m){++checks;if(!x)throw std::runtime_error(m);}
bool bits(double a,double b){return std::bit_cast<std::uint64_t>(a)==std::bit_cast<std::uint64_t>(b);}
void same(StackResult a,StackResult b){
    require(bits(a.reflection.real(),b.reflection.real()),"r real");
    require(bits(a.reflection.imag(),b.reflection.imag()),"r imag");
    require(bits(a.transmission.real(),b.transmission.real()),"t real");
    require(bits(a.transmission.imag(),b.transmission.imag()),"t imag");
    require(bits(a.reflectance,b.reflectance),"R");
    require(bits(a.transmittance,b.transmittance),"T");
    require(bits(a.absorptance,b.absorptance),"A");
}
int main(){
 try{
    auto empty=solve_optical_stack_batch({});
    require(empty.results.empty()&&empty.workers_used==0,"empty batch");
    std::vector<OpticalStackCase> cases;
    std::vector<StackResult> serial;
    for(int i=0;i<63;i++){
      double wavelength=(450+i*7)*1e-9;
      std::vector<Layer> l;
      for(int j=0;j<i%17;j++)l.push_back({{1.4+.03*(j%11),.001*(i%3)},(40+j)*1e-9});
      if(i%3==0){
         cases.push_back(NormalIncidenceStackCase{wavelength,1.,1.5,l});
         serial.push_back(normal_incidence_stack(wavelength,1.,1.5,l));
      }else{
         auto pol=i%3==1?Polarization::te:Polarization::tm;
         cases.push_back(ObliqueIncidenceStackCase{wavelength,1.,1.5,.6,pol,l});
         serial.push_back(oblique_incidence_stack(wavelength,1.,1.5,.6,pol,l));
      }
    }
    for(std::size_t workers:{1U,2U,4U,8U,0U})for(std::size_t chunk:{1U,7U,64U}){
        auto r=solve_optical_stack_batch(cases,{workers,chunk});
        require(r.results.size()==serial.size(),"cardinality");
        require(r.workers_used>=1&&r.workers_used<=cases.size(),"actual workers bounded");
        require(workers==0?r.workers_used<=8:r.workers_used<=workers,"worker policy");
        for(std::size_t i=0;i<serial.size();i++)same(r.results[i],serial[i]);
    }
    auto one=solve_optical_stack_batch(std::span<const OpticalStackCase>(cases).first(1),{8,1});
    require(one.workers_used==1,"single case no extra workers");
    for(int i=0;i<8;i++){
       auto invalid=cases;
       invalid[3]=NormalIncidenceStackCase{-1.,1.,1.,{}};
       invalid[20]=ObliqueIncidenceStackCase{1e-6,1.,1.,-1.,Polarization::te,{}};
       bool caught=false;
       try{(void)solve_optical_stack_batch(invalid,{8,1});}
       catch(const OpticalStackBatchError& e){
           require(e.case_index()==3,"lowest invalid index");
           try{std::rethrow_exception(e.cause());}
           catch(const std::invalid_argument&){caught=true;}
       }
       require(caught,"native cause preserved");
    }
    for(auto opts:{OpticalStackBatchOptions{33,1},OpticalStackBatchOptions{1,0},OpticalStackBatchOptions{1,1025}}){
        bool caught=false;try{(void)solve_optical_stack_batch(cases,opts);}catch(const std::invalid_argument&){caught=true;}
        require(caught,"invalid bounds rejected");
    }
    std::cout<<"Native optical batch checks "<<checks<<" passed\n";
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
