#include "toxal/fem/scalar_model_uncertainty_1d.hpp"
#include <fstream>
#include <iomanip>
#include <chrono>
#include <string>
#include <array>
using namespace toxal::fem;
int main(int argc,char** argv){
 if(argc!=2)return 2;std::string dir=argv[1];
 std::ofstream rows(dir+"/states.csv"),summary(dir+"/moments.csv"),cost(dir+"/cost.csv");
 rows<<std::setprecision(17)<<"law,n,amplitude,boundary,weight,p,linear,nonlinear,linear_evaluated,nonlinear_evaluated,linear_iterations,nonlinear_iterations,linear_residual,nonlinear_residual\n";
 summary<<std::setprecision(17)<<"law,n,mean,variance,model,input,source_shapley,boundary_shapley,signed_change,rms_change,max_change\n";
 cost<<"law,n,ns\n";
 for(int law=0;law<4;++law)for(std::size_t n:{4,8,16,32}){
  std::vector<ScalarModelScenario1D> ss;
  for(int i=0;i<3;++i)for(int j=0;j<3;++j){
   double w=law==0?1:law==1?(i==j?8:1):law==2?(i+j==2?8:1):(i==j?1:0);
   double p=law==0?.5:law==1?(i+j)/4.0:law==2?(4-i-j)/4.0:.5;
   ss.push_back({i*3.0,j*.75,w,p});
  }
  auto start=std::chrono::steady_clock::now();
  auto r=solve_scalar_model_uncertainty_1d(ss,n);
  auto end=std::chrono::steady_clock::now();if(!r.complete)return 3;
  cost<<law<<','<<n<<','<<std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count()<<'\n';
  for(int mesh=0;mesh<2;++mesh){
   const auto& states=mesh?r.fine_states:r.coarse_states;
   const auto& m=mesh?r.fine:r.coarse;
   for(std::size_t i=0;i<ss.size();++i){
    const auto& s=ss[i];const auto& x=states[i];
    rows<<law<<','<<n*(mesh+1)<<','<<s.amplitude<<','<<s.boundary<<','<<s.weight<<','<<s.nonlinear_probability<<','<<x.linear_mean<<','<<x.nonlinear_mean<<','<<x.linear_evaluated<<','<<x.nonlinear_evaluated<<','<<x.linear_iterations<<','<<x.nonlinear_iterations<<','<<x.linear_residual<<','<<x.nonlinear_residual<<'\n';
   }
   if(mesh) summary<<law<<','<<n*2<<','<<m.mean<<','<<m.total_variance<<','<<m.conditional_model_variance<<','<<m.input_variance<<','<<m.amplitude_shapley<<','<<m.boundary_shapley<<','<<r.signed_mean_mesh_change<<','<<r.rms_mesh_change<<','<<r.maximum_mesh_change<<'\n';
  }
 }
}
