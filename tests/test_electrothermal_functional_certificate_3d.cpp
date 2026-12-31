#include "test_framework.hpp"
#include "electrothermal_reduced_fixture.hpp"
#include "toxal/physics/electrothermal_discrete_certificate_3d.hpp"
#include <cfenv>
#include <stdexcept>
#include <cmath>
#include <numeric>
using namespace electrothermal_reduced_fixture;
namespace {
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
}
TOXAL_TEST(electrothermal_functional_dual_enclosure_controls){
 auto p=coupon(2);auto q=heldout_point(4);auto prob=make_affine_electrothermal_problem_3d(p,q);
 auto f=solve_one_way_electrothermal_3d(prob,options().electrical_solver,options().thermal_solver);
 auto V=f.electrical_solution.values,T=f.thermal_solution.values;std::vector<double> w(T.size(),1./T.size());
 std::vector<bool> fixed(T.size());for(auto j:p.thermal_fixed_nodes)fixed[j]=true;
 for(std::size_t i=0;i<T.size();++i)if(!fixed[i])T[i]+=.1*std::sin(i);
 auto d=solve_electrothermal_functional_duals_3d(p,q,V,w,options().electrical_solver,options().thermal_solver);
 auto c=certify_electrothermal_functional_trial_3d(p,q,V,T,w,d,1e-5);
 require(c.bounds.has_value(),"functional enclosure unavailable");
 const double truth=std::inner_product(w.begin(),w.end(),f.thermal_solution.values.begin(),0.);
 const auto&b=*c.bounds;
 require(truth>=b.intersection.lower_K-1e-11&&truth<=b.intersection.upper_K+1e-11,"truth outside functional enclosure");
 require(c.status==ElectrothermalFunctionalCertificateStatus3D::WithinTolerance,"dual correction should resolve thermal perturbation");
 require(b.intersection.upper_K-b.intersection.lower_K < .01*(b.naive_state_interval.upper_K-b.naive_state_interval.lower_K),"functional tightening");
 ElectrothermalFunctionalDuals3D zero{std::vector<double>(T.size()),std::vector<double>(T.size())};
 auto a=certify_electrothermal_functional_trial_3d(p,q,V,T,w,zero,1e-5);
 require(a.bounds.has_value()&&a.status==ElectrothermalFunctionalCertificateStatus3D::AboveTolerance,"zero dual must not falsely certify");
 // Deliberately inaccurate duals must still enclose the exact functional.
 for(unsigned i=0;i<T.size();++i)if(!fixed[i]){d.thermal_dual_K_per_W[i]*=-2;d.electrical_dual_K_per_A[i]*=4;}
 auto bad=certify_electrothermal_functional_trial_3d(p,q,V,T,w,d,1e-5);
 require(bad.bounds.has_value()&&truth>=bad.bounds->intersection.lower_K-1e-11&&truth<=bad.bounds->intersection.upper_K+1e-11,"wrong dual containment");
 bool rejected=false;d.thermal_dual_K_per_W[p.thermal_fixed_nodes.front()]=1;
 try{(void)certify_electrothermal_functional_trial_3d(p,q,V,T,w,d,1e-5);}catch(const std::invalid_argument&){rejected=true;}
 require(rejected,"dual boundary violation admitted");
 auto rounding=std::fegetround();std::fesetround(FE_UPWARD);
 auto unsupported=certify_electrothermal_functional_trial_3d(p,q,V,T,w,zero,1e-5);std::fesetround(rounding);
 require(unsupported.status==ElectrothermalFunctionalCertificateStatus3D::Unavailable&&!unsupported.bounds,"unsupported rounding admitted");
 std::fill(w.begin(),w.end(),0.);
 auto dark=certify_electrothermal_functional_trial_3d(p,q,V,T,w,zero,1e-9);
 require(dark.bounds.has_value()&&dark.bounds->intersection.lower_K==0&&dark.bounds->intersection.upper_K==0&&dark.bounds->corrected_error_upper_K==0,"zero functional");
}
