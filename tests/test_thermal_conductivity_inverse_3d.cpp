#include "test_framework.hpp"
#include "toxal/fem/thermal_conductivity_inverse_3d.hpp"
#include <cmath>
#include <limits>
using namespace toxal::fem;
using namespace toxal::linalg;
namespace {
double exact(double x,double k0,double k1,double left,double right,double q){
 double g=(left-right-q*(.125/k0+.375/k1))/(.5/k0+.5/k1);
 double a=std::min(x,.5);return left-(g*a+q*a*a/2)/k0-(g*(x-a)+q*(x*x-a*a)/2)/k1;
}
std::vector<ThermalInverseExperiment3D> fixture(ThermalConductivityInverseOptions3D& o){
 auto mesh=make_box_mesh_3d(0,1,0,.5,0,.5,4,2,2).mesh;
 o.lower={.8,.8};o.upper={8,8};o.prior={3,3};o.initial={3,3};o.max_iterations=100;o.projected_tolerance=1e-6;
 for(auto t:mesh.elements){double x=0;for(auto i:t)x+=mesh.nodes[i].x/4;o.cell_groups.push_back(x<.5?0:1);}
 std::vector<ThermalInverseExperiment3D> states;
 for(int s=0;s<2;++s){ThermalInverseExperiment3D e;e.model.mesh=mesh;auto right=s==0?310.:300.;double q=s==0?0.:20.;
  e.model.cell_source.assign(mesh.elements.size(),q);
  for(std::size_t i=0;i<mesh.nodes.size();++i){auto p=mesh.nodes[i];if(p.x==0||p.x==1)e.model.dirichlet_constraints.push_back({i,p.x==0?300.:right});
   if(p.y==.25&&p.z==.25&&p.x>0&&p.x<1)e.observations.push_back({i,exact(p.x,2,6,300,right,q),1});}
  states.push_back(std::move(e));
 }return states;
}
SolverOptions solver(){return {2000,1e-12,1e-13,PreconditionerType::Jacobi};}
template<class F>void rejects(F f){bool b=false;try{f();}catch(const std::invalid_argument&){b=true;}TOXAL_REQUIRE(b);}
}
TOXAL_TEST(thermal_inverse_two_state_gradient_and_regularization){
 ThermalConductivityInverseOptions3D o;auto e=fixture(o);o.regularization=.03;
 std::vector<double> k{3,4};
 auto r=evaluate_thermal_conductivity_observations_3d(e,k,o,solver());
 TOXAL_REQUIRE(r.direct_solves==2&&r.sensitivity_calls==2);
 for(std::size_t j=0;j<k.size();++j){auto p=k,m=k;p[j]+=1e-4;m[j]-=1e-4;
  auto a=evaluate_thermal_conductivity_observations_3d(e,p,o,solver());
  auto b=evaluate_thermal_conductivity_observations_3d(e,m,o,solver());
  TOXAL_REQUIRE_NEAR(r.gradient[j],(a.objective-b.objective)/2e-4,1e-6);}
}
TOXAL_TEST(thermal_inverse_recovers_noiseless_two_groups){
 ThermalConductivityInverseOptions3D o;auto e=fixture(o);
 auto r=fit_thermal_conductivity_3d(e,o,solver());
 TOXAL_REQUIRE(r.stop_reason==ThermalInverseStop3D::ProjectedStationary);
 TOXAL_REQUIRE_NEAR(r.group_conductivity[0],2,1e-4);
 TOXAL_REQUIRE_NEAR(r.group_conductivity[1],6,3e-4);
 double old=r.trials.front().objective;
 for(std::size_t i=1;i<r.trials.size();++i){auto& t=r.trials[i];for(auto k:t.conductivity)TOXAL_REQUIRE(k>=.8&&k<=8);if(t.accepted){TOXAL_REQUIRE(t.objective<old);old=t.objective;}}
 TOXAL_REQUIRE(r.sensitivity_calls==e.size()*(r.accepted_steps+1));
}
TOXAL_TEST(thermal_inverse_fixed_observations_regularization_and_bounds){
 ThermalConductivityInverseOptions3D o;auto e=fixture(o);e.resize(1);
 e[0].observations={{0,301,1}};
 o.regularization=.2;o.prior={2,5};
 auto r=fit_thermal_conductivity_3d(e,o,solver());
 TOXAL_REQUIRE_NEAR(r.group_conductivity[0],2,1e-5);
 TOXAL_REQUIRE_NEAR(r.group_conductivity[1],5,1e-5);
 TOXAL_REQUIRE_NEAR(r.evaluation.data_misfit,.5,1e-14);
 o.regularization=0;auto z=fit_thermal_conductivity_3d(e,o,solver());
 TOXAL_REQUIRE(z.accepted_steps==0&&z.stop_reason==ThermalInverseStop3D::ProjectedStationary);
}
TOXAL_TEST(thermal_inverse_rejects_invalid_experiment_and_partition){
 ThermalConductivityInverseOptions3D o;auto e=fixture(o);
 auto bad=e;bad[1].model.mesh.nodes[0].x+=.01;
 rejects([&]{(void)fit_thermal_conductivity_3d(bad,o,solver());});
 bad=e;bad[0].observations.push_back(bad[0].observations[0]);
 rejects([&]{(void)fit_thermal_conductivity_3d(bad,o,solver());});
 bad=e;bad[0].observations[0].weight=-1;
 rejects([&]{(void)fit_thermal_conductivity_3d(bad,o,solver());});
 auto inv=o;inv.cell_groups.assign(inv.cell_groups.size(),0);
 rejects([&]{(void)fit_thermal_conductivity_3d(e,inv,solver());});
 inv=o;inv.lower[0]=0;rejects([&]{(void)fit_thermal_conductivity_3d(e,inv,solver());});
}
