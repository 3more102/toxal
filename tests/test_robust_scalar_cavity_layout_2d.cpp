#include "robust_scalar_cavity_layout_fixture.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace fixture;
void check(bool b,const char*m){if(!b)throw std::runtime_error(m);}
int main(){try{
 auto m=mesh();auto o=options(m,0);auto e=eigen();
 std::vector<double> x{.3,.6,.3};auto r=evaluate_robust_scalar_cavity_layout_2d(m,x,o,e);
 check(r.scenarios.size()==3&&r.smooth_max_objective>=r.worst_objective&&r.smooth_max_objective<=r.worst_objective+r.smooth_excess_bound+1e-14,"smooth bound");
 for(size_t i=0;i<o.scenarios.size();i++)check(std::abs(r.scenarios[i].realized_area_fraction-o.scenarios[i].realized_area_fraction)<1e-12,"scenario area");
 auto a=x,b=x;a[0]+=1e-4;a[1]-=1e-4;b[0]-=1e-4;b[1]+=1e-4;
 auto aa=evaluate_robust_scalar_cavity_layout_2d(m,a,o,e),bb=evaluate_robust_scalar_cavity_layout_2d(m,b,o,e);
 check(std::abs((aa.smooth_max_objective-bb.smooth_max_objective)/2e-4-r.gradient[0]+r.gradient[1])<1e-6,"chain gradient");
 auto q=o;q.scenarios={{o.nominal.low_permittivity,o.nominal.high_permittivity,.4}};
 auto single=evaluate_robust_scalar_cavity_layout_2d(m,x,q,e);auto nominal=evaluate_scalar_cavity_layout_2d(m,x,q.nominal,e);
 check(single.smooth_max_objective==nominal.objective&&single.worst_objective==nominal.objective&&single.smooth_excess_bound==0,"singleton exact native objective");
 for(size_t j=0;j<x.size();j++)check(std::abs(single.gradient[j]-nominal.gradient[j])<1e-15,"singleton gradient");
 auto result=optimize_robust_scalar_cavity_layout_2d(m,o,e);
 check(result.accepted_steps>0&&result.evaluation.smooth_max_objective<result.trials.front().smooth_max_objective,"robust improvement");
 double prev=result.trials.front().smooth_max_objective;
 for(size_t i=1;i<result.trials.size();i++){const auto t=result.trials[i];check(std::abs(t.nominal_area_fraction-.4)<1e-12,"nominal area");if(t.accepted){check(t.smooth_max_objective<prev&&!t.gap_rejected,"accepted monotone");prev=t.smooth_max_objective;}}
 q=o;q.maximum_scenario_evaluations=3;auto budget=optimize_robust_scalar_cavity_layout_2d(m,q,e);
 check(budget.scenario_evaluations==3&&budget.stop_reason==RobustScalarCavityLayoutStop2D::ScenarioBudgetReached&&budget.accepted_steps==0,"budget stops without partial scenario");
 q=o;q.nominal.high_material_area_fraction=0;auto zero=optimize_robust_scalar_cavity_layout_2d(m,q,e);check(zero.accepted_steps==0&&zero.stop_reason==RobustScalarCavityLayoutStop2D::ProjectedStationary,"endpoint nominal allocation");
 q=o;q.scenarios.push_back({1,4,0});q.scenarios.push_back({1,4,1});auto ends=evaluate_robust_scalar_cavity_layout_2d(m,x,q,e);check(ends.scenarios[3].density_derivative==0&&ends.scenarios[4].density_derivative==0,"endpoint realizations");
 auto reject=[&](auto bad){try{(void)evaluate_robust_scalar_cavity_layout_2d(m,x,bad,e);return false;}catch(const std::invalid_argument&){return true;}};
 q=o;q.scenarios.clear();check(reject(q),"missing scenarios");q=o;q.scenarios[0].realized_area_fraction=1.1;check(reject(q),"invalid scenario area");q=o;q.smoothing_temperature=0;check(reject(q),"invalid smoothing");q=o;q.nominal.min_relative_gap=10;check(reject(q),"scenario gap reject");
 std::cout<<"Native robust finite scenarios, affine area, chain gradient, singleton, budgets and mode-gap controls passed\n";
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
