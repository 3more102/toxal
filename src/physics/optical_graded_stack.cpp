#include "toxal/physics/optical_graded_stack.hpp"
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>
namespace toxal::optics {
namespace {
constexpr std::size_t max_layers=1048576;
bool positive(double x){return std::isfinite(x)&&x>0;}
void validate(Complex e){
    if(!positive(e.real())||!std::isfinite(e.imag())||e.imag()<0)
        throw std::invalid_argument("graded profile requires passive positive-real endpoint permittivities");
}
Complex sample(const LinearDielectricProfile&p,double x){
    return passive_index({std::lerp(p.epsilon_left.real(),p.epsilon_right.real(),x),
        std::lerp(p.epsilon_left.imag(),p.epsilon_right.imag(),x)});
}
std::size_t factor(GradedStackMethod m){
    if(m==GradedStackMethod::MidpointSecondOrder)return 1;
    if(m==GradedStackMethod::CommutatorFreeFourthOrder)return 2;
    throw std::invalid_argument("unknown graded-stack method");
}
std::size_t nonzero_profiles(std::span<const LinearDielectricProfile> p){
    std::size_t count=0;
    for(const auto& v:p){
        validate(v.epsilon_left);validate(v.epsilon_right);
        if(!std::isfinite(v.thickness_m)||v.thickness_m<0)
            throw std::invalid_argument("graded profile thickness must be finite nonnegative");
        count+=v.thickness_m>0;
    }
    return count;
}
bool fits(std::size_t n,std::size_t count,std::size_t f){
    return n>0&&n<=max_layers/f&&(count==0||count<=max_layers/(f*n));
}
}
LogStackResult solve_graded_dielectric_log_stack(double lambda,double ni,double ne,
    std::span<const LinearDielectricProfile> profiles,std::size_t n,GradedStackMethod method){
    const auto f=factor(method),count=nonzero_profiles(profiles);
    if(!fits(n,count,f))throw std::invalid_argument("graded profile expansion exceeds layer budget");
    std::vector<Layer> layers;layers.reserve(count*n*f);
    for(const auto&p:profiles){
        if(p.thickness_m==0)continue;
        const double h=p.thickness_m/static_cast<double>(n);
        const double width=h/static_cast<double>(f);
        if(!(width>0))throw std::overflow_error("graded sublayer width underflow");
        for(std::size_t j=0;j<n;++j){
            const double x=static_cast<double>(j),den=static_cast<double>(n);
            if(f==1)layers.push_back({sample(p,(x+.5)/den),width});
            else{
                // Linear profile generator A(x): the fourth order CF Magnus
                // pair is equivalent to positive half-width propagators at
                // effective nodes 1/6,5/6 (all samples stay inside profile).
                layers.push_back({sample(p,(x+1./6)/den),width});
                layers.push_back({sample(p,(x+5./6)/den),width});
            }
        }
    }
    return normal_incidence_log_stack(lambda,ni,ne,layers);
}
GradedRefinementResult refine_graded_dielectric_log_stack(double lambda,double ni,double ne,
    std::span<const LinearDielectricProfile> profiles,const GradedRefinementOptions&o){
    const auto f=factor(o.method),count=nonzero_profiles(profiles);
    if(!fits(o.initial_subdivisions,count,f)||o.maximum_subdivisions<o.initial_subdivisions||
        !positive(o.reflection_tolerance)||!positive(o.log_transmittance_tolerance)||!positive(o.phase_tolerance_rad))
        throw std::invalid_argument("graded refinement requires positive finite tolerances and valid initial budget");
    GradedRefinementResult result;
    result.subdivisions_per_profile=o.initial_subdivisions;result.evaluations=1;
    result.response=solve_graded_dielectric_log_stack(lambda,ni,ne,profiles,result.subdivisions_per_profile,o.method);
    result.reflection_difference=result.log_transmittance_difference=result.phase_difference_rad=std::numeric_limits<double>::infinity();
    unsigned consecutive=0;
    while(result.subdivisions_per_profile<=o.maximum_subdivisions/2&&fits(result.subdivisions_per_profile*2,count,f)){
        const auto next=result.subdivisions_per_profile*2;
        const auto r=solve_graded_dielectric_log_stack(lambda,ni,ne,profiles,next,o.method);
        result.reflection_difference=std::abs(r.reflection-result.response.reflection);
        result.log_transmittance_difference=std::abs(r.log_transmittance-result.response.log_transmittance);
        result.phase_difference_rad=std::abs(std::remainder(r.transmission_phase_rad-result.response.transmission_phase_rad,2*std::numbers::pi_v<double>));
        result.response=r;result.subdivisions_per_profile=next;++result.evaluations;
        if(result.reflection_difference<=o.reflection_tolerance&&result.log_transmittance_difference<=o.log_transmittance_tolerance&&result.phase_difference_rad<=o.phase_tolerance_rad){
            if(++consecutive==2){result.status=GradedRefinementStatus::ConvergenceEstimate;return result;}
        }else consecutive=0;
    }
    return result;
}
}
