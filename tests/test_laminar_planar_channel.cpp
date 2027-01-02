#include "test_framework.hpp"
#include "toxal/fvm/laminar_planar_channel.hpp"
#include <algorithm>
#include <limits>

namespace {using namespace toxal::fvm;}
TOXAL_TEST(laminar_channel_couette_poiseuille_exact_centers_faces_and_averages) {
    for(std::size_t n:{1u,3u,16u,127u})for(double G:{-8.,0.,8.}){
        const double H=2,mu=3,l=-1,u=2,h=H/static_cast<double>(n);
        auto r=solve_laminar_planar_channel({H,G,l,u,std::vector<double>(n,mu)});
        const auto exact=[&](double y){return l+(u-l)*y/H-G*y*(H-y)/(2*mu);};
        for(std::size_t i=0;i<n;++i){
            const double y=(static_cast<double>(i)+.5)*h;
            TOXAL_REQUIRE_NEAR(r.cell_center_velocity_m_s[i],exact(y),2e-14);
            TOXAL_REQUIRE_NEAR(r.cell_average_velocity_m_s[i],exact(y)+G*h*h/(24*mu),2e-14);
        }
        for(std::size_t i=0;i<=n;++i){
            const double y=static_cast<double>(i)*h;
            TOXAL_REQUIRE_NEAR(r.face_velocity_m_s[i],exact(y),2e-14);
            TOXAL_REQUIRE_NEAR(r.face_shear_Pa[i],mu*(u-l)/H+G*(y-H/2),2e-14);
        }
        TOXAL_REQUIRE_NEAR(r.volume_flow_per_unit_span_m2_s,H*(l+u)/2-G*H*H*H/(12*mu),2e-14);
        TOXAL_REQUIRE(r.max_cell_momentum_defect_Pa<1e-14);
    }
}
TOXAL_TEST(laminar_channel_layered_couette_continuous_velocity_and_shear) {
    const auto r=solve_laminar_planar_channel({1,0,0,1,{1,2}});
    TOXAL_REQUIRE_NEAR(r.face_velocity_m_s[1],2./3.,1e-15);
    TOXAL_REQUIRE_NEAR(r.cell_center_velocity_m_s[0],1./3.,1e-15);
    TOXAL_REQUIRE_NEAR(r.cell_center_velocity_m_s[1],5./6.,1e-15);
    for(double tau:r.face_shear_Pa)TOXAL_REQUIRE_NEAR(tau,4./3.,1e-15);
    TOXAL_REQUIRE_NEAR(r.volume_flow_per_unit_span_m2_s,7./12.,1e-15);
}
TOXAL_TEST(laminar_channel_viscosity_layers_reverse_covariance) {
    const LaminarPlanarChannelProblem p{1.4,-11,-1,2,{2,4,.5,8,1}};
    const auto a=solve_laminar_planar_channel(p);
    auto q=p;std::swap(q.lower_wall_velocity_m_s,q.upper_wall_velocity_m_s);
    std::reverse(q.dynamic_viscosity_Pa_s.begin(),q.dynamic_viscosity_Pa_s.end());
    const auto b=solve_laminar_planar_channel(q);
    for(std::size_t i=0;i<5;++i){
        TOXAL_REQUIRE_NEAR(a.cell_center_velocity_m_s[i],b.cell_center_velocity_m_s[4-i],1e-14);
        TOXAL_REQUIRE_NEAR(a.cell_average_velocity_m_s[i],b.cell_average_velocity_m_s[4-i],1e-14);
    }
    for(std::size_t i=0;i<6;++i){
        TOXAL_REQUIRE_NEAR(a.face_velocity_m_s[i],b.face_velocity_m_s[5-i],1e-14);
        TOXAL_REQUIRE_NEAR(a.face_shear_Pa[i],-b.face_shear_Pa[5-i],1e-14);
    }
    TOXAL_REQUIRE_NEAR(a.volume_flow_per_unit_span_m2_s,b.volume_flow_per_unit_span_m2_s,1e-14);
}
TOXAL_TEST(laminar_channel_cellwise_smooth_viscosity_converges_second_order) {
    double previous=0,last_order=0;
    for(std::size_t n:{8u,16u,32u,64u,128u}){
        LaminarPlanarChannelProblem p{1,0,0,1,std::vector<double>(n)};
        for(std::size_t i=0;i<n;++i)p.dynamic_viscosity_Pa_s[i]=1+(static_cast<double>(i)+.5)/static_cast<double>(n);
        const auto r=solve_laminar_planar_channel(p);
        double error=0;
        for(std::size_t i=0;i<n;++i){
            const double y=(static_cast<double>(i)+.5)/static_cast<double>(n);
            error=std::max(error,std::abs(r.cell_center_velocity_m_s[i]-std::log1p(y)/std::log(2.)));
        }
        if(previous){TOXAL_REQUIRE(error<previous);last_order=std::log2(previous/error);}
        previous=error;
    }
    TOXAL_REQUIRE(last_order>1.9);
}
TOXAL_TEST(laminar_channel_invalid_viscosity_or_domain_rejected) {
    auto p=LaminarPlanarChannelProblem{1,-1,0,0,{1}};
    auto reject=[](auto q){
        bool rejected=false;
        try{(void)solve_laminar_planar_channel(q);}catch(const std::invalid_argument&){rejected=true;}
        TOXAL_REQUIRE(rejected);
    };
    auto q=p;q.channel_height_m=0;reject(q);
    q=p;q.dynamic_viscosity_Pa_s.clear();reject(q);
    q=p;q.dynamic_viscosity_Pa_s[0]=0;reject(q);
    q=p;q.dp_dx_Pa_m=std::numeric_limits<double>::quiet_NaN();reject(q);
    q=p;q.upper_wall_velocity_m_s=std::numeric_limits<double>::infinity();reject(q);
}
