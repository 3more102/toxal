#include "test_framework.hpp"
#include "toxal/fvm/transient_scalar_transport_2d.hpp"
#include <algorithm>
#include <numbers>
#include <limits>

namespace {
using namespace toxal::fvm;
const auto schemes={ScalarTransportFlux1D::Upwind,ScalarTransportFlux1D::ExponentialFitted};
const auto integrators={ScalarTransportTime1D::ForwardEuler,ScalarTransportTime1D::SSPRK2};
TransientScalarTransport2DProblem problem(std::size_t nx=5,std::size_t ny=7) {
    TransientScalarTransport2DProblem p;
    p.nx=nx;p.ny=ny;p.width_m=1;p.height_m=1.4;
    p.velocity_x_m_s=.3;p.velocity_y_m_s=-.2;
    p.diffusivity_x_m2_s=.02;p.diffusivity_y_m2_s=.03;p.duration_s=.1;
    p.initial_concentration.resize(nx*ny,.4);return p;
}
}
TOXAL_TEST(scalar_transport_2d_constant_and_face_units) {
    for(auto scheme:schemes)for(auto time:integrators){
        auto p=problem();p.flux=scheme;p.integrator=time;
        const auto r=solve_transient_scalar_transport_2d(p);
        for(double v:r.concentration)TOXAL_REQUIRE_NEAR(v,.4,1e-15);
        for(double v:r.x_face_transport_m2)TOXAL_REQUIRE_NEAR(v,.4*.3*.1*1.4/7,1e-15);
        for(double v:r.y_face_transport_m2)TOXAL_REQUIRE_NEAR(v,.4*(-.2)*.1/5,1e-15);
        TOXAL_REQUIRE_NEAR(r.mass_drift_m2,0,1e-15);
    }
}
TOXAL_TEST(scalar_transport_2d_unsplit_cfl_and_corner_pulse_ledger) {
    for(auto scheme:schemes)for(auto time:integrators){
        auto p=problem();p.flux=scheme;p.integrator=time;p.max_cfl=1;
        p.velocity_x_m_s=12;p.velocity_y_m_s=-10;
        std::fill(p.initial_concentration.begin(),p.initial_concentration.end(),0);
        p.initial_concentration[0]=1;
        const auto r=solve_transient_scalar_transport_2d(p);
        TOXAL_REQUIRE(r.actual_cfl<=1);
        TOXAL_REQUIRE_NEAR(r.final_integrated_concentration_m2,1.4/35,2e-15);
        double defect=0;
        for(std::size_t j=0;j<7;++j)for(std::size_t i=0;i<5;++i){
            const auto c=i+5*j,w=(i+4)%5+5*j,s=i+5*((j+6)%7);
            TOXAL_REQUIRE(r.concentration[c]>=0&&r.concentration[c]<=1);
            const double d=1.4/35*(r.concentration[c]-p.initial_concentration[c])+
                r.x_face_transport_m2[c]-r.x_face_transport_m2[w]+
                r.y_face_transport_m2[c]-r.y_face_transport_m2[s];
            defect=std::max(defect,std::abs(d));
        }
        TOXAL_REQUIRE_NEAR(defect,r.max_cell_balance_defect_m2,1e-16);
        TOXAL_REQUIRE(defect<1e-14);
    }
}
TOXAL_TEST(scalar_transport_2d_axis_swap_covariance_and_ledger) {
    auto p=problem();
    for(std::size_t i=0;i<p.initial_concentration.size();++i)p.initial_concentration[i]=static_cast<double>(i%9)/8.;
    for(auto scheme:schemes)for(auto time:integrators){
        p.flux=scheme;p.integrator=time;const auto a=solve_transient_scalar_transport_2d(p);
        auto q=p;std::swap(q.nx,q.ny);std::swap(q.width_m,q.height_m);
        std::swap(q.velocity_x_m_s,q.velocity_y_m_s);std::swap(q.diffusivity_x_m2_s,q.diffusivity_y_m2_s);
        for(std::size_t j=0;j<p.ny;++j)for(std::size_t i=0;i<p.nx;++i)
            q.initial_concentration[j+q.nx*i]=p.initial_concentration[i+p.nx*j];
        const auto b=solve_transient_scalar_transport_2d(q);
        TOXAL_REQUIRE(a.steps==b.steps);
        for(std::size_t j=0;j<p.ny;++j)for(std::size_t i=0;i<p.nx;++i){
            const auto c=i+p.nx*j,d=j+q.nx*i;
            TOXAL_REQUIRE_NEAR(a.concentration[c],b.concentration[d],1e-15);
            TOXAL_REQUIRE_NEAR(a.x_face_transport_m2[c],b.y_face_transport_m2[d],1e-15);
            TOXAL_REQUIRE_NEAR(a.y_face_transport_m2[c],b.x_face_transport_m2[d],1e-15);
        }
    }
}
TOXAL_TEST(scalar_transport_2d_continuum_manufactured_wave_refines_first_and_second_order) {
    using std::numbers::pi;
    for(auto scheme:schemes) {
        double previous=0,last_order=0;
        for(std::size_t n:{8u,16u,32u,64u}){
            auto p=problem(n,n);p.flux=scheme;
            const double kx=2*pi/p.width_m,ky=2*pi/p.height_m;
            for(std::size_t j=0;j<n;++j)for(std::size_t i=0;i<n;++i)
                p.initial_concentration[i+n*j]=.4+.3*std::cos(2*pi*(static_cast<double>(i+j)+1)/static_cast<double>(n));
            const auto r=solve_transient_scalar_transport_2d(p);
            const double amp=.3*std::exp(-p.duration_s*(p.diffusivity_x_m2_s*kx*kx+p.diffusivity_y_m2_s*ky*ky));
            const double shift=p.duration_s*(p.velocity_x_m_s*kx+p.velocity_y_m_s*ky);
            double error=0;
            for(std::size_t j=0;j<n;++j)for(std::size_t i=0;i<n;++i){
                const double exact=.4+amp*std::cos(2*pi*(static_cast<double>(i+j)+1)/static_cast<double>(n)-shift);
                error=std::max(error,std::abs(r.concentration[i+n*j]-exact));
            }
            if(previous){TOXAL_REQUIRE(error<previous);last_order=std::log2(previous/error);}
            previous=error;
        }
        TOXAL_REQUIRE(last_order>(scheme==ScalarTransportFlux1D::Upwind?.85:1.7));
    }
}
TOXAL_TEST(scalar_transport_2d_rejects_bad_grid_orientation_and_work_limit) {
    auto reject=[](auto p){
        bool rejected=false;try{(void)solve_transient_scalar_transport_2d(p);}
        catch(const std::invalid_argument&){rejected=true;}catch(const std::range_error&){rejected=true;}
        TOXAL_REQUIRE(rejected);
    };
    auto p=problem();p.nx=0;reject(p);
    p=problem();p.ny=std::numeric_limits<std::size_t>::max();reject(p);
    p=problem();p.diffusivity_y_m2_s=0;reject(p);
    p=problem();p.initial_concentration.pop_back();reject(p);
    p=problem();p.max_stage_cell_updates=34;reject(p);
    p=problem();p.max_cfl=2;reject(p);
}
