#include "test_framework.hpp"

#include "toxal/fvm/steady_heat_3d.hpp"
#include "../src/fvm/cartesian_heat_multigrid.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <span>
#include <vector>

namespace {
using namespace toxal::fvm;
using toxal::linalg::PreconditionerType;
const toxal::linalg::SolverOptions strict{4000,2e-13,1e-15,PreconditionerType::IncompleteCholesky0};
const toxal::linalg::SolverOptions mg_controls{4000,2e-13,1e-15,PreconditionerType::None};

HeatBoundary3D fixed3(double t) {
    return {HeatBoundaryKind::Temperature,[=](double,double,double){return t;},0};
}
HeatBoundary3D flux3(double q) {
    return {HeatBoundaryKind::OutwardFlux,[=](double,double,double){return q;},0};
}
SteadyHeat3DProblem box3(std::size_t nx,std::size_t ny,std::size_t nz) {
    SteadyHeat3DProblem p;
    p.nx=nx; p.ny=ny; p.nz=nz;
    p.width_m=p.height_m=p.depth_m=1;
    p.conductivity_W_m_K.assign(nx*ny*nz,1);
    return p;
}
} // namespace

TOXAL_TEST(fvm_heat_3d_affine_mixed_boundaries_conserve_signed_faces_in_each_axis) {
    constexpr double k=2.5,bx=2,by=-3,bz=4,h=6;
    auto p=box3(9,7,1);
    p.width_m=.9; p.height_m=1.4; p.depth_m=.3;
    const auto exact=[](double x,double y,double z){return 300+bx*x+by*y+bz*z;};
    p.conductivity_W_m_K.assign(p.nx*p.ny*p.nz,k);
    std::size_t x_low_evals=0,z_high_evals=0;
    p.boundary[0]={HeatBoundaryKind::Temperature,[&](double x,double y,double z) {
        TOXAL_REQUIRE_NEAR(x,0,0);
        ++x_low_evals;
        return exact(x,y,z);
    },0};
    p.boundary[1]=flux3(-k*bx);
    p.boundary[2]=flux3(k*by);
    p.boundary[3]=flux3(-k*by);
    p.boundary[4]=flux3(k*bz);
    p.boundary[5]={HeatBoundaryKind::Convection,[&](double x,double y,double z) {
        TOXAL_REQUIRE_NEAR(z,p.depth_m,0);
        ++z_high_evals;
        return exact(x,y,z)+k*bz/h;
    },h};
    const auto r=solve_steady_heat_3d(p,strict);
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE(x_low_evals==p.ny*p.nz && z_high_evals==p.nx*p.ny);
    const auto dx=p.width_m/static_cast<double>(p.nx);
    const auto dy=p.height_m/static_cast<double>(p.ny);
    const auto dz=p.depth_m/static_cast<double>(p.nz);
    for (std::size_t j=0;j<p.ny;++j)
        for (std::size_t i=0;i<p.nx;++i) {
            const auto t=exact((static_cast<double>(i)+.5)*dx,(static_cast<double>(j)+.5)*dy,.5*dz);
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[i+p.nx*j],t,4e-10);
        }
    TOXAL_REQUIRE(r.x_face_heat_W.size()==(p.nx+1)*p.ny*p.nz);
    TOXAL_REQUIRE(r.y_face_heat_W.size()==p.nx*(p.ny+1)*p.nz);
    TOXAL_REQUIRE(r.z_face_heat_W.size()==p.nx*p.ny*(p.nz+1));
    for (double v:r.x_face_heat_W) TOXAL_REQUIRE_NEAR(v,-k*bx*dy*dz,4e-10);
    for (double v:r.y_face_heat_W) TOXAL_REQUIRE_NEAR(v,-k*by*dx*dz,4e-10);
    for (double v:r.z_face_heat_W) TOXAL_REQUIRE_NEAR(v,-k*bz*dx*dy,4e-10);
    TOXAL_REQUIRE_NEAR(r.generated_heat_W,0,0);
    TOXAL_REQUIRE_NEAR(r.outward_heat_W,0,4e-10);
    TOXAL_REQUIRE(r.max_cell_balance_defect_W<4e-10);
}

TOXAL_TEST(fvm_heat_3d_layered_material_uses_the_correct_interface_resistance) {
    auto p=box3(5,3,8);
    p.width_m=.7; p.height_m=.8; p.depth_m=2;
    p.boundary[4]=fixed3(310);
    p.boundary[5]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},4};
    const auto nxy=p.nx*p.ny;
    for (std::size_t c=0;c<p.conductivity_W_m_K.size();++c)
        p.conductivity_W_m_K[c]=c/nxy<3?.5:20;
    p.geometric_multigrid=true;
    const auto r=solve_steady_heat_3d(p,mg_controls);
    TOXAL_REQUIRE(r.linear_solver.converged);
    const double split=.75;
    const auto density=20/(split/.5+(p.depth_m-split)/20+1./4);
    const auto face_area=p.width_m*p.height_m/static_cast<double>(nxy);
    for (std::size_t c=0;c<r.linear_solver.solution.size();++c) {
        const auto z=(static_cast<double>(c/nxy)+.5)*.25;
        const auto exact=310-density*(std::min(z,split)/.5+std::max(z-split,0.)/20);
        TOXAL_REQUIRE_NEAR(r.linear_solver.solution[c],exact,3e-10);
    }
    for (double v:r.x_face_heat_W) TOXAL_REQUIRE_NEAR(v,0,4e-10);
    for (double v:r.y_face_heat_W) TOXAL_REQUIRE_NEAR(v,0,4e-10);
    for (double v:r.z_face_heat_W) TOXAL_REQUIRE_NEAR(v,density*face_area,4e-10);
    TOXAL_REQUIRE_NEAR(r.outward_heat_W,0,4e-10);
    TOXAL_REQUIRE(r.max_cell_balance_defect_W<4e-10);
}

TOXAL_TEST(fvm_heat_3d_manufactured_sine_converges_in_all_axes) {
    constexpr auto pi=std::numbers::pi_v<double>;
    double previous=0;
    for (const auto n:{8u,16u,32u}) {
        auto p=box3(n,n,n);
        p.boundary.fill(fixed3(0));
        p.source_W_m3.resize(n*n*n);
        std::vector<double> exact(n*n*n);
        const auto half=pi/(2*n);
        const auto a=std::sin(half)/half,b=std::sin(2*half)/(2*half);
        for (std::size_t k=0;k<n;++k)
            for (std::size_t j=0;j<n;++j)
                for (std::size_t i=0;i<n;++i) {
                    const auto phase=[&](std::size_t q) {return pi*(static_cast<double>(q)+.5)/n;};
                    const auto xyp=std::sin(phase(i))*std::sin(phase(j));
                    const auto low=xyp*std::sin(phase(k)),high=.3*xyp*std::sin(2*phase(k));
                    const auto c=i+n*(j+n*k);
                    exact[c]=low+high;
                    p.source_W_m3[c]=3*pi*pi*low*a*a*a+6*pi*pi*high*a*a*b;
                }
        p.geometric_multigrid=true;
        const auto r=solve_steady_heat_3d(p,mg_controls);
        TOXAL_REQUIRE(r.linear_solver.converged);
        long double sq=0;
        for (std::size_t c=0;c<exact.size();++c) {
            const auto e=r.linear_solver.solution[c]-exact[c];
            sq+=static_cast<long double>(e)*e;
        }
        const auto rms=std::sqrt(static_cast<double>(sq/exact.size()));
        if (previous>0) TOXAL_REQUIRE(previous/rms>3.90 && previous/rms<4.15);
        previous=rms;
        TOXAL_REQUIRE_NEAR(r.generated_heat_W,24/pi,2e-12);
        TOXAL_REQUIRE_NEAR(r.outward_heat_W,24/pi,2e-11);
        TOXAL_REQUIRE(r.max_cell_balance_defect_W<1e-12);
        std::cout << std::setprecision(12) << "FVM_3D_SINE n=" << n << " rms_K=" << rms
                  << " global_W=" << r.signed_balance_defect_W
                  << " local_W=" << r.max_cell_balance_defect_W << '\n';
    }
}

TOXAL_TEST(fvm_heat_3d_rejects_singular_invalid_and_incomplete_cases) {
    auto p=box3(3,4,5);
    const auto rejects=[&]<class Exception>() {
        try { (void)solve_steady_heat_3d(p,strict); }
        catch (const Exception&) { return true; }
        return false;
    };
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    p.boundary[0]=fixed3(std::numeric_limits<double>::quiet_NaN());
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    p.boundary[0]=fixed3(310);
    p.conductivity_W_m_K[0]=0;
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    p.conductivity_W_m_K[0]=1;
    p.boundary[5]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},0};
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    p.boundary[5]=fixed3(290);
    auto cap=strict;
    cap.max_iterations=1;
    cap.preconditioner=PreconditionerType::None;
    const auto failed=solve_steady_heat_3d(p,cap);
    TOXAL_REQUIRE(!failed.linear_solver.converged);
    TOXAL_REQUIRE(failed.x_face_heat_W.empty() && failed.y_face_heat_W.empty() && failed.z_face_heat_W.empty());
    p.geometric_multigrid=true;
    TOXAL_REQUIRE(rejects.operator()<std::invalid_argument>());
    const auto mg_capped=solve_steady_heat_3d(p,cap);
    TOXAL_REQUIRE(!mg_capped.linear_solver.converged && mg_capped.z_face_heat_W.empty());
    p.geometric_multigrid=false;
    p.nx=std::numeric_limits<std::size_t>::max()/2;
    TOXAL_REQUIRE(rejects.operator()<std::length_error>());
}

TOXAL_TEST(fvm_heat_3d_multigrid_inverse_action_is_positive_symmetric_and_fixed) {
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    constexpr std::size_t nx=7,ny=5,nz=9,n=nx*ny*nz,nxy=nx*ny;
    std::vector<Triplet> entries;
    std::vector<double> diag(n,.375),u(n),v(n),mu(n),mv(n),sum(n),ms(n),repeat(n);
    const auto edge=[&](std::size_t i,std::size_t j,double g) {
        entries.push_back({i,j,-g}); entries.push_back({j,i,-g});
        diag[i]+=g; diag[j]+=g;
    };
    for (std::size_t i=0;i<n;++i) {
        if (i%nx+1<nx) edge(i,i+1,1+static_cast<double>(i%3));
        if ((i/nx)%ny+1<ny) edge(i,i+nx,1+static_cast<double>(i%7));
        if (i/nxy+1<nz) edge(i,i+nxy,1+static_cast<double>(i%11));
    }
    for (std::size_t i=0;i<n;++i) {
        entries.push_back({i,i,diag[i]});
        u[i]=std::sin(static_cast<double>(i));
        v[i]=std::cos(.37*static_cast<double>(i))+.1;
        sum[i]=u[i]+v[i];
    }
    toxal::fvm::detail::CartesianHeatMultigridN<3> hierarchy(CsrMatrix::from_triplets(n,n,entries),{nx,ny,nz});
    const auto h=hierarchy.action();
    h.apply(h.context,u,mu); h.apply(h.context,v,mv);
    h.apply(h.context,sum,ms); h.apply(h.context,u,repeat);
    TOXAL_REQUIRE(mu==repeat);
    long double uv=0,vu=0,uu=0,vv=0;
    for (std::size_t i=0;i<n;++i) {
        uv+=static_cast<long double>(u[i])*mv[i];
        vu+=static_cast<long double>(v[i])*mu[i];
        uu+=static_cast<long double>(u[i])*mu[i];
        vv+=static_cast<long double>(v[i])*mv[i];
        TOXAL_REQUIRE_NEAR(ms[i],mu[i]+mv[i],2e-15);
    }
    TOXAL_REQUIRE_NEAR(uv,vu,2e-13);
    TOXAL_REQUIRE(uu>0 && vv>0);
}

TOXAL_TEST(fvm_heat_3d_multigrid_rejects_unpaired_or_unequal_edges) {
    using toxal::fvm::detail::CartesianHeatMultigridN;
    using toxal::linalg::CsrMatrix;
    using toxal::linalg::Triplet;
    constexpr std::array<std::size_t,3> shape{1,2,1};
    const auto rejected=[&](std::vector<Triplet> values) {
        values.push_back({0,0,3.});
        values.push_back({1,1,4.});
        try {
            CartesianHeatMultigridN<3> mg(CsrMatrix::from_triplets(2,2,values),shape);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    TOXAL_REQUIRE(rejected({{1,0,-1.}}));
    TOXAL_REQUIRE(rejected({{0,1,-1.}}));
    TOXAL_REQUIRE(rejected({{0,1,-1.},{1,0,-2.}}));
    TOXAL_REQUIRE(!rejected({{0,1,-1.},{1,0,-1.}}));
}

TOXAL_TEST(fvm_heat_3d_diagonal_tensor_layered_slab_on_each_axis) {
    constexpr std::array<std::size_t,3> count{8,10,12};
    constexpr std::array<double,3> length{.4,.7,1.1};
    for (std::size_t axis=0;axis<3;++axis) {
        auto p=box3(count[0],count[1],count[2]);
        p.width_m=length[0]; p.height_m=length[1]; p.depth_m=length[2];
        const auto n=p.conductivity_W_m_K.size();
        p.conductivity_W_m_K.clear();
        for (std::size_t d=0;d<3;++d)
            p.diagonal_conductivity_W_m_K[d].assign(n,2.+static_cast<double>(d));
        auto& k=p.diagonal_conductivity_W_m_K[axis];
        const auto cut=length[axis]/2;
        constexpr double ka=.5,kb=12.,film=7.,hot=330.,ambient=290.;
        const auto flux=(hot-ambient)/(cut/ka+cut/kb+1/film);
        p.boundary[2*axis]=fixed3(hot);
        p.boundary[2*axis+1]={HeatBoundaryKind::Convection,
                            [=](double,double,double){return ambient;},film};
        for (std::size_t z=0;z<count[2];++z) for (std::size_t y=0;y<count[1];++y)
            for (std::size_t x=0;x<count[0];++x) {
                const std::array q{x,y,z};
                k[x+count[0]*(y+count[1]*z)]=q[axis]<count[axis]/2?ka:kb;
            }
        for (bool use_mg:{false,true}) {
            p.geometric_multigrid=use_mg;
            const auto r=solve_steady_heat_3d(p,use_mg?mg_controls:strict);
            TOXAL_REQUIRE(r.linear_solver.converged);
            const std::array rates{&r.x_face_heat_W,&r.y_face_heat_W,&r.z_face_heat_W};
            for (std::size_t d=0;d<3;++d) {
                const auto u=(d+1)%3,v=(d+2)%3;
                const auto area=length[u]*length[v]/static_cast<double>(count[u]*count[v]);
                for (double q:*rates[d]) TOXAL_REQUIRE_NEAR(q,d==axis?flux*area:0.,3e-9);
            }
            for (std::size_t z=0;z<count[2];++z) for (std::size_t y=0;y<count[1];++y)
                for (std::size_t x=0;x<count[0];++x) {
                    const std::array q{x,y,z};
                    const auto s=(static_cast<double>(q[axis])+.5)*length[axis]/static_cast<double>(count[axis]);
                    const auto t=hot-flux*(std::min(s,cut)/ka+std::max(0.,s-cut)/kb);
                    TOXAL_REQUIRE_NEAR(r.linear_solver.solution[x+count[0]*(y+count[1]*z)],t,3e-9);
                }
            TOXAL_REQUIRE(std::abs(r.signed_balance_defect_W)<3e-9);
            TOXAL_REQUIRE(r.max_cell_balance_defect_W<3e-9);
        }
    }
}

TOXAL_TEST(fvm_heat_3d_diagonal_tensor_requires_exactly_one_complete_positive_field_set) {
    auto p=box3(2,3,4);
    p.boundary[0]=fixed3(300);
    const auto scalar=p.conductivity_W_m_K;
    for (auto& k:p.diagonal_conductivity_W_m_K) k=scalar;
    const auto rejects=[&] {
        try { (void)solve_steady_heat_3d(p,strict); }
        catch (const std::invalid_argument&) { return true; }
        return false;
    };
    TOXAL_REQUIRE(rejects()); // both representations
    p.conductivity_W_m_K.clear();
    TOXAL_REQUIRE(solve_steady_heat_3d(p,strict).linear_solver.converged);
    p.diagonal_conductivity_W_m_K[2].pop_back();
    TOXAL_REQUIRE(rejects());
    p.diagonal_conductivity_W_m_K[2]=scalar;
    p.diagonal_conductivity_W_m_K[1][0]=0.;
    TOXAL_REQUIRE(rejects());
    p.diagonal_conductivity_W_m_K[1][0]=std::numeric_limits<double>::infinity();
    TOXAL_REQUIRE(rejects());
    p.diagonal_conductivity_W_m_K={};
    TOXAL_REQUIRE(rejects());
}

TOXAL_TEST(fvm_heat_3d_equal_diagonal_and_scalar_are_identical) {
    auto p=box3(5,4,6);
    p.boundary[0]=fixed3(300);
    p.boundary[1]=fixed3(320);
    p.source_W_m3.assign(p.conductivity_W_m_K.size(),2.5);
    for (std::size_t c=0;c<p.source_W_m3.size();++c)
        p.conductivity_W_m_K[c]=.25+static_cast<double>(c%7);
    const auto a=solve_steady_heat_3d(p,strict);
    for (auto& k:p.diagonal_conductivity_W_m_K) k=p.conductivity_W_m_K;
    p.conductivity_W_m_K.clear();
    const auto b=solve_steady_heat_3d(p,strict);
    TOXAL_REQUIRE(a.linear_solver.converged && b.linear_solver.converged);
    TOXAL_REQUIRE(a.linear_solver.solution==b.linear_solver.solution);
    TOXAL_REQUIRE(a.x_face_heat_W==b.x_face_heat_W && a.y_face_heat_W==b.y_face_heat_W &&
                 a.z_face_heat_W==b.z_face_heat_W);
    TOXAL_REQUIRE(a.signed_balance_defect_W==b.signed_balance_defect_W);
}

TOXAL_TEST(fvm_heat_3d_rectilinear_slab_exact_with_discontinuous_normal_conductivity) {
    auto p=box3(6,3,2);
    p.axis_faces_m={{{0,.02,.13,.4,.51,.8,1},{0,.1,.7,1},{0,.29,1}}};
    const auto n=p.conductivity_W_m_K.size();
    p.conductivity_W_m_K.clear();
    auto& k=p.diagonal_conductivity_W_m_K;
    k[0].resize(n); k[1].assign(n,7.); k[2].assign(n,3.);
    constexpr double cut=.4, k1=.25,k2=18.,film=9.;
    const auto q=40./(cut/k1+(1.-cut)/k2+1./film);
    for (std::size_t c=0;c<n;++c) k[0][c]=(c%p.nx<3?k1:k2);
    p.boundary[0]=fixed3(330.);
    p.boundary[1]={HeatBoundaryKind::Convection,[](double,double,double){return 290.;},film};
    const auto& x=p.axis_faces_m[0];
    const auto& y=p.axis_faces_m[1];
    const auto& z=p.axis_faces_m[2];
    for (bool mg_on:{false,true}) {
        p.geometric_multigrid=mg_on;
        const auto r=solve_steady_heat_3d(p,mg_on?mg_controls:strict);
        TOXAL_REQUIRE(r.linear_solver.converged);
        for (std::size_t l=0;l<p.nz;++l) for (std::size_t j=0;j<p.ny;++j) {
            const auto area=(z[l+1]-z[l])*(y[j+1]-y[j]);
            for (std::size_t i=0;i<=p.nx;++i) {
                TOXAL_REQUIRE_NEAR(r.x_face_heat_W[i+(p.nx+1)*(j+p.ny*l)],area*q,5e-9);
                if (i==p.nx) continue;
                const auto m=(x[i]+x[i+1])/2;
                const auto expected=330.-q*(std::min(m,cut)/k1+std::max(0.,m-cut)/k2);
                TOXAL_REQUIRE_NEAR(r.linear_solver.solution[i+p.nx*(j+p.ny*l)],expected,5e-9);
            }
        }
        for (double w:r.y_face_heat_W) TOXAL_REQUIRE_NEAR(w,0.,5e-9);
        for (double w:r.z_face_heat_W) TOXAL_REQUIRE_NEAR(w,0.,5e-9);
        TOXAL_REQUIRE(std::abs(r.signed_balance_defect_W)<5e-9);
        TOXAL_REQUIRE(r.max_cell_balance_defect_W<5e-9);
    }
}

TOXAL_TEST(fvm_heat_3d_rectilinear_rejects_bad_coordinates_before_callbacks) {
    auto p=box3(3,2,1);
    std::size_t calls=0;
    p.boundary[0]={HeatBoundaryKind::Temperature,[&](double,double,double){++calls;return 300.;},0.};
    for (const std::vector<double>& bad:{
             std::vector<double>{0,.5,1}, {0,.5,.5,1}, {0.,.6,.5,1.}, {.1,.4,.8,1.},
             {0,.4,.8,.9}, {0,.4,std::numeric_limits<double>::quiet_NaN(),1.}}) {
        p.axis_faces_m[0]=bad;
        bool rejected=false;
        try { (void)solve_steady_heat_3d(p,strict); }
        catch (const std::invalid_argument&) { rejected=true; }
        TOXAL_REQUIRE(rejected && calls==0);
    }
    p.axis_faces_m[0]={0,.4,std::nextafter(.4,1.),1.};
    bool rejected=false;
    try { (void)solve_steady_heat_3d(p,strict); }
    catch (const std::range_error&) { rejected=true; }
    TOXAL_REQUIRE(rejected && calls==0);
    p.axis_faces_m[0]={0,.02,.6,1};
    TOXAL_REQUIRE(solve_steady_heat_3d(p,strict).linear_solver.converged);
    TOXAL_REQUIRE(calls==p.ny*p.nz);
}

TOXAL_TEST(fvm_heat_3d_accepts_exact_seed_and_preserves_cold_default) {
    auto p=box3(4,2,2);
    p.boundary[0]=fixed3(300);
    p.boundary[1]=fixed3(304);
    std::vector<double> exact(16);
    for (std::size_t i=0;i<exact.size();++i)
        exact[i]=300.5+static_cast<double>(i%4);
    for (bool multigrid : {false,true}) {
        p.geometric_multigrid=multigrid;
        auto controls=multigrid ? mg_controls : strict;
        controls.relative_tolerance=0;
        controls.absolute_tolerance=1e-9;
        const auto cold=solve_steady_heat_3d(p,controls);
        const auto empty=solve_steady_heat_3d(p,controls,{});
        TOXAL_REQUIRE(cold.linear_solver.converged && cold.linear_solver.iterations>0);
        TOXAL_REQUIRE(cold.linear_solver.solution==empty.linear_solver.solution);
        TOXAL_REQUIRE(cold.x_face_heat_W==empty.x_face_heat_W);
        TOXAL_REQUIRE(cold.linear_solver.residual_norm==empty.linear_solver.residual_norm);
        const auto seed=solve_steady_heat_3d(p,controls,exact);
        TOXAL_REQUIRE(seed.linear_solver.converged && seed.linear_solver.iterations==0);
        TOXAL_REQUIRE(seed.linear_solver.solution==exact);
        TOXAL_REQUIRE_NEAR(seed.linear_solver.initial_residual_norm,0,1e-12);
        for (double power : seed.x_face_heat_W) TOXAL_REQUIRE_NEAR(power,-1,1e-12);
        TOXAL_REQUIRE_NEAR(seed.signed_balance_defect_W,0,1e-12);
    }
}

TOXAL_TEST(fvm_heat_3d_rejects_bad_seed_before_boundary_evaluation) {
    auto p=box3(2,2,2);
    std::size_t evaluations=0;
    p.boundary[0]={HeatBoundaryKind::Temperature,[&](double,double,double) {
        ++evaluations;
        return 300.0;
    },0};
    const auto rejects=[&](std::span<const double> seed) {
        try { (void)solve_steady_heat_3d(p,strict,seed); }
        catch (const std::invalid_argument&) { return true; }
        return false;
    };
    const std::vector<double> short_seed(7,300);
    TOXAL_REQUIRE(rejects(short_seed));
    std::vector<double> malformed(8,300);
    malformed[4]=std::numeric_limits<double>::infinity();
    TOXAL_REQUIRE(rejects(malformed));
    p.nz=0;
    TOXAL_REQUIRE(rejects(short_seed));
    TOXAL_REQUIRE(evaluations==0);
}

TOXAL_TEST(fvm_heat_3d_warm_start_exhaustion_does_not_publish_flux) {
    auto p=box3(8,5,3);
    p.boundary[0]=fixed3(300);
    p.boundary[1]=fixed3(304);
    p.geometric_multigrid=true;
    auto controls=mg_controls;
    controls.max_iterations=1;
    const std::vector<double> seed(120,300);
    const auto r=solve_steady_heat_3d(p,controls,seed);
    TOXAL_REQUIRE(!r.linear_solver.converged && r.linear_solver.iterations==1);
    TOXAL_REQUIRE(r.x_face_heat_W.empty() && r.y_face_heat_W.empty() && r.z_face_heat_W.empty());
}

TOXAL_TEST(fvm_heat_3d_phase_timing_is_opt_in_and_resets_on_failure) {
    auto p=box3(8,5,3);
    p.boundary[0]=fixed3(300);
    p.boundary[1]=fixed3(304);
    p.geometric_multigrid=true;
    auto controls=mg_controls;
    const std::vector<double> seed(120,300);
    const auto plain=solve_steady_heat_3d(p,controls,seed);
    SteadyHeat3DTimings times;
    const auto profiled=solve_steady_heat_3d(p,controls,seed,times);
    TOXAL_REQUIRE(plain.linear_solver.converged && profiled.linear_solver.converged);
    TOXAL_REQUIRE(plain.linear_solver.solution==profiled.linear_solver.solution);
    TOXAL_REQUIRE(plain.linear_solver.iterations==profiled.linear_solver.iterations);
    TOXAL_REQUIRE(plain.linear_solver.residual_norm==profiled.linear_solver.residual_norm);
    TOXAL_REQUIRE(plain.x_face_heat_W==profiled.x_face_heat_W &&
                 plain.y_face_heat_W==profiled.y_face_heat_W &&
                 plain.z_face_heat_W==profiled.z_face_heat_W);
    TOXAL_REQUIRE(plain.signed_balance_defect_W==profiled.signed_balance_defect_W);
    for (auto time:{times.grid_seconds,times.assembly_seconds,times.multigrid_setup_seconds,
                   times.linear_solver_seconds,times.heat_audit_seconds})
        TOXAL_REQUIRE(std::isfinite(time) && time>=0.0);

    // Use sentinel values to check reset even on a low-resolution clock.
    times.multigrid_setup_seconds=123.0;
    times.heat_audit_seconds=123.0;
    p.geometric_multigrid=false;
    controls.max_iterations=1;
    const auto capped=solve_steady_heat_3d(p,controls,seed,times);
    TOXAL_REQUIRE(!capped.linear_solver.converged && capped.x_face_heat_W.empty());
    TOXAL_REQUIRE(times.heat_audit_seconds==0.0 && times.multigrid_setup_seconds==0.0);
}

TOXAL_TEST(fvm_heat_3d_cg_profile_accounts_for_work_without_changing_result) {
    auto p=box3(8,5,3);
    p.boundary[0]=fixed3(296);
    p.boundary[1]=fixed3(304);
    using toxal::linalg::PreconditionerType;
    SteadyHeat3DTimings times;
    for (const auto mode:{PreconditionerType::None,PreconditionerType::Jacobi,
                         PreconditionerType::IncompleteCholesky0}) {
        for (bool multigrid:{false,true}) {
            if (multigrid && mode!=PreconditionerType::None) continue;
            p.geometric_multigrid=multigrid;
            auto controls=mg_controls;
            controls.relative_tolerance=0;
            controls.absolute_tolerance=1e-9;
            controls.preconditioner=mode;
            const auto plain=solve_steady_heat_3d(p,controls);
            const auto r=solve_steady_heat_3d(p,controls,{},times);
            TOXAL_REQUIRE(plain.linear_solver.converged && r.linear_solver.converged);
            TOXAL_REQUIRE(plain.linear_solver.solution==r.linear_solver.solution);
            TOXAL_REQUIRE(plain.linear_solver.residual_norm==r.linear_solver.residual_norm);
            TOXAL_REQUIRE(plain.x_face_heat_W==r.x_face_heat_W &&
                         plain.y_face_heat_W==r.y_face_heat_W &&
                         plain.z_face_heat_W==r.z_face_heat_W);
            TOXAL_REQUIRE(times.cg.initial_matvec.calls==1 &&
                         times.cg.direction_matvec.calls==r.linear_solver.iterations &&
                         times.cg.true_residual_matvec.calls>=1);
            TOXAL_REQUIRE(times.cg.matvec_calls==times.cg.initial_matvec.calls+
                         times.cg.direction_matvec.calls+times.cg.true_residual_matvec.calls);
            const double mv=times.cg.initial_matvec.seconds+times.cg.direction_matvec.seconds+
                times.cg.true_residual_matvec.seconds;
            TOXAL_REQUIRE(std::abs(mv-times.cg.matvec_seconds)<1e-8);
            TOXAL_REQUIRE(times.cg.preconditioner_calls==
                ((multigrid || mode!=PreconditionerType::None)?r.linear_solver.iterations:0));
            TOXAL_REQUIRE(times.cg.factor_builds==
                         (mode==PreconditionerType::IncompleteCholesky0?1:0));
            const auto cg_seconds=times.cg.setup_seconds+times.cg.matvec_seconds+
                times.cg.preconditioner_seconds;
            TOXAL_REQUIRE(times.cg.setup_seconds>=0 && times.cg.matvec_seconds>=0 &&
                         times.cg.preconditioner_seconds>=0);
            TOXAL_REQUIRE(cg_seconds<=times.linear_solver_seconds+1e-8);

            const auto exact_seed=solve_steady_heat_3d(p,controls,r.linear_solver.solution,times);
            TOXAL_REQUIRE(exact_seed.linear_solver.converged && exact_seed.linear_solver.iterations==0);
            TOXAL_REQUIRE(times.cg.matvec_calls==1 && times.cg.preconditioner_calls==0 &&
                         times.cg.preconditioner_seconds==0);
            TOXAL_REQUIRE(times.cg.initial_matvec.calls==1 &&
                         times.cg.direction_matvec.calls==0 && times.cg.direction_matvec.seconds==0 &&
                         times.cg.true_residual_matvec.calls==0 && times.cg.true_residual_matvec.seconds==0);

            controls.max_iterations=1;
            const auto capped=solve_steady_heat_3d(p,controls,{},times);
            TOXAL_REQUIRE(!capped.linear_solver.converged && capped.x_face_heat_W.empty());
            TOXAL_REQUIRE(times.cg.matvec_calls==3 &&
                         times.cg.initial_matvec.calls==1 && times.cg.direction_matvec.calls==1 &&
                         times.cg.true_residual_matvec.calls==1);
            TOXAL_REQUIRE(times.cg.preconditioner_calls==
                ((multigrid || mode!=PreconditionerType::None)?1:0));
            TOXAL_REQUIRE(times.heat_audit_seconds==0);
        }
    }
}

TOXAL_TEST(fvm_steady_3d_signed_boundary_cancellation_keeps_small_generation) {
    constexpr unsigned faces=6;
    for (unsigned a=0;a<faces;++a) for (unsigned i=0;i<faces;++i)
        for (unsigned j=0;j<faces;++j) {
            if (a==i || a==j || i==j) continue;
            auto p=box3(1,1,1);
            p.source_W_m3={1};
            p.boundary[a]=fixed3(300);
            p.boundary[i]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return 0x1p100;},0};
            p.boundary[j]={HeatBoundaryKind::OutwardFlux,[](double,double,double){return -0x1p100;},0};
            const auto r=solve_steady_heat_3d(p,strict);
            TOXAL_REQUIRE(r.linear_solver.converged);
            TOXAL_REQUIRE_NEAR(r.linear_solver.solution[0],300.5,1e-13);
            TOXAL_REQUIRE_NEAR(r.generated_heat_W,1,0);
            TOXAL_REQUIRE_NEAR(r.outward_heat_W,1,1e-13);
            TOXAL_REQUIRE_NEAR(r.signed_balance_defect_W,0,1e-13);
            TOXAL_REQUIRE_NEAR(r.max_cell_balance_defect_W,0,1e-13);
        }
}
