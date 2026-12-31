#include "test_framework.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "../src/fem/constrained_diffusion.hpp"
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

using namespace toxal::fem;
using namespace toxal::linalg;

TOXAL_TEST(diffusion_3d_reduced_lift_matches_legacy_full_constraints_and_residual) {
    const std::vector<Triplet> entries{{0,0,4},{0,1,-1},{1,0,-1},{1,1,4},
        {1,2,-1},{2,1,-1},{2,2,4},{2,3,-1},{3,2,-1},{3,3,4},{3,4,-1},{4,3,-1},{4,4,4}};
    const std::vector<double> rhs{1.,2.,3.,4.,5.};
    const std::vector<std::optional<double>> pins{10.,std::nullopt,20.,std::nullopt,std::nullopt};
    for(auto preconditioner:{PreconditionerType::None,PreconditionerType::Jacobi,
                             PreconditionerType::IncompleteCholesky0}) {
        SolverOptions opts;opts.preconditioner=preconditioner;
        opts.relative_tolerance=1.e-12;opts.absolute_tolerance=1.e-14;
        const auto original=toxal::fem::detail::solve_constrained_diffusion(entries,rhs,pins,opts);
        const auto reduced=toxal::fem::detail::solve_constrained_diffusion_reduced(entries,rhs,pins,opts);
        TOXAL_REQUIRE(original.converged&&reduced.converged);
        TOXAL_REQUIRE(reduced.solution.size()==rhs.size());
        TOXAL_REQUIRE(reduced.solution[0]==10.&&reduced.solution[2]==20.);
        for(size_t i=0;i<rhs.size();++i)TOXAL_REQUIRE_NEAR(reduced.solution[i],original.solution[i],1.e-12);
        TOXAL_REQUIRE_NEAR(reduced.residual_norm,original.residual_norm,1.e-12);
        TOXAL_REQUIRE_NEAR(reduced.initial_residual_norm,original.initial_residual_norm,1.e-12);
    }
    SolverOptions opts;opts.max_iterations=1;opts.relative_tolerance=1.e-14;
    const auto partial=toxal::fem::detail::solve_constrained_diffusion_reduced(entries,rhs,pins,opts);
    TOXAL_REQUIRE(!partial.converged);
    TOXAL_REQUIRE(partial.solution.size()==rhs.size());
    TOXAL_REQUIRE(partial.solution[0]==10.&&partial.solution[2]==20.);
}

TOXAL_TEST(diffusion_3d_fixed_rows_still_evaluate_all_source_material_and_robin_validation) {
    auto box=make_box_mesh_3d(0,1,0,1,0,1,1,1,1);
    ScalarDiffusion3DProblem p;p.mesh=std::move(box.mesh);
    std::size_t source_calls=0,material_calls=0;
    p.diffusivity=[&](double,double,double){++material_calls;return 2.;};
    p.source=[&](double,double,double){++source_calls;return 3.;};
    for(size_t i=0;i<p.mesh.nodes.size();++i)p.dirichlet_constraints.push_back({i,300.+p.mesh.nodes[i].z});
    const auto ok=solve_scalar_diffusion_3d(p);
    TOXAL_REQUIRE(ok.linear_solver.converged);
    TOXAL_REQUIRE(source_calls==4*p.mesh.elements.size());
    TOXAL_REQUIRE(material_calls==4*p.mesh.elements.size());
    for(size_t i=0;i<p.mesh.nodes.size();++i)TOXAL_REQUIRE(ok.values[i]==300.+p.mesh.nodes[i].z);
    p.robin_faces.push_back({box.boundary_faces.front(),[](double,double,double){return -1.;},[](double,double,double){return 300.;}});
    bool invalid_robin=false;
    try{(void)solve_scalar_diffusion_3d(p);}catch(const std::invalid_argument&){invalid_robin=true;}
    TOXAL_REQUIRE(invalid_robin);
    p.robin_faces.clear();p.source=[](double,double,double){return std::numeric_limits<double>::quiet_NaN();};
    bool invalid_source=false;
    try{(void)solve_scalar_diffusion_3d(p);}catch(const std::invalid_argument&){invalid_source=true;}
    TOXAL_REQUIRE(invalid_source);
    p.source=[](double,double,double){return 0.;};
    SolverOptions bad;bad.max_iterations=0;
    bool invalid_option=false;
    try{(void)solve_scalar_diffusion_3d(p,bad);}catch(const std::invalid_argument&){invalid_option=true;}
    TOXAL_REQUIRE(invalid_option);
}
