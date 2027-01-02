#include "test_framework.hpp"

#include "toxal/physics/linear_elasticity_3d.hpp"

#include <cmath>
#include <exception>
#include <limits>
#include <set>
#include <utility>
#include <vector>

namespace {

using namespace toxal::physics;
using namespace toxal::fem;

[[nodiscard]] ElasticVector3D affine_displacement(const Point3D& p) {
    return {0.01*p.x + 0.02*p.y,
            -0.015*p.y + 0.03*p.z,
            0.005*p.z + 0.004*p.x};
}

[[nodiscard]] LinearElasticity3DProblem make_model(
    const StructuredBoxMesh3D& box, double young, double poisson
) {
    LinearElasticity3DProblem problem;
    problem.mesh = box.mesh;
    problem.cell_materials.assign(
        box.mesh.elements.size(), {young, poisson});
    return problem;
}

void fix_exterior(
    LinearElasticity3DProblem& problem,
    const std::vector<BoundaryFace3D>& faces,
    ElasticVector3D (*field)(const Point3D&)
) {
    std::set<std::size_t> nodes;
    for (const auto& face : faces) {
        nodes.insert(face.begin(), face.end());
    }
    for (const auto node : nodes) {
        problem.prescribed_displacements.push_back(
            {node, field(problem.mesh.nodes[node])});
    }
}

template <class Action>
[[nodiscard]] bool rejects(Action&& action) {
    try {
        (void)action();
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

} // namespace

TOXAL_TEST(elasticity_3d_affine_constant_strain_patch_and_energy) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 2000.0, 0.25);
    fix_exterior(problem, box.boundary_faces, affine_displacement);

    toxal::linalg::SolverOptions options;
    options.preconditioner = toxal::linalg::PreconditionerType::Jacobi;
    options.relative_tolerance = 1.0e-12;
    const auto solved = solve_linear_elasticity_3d(problem, options);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    TOXAL_REQUIRE(solved.displacement.size() == problem.mesh.nodes.size());
    TOXAL_REQUIRE(solved.cell_strain.size() == problem.mesh.elements.size());
    TOXAL_REQUIRE(solved.cell_stress.size() == problem.mesh.elements.size());

    for (std::size_t i = 0; i < problem.mesh.nodes.size(); ++i) {
        const auto exact = affine_displacement(problem.mesh.nodes[i]);
        for (std::size_t c = 0; c < 3U; ++c) {
            TOXAL_REQUIRE_NEAR(solved.displacement[i][c], exact[c], 1.0e-9);
        }
    }
    const ElasticTensor6 strain{0.01, -0.015, 0.005, 0.01, 0.015, 0.002};
    const ElasticTensor6 stress{16.0, -24.0, 8.0, 16.0, 24.0, 3.2};
    for (std::size_t e = 0; e < solved.cell_strain.size(); ++e) {
        for (std::size_t c = 0; c < 6U; ++c) {
            TOXAL_REQUIRE_NEAR(solved.cell_strain[e][c], strain[c], 1.0e-9);
            TOXAL_REQUIRE_NEAR(solved.cell_stress[e][c], stress[c], 1.0e-6);
        }
    }
    // E=2000, nu=0.25 => lambda=mu=800; unit volume.
    // W = 0.5 * sigma:epsilon = 0.8064 J.
    TOXAL_REQUIRE_NEAR(solved.strain_energy_joules, 0.8064, 1.0e-7);
}

TOXAL_TEST(elasticity_3d_rigid_translation_and_rotation_have_zero_strain) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 2000.0, 0.25);
    const auto rigid = [](const Point3D& p) -> ElasticVector3D {
        return {0.4 - 0.02*p.y, -0.3 + 0.02*p.x, 0.2};
    };
    fix_exterior(problem, box.boundary_faces, rigid);
    const auto solved = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    for (std::size_t i = 0; i < solved.displacement.size(); ++i) {
        const auto expected = rigid(problem.mesh.nodes[i]);
        for (std::size_t c = 0; c < 3U; ++c) {
            TOXAL_REQUIRE_NEAR(solved.displacement[i][c], expected[c], 1.0e-9);
        }
    }
    for (const auto& strain : solved.cell_strain) {
        for (const double component : strain) {
            TOXAL_REQUIRE(std::abs(component) < 1.0e-8);
        }
    }
    TOXAL_REQUIRE(std::abs(solved.strain_energy_joules) < 1.0e-12);
}

TOXAL_TEST(elasticity_3d_uniaxial_traction_recovers_analytic_stress) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 100.0, 0.0);
    for (std::size_t node = 0; node < box.mesh.nodes.size(); ++node) {
        if (box.mesh.nodes[node].x == 0.0) {
            problem.prescribed_displacements.push_back({node,{0.0,0.0,0.0}});
        }
    }
    for (const auto& face : box.boundary_faces) {
        if (box.mesh.nodes[face[0]].x == 1.0 &&
            box.mesh.nodes[face[1]].x == 1.0 &&
            box.mesh.nodes[face[2]].x == 1.0) {
            problem.face_tractions.push_back({face,{10.0,0.0,0.0}});
        }
    }
    TOXAL_REQUIRE(!problem.face_tractions.empty());
    problem.recover_nodal_force_residual=true;
    const auto solved = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(solved.nodal_force_residual_N.size()==problem.mesh.nodes.size());
    double axial_reaction=0.;
    for (std::size_t i=0;i<problem.mesh.nodes.size();++i) {
        const auto& residual=solved.nodal_force_residual_N[i];
        if (problem.mesh.nodes[i].x==0.) axial_reaction+=residual[0];
        else TOXAL_REQUIRE_NEAR(residual[0],0.,1e-7);
        TOXAL_REQUIRE_NEAR(residual[1],0.,1e-7);
        TOXAL_REQUIRE_NEAR(residual[2],0.,1e-7);
    }
    TOXAL_REQUIRE_NEAR(axial_reaction,-10.,1e-7);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    for (std::size_t i = 0; i < problem.mesh.nodes.size(); ++i) {
        const auto& p = problem.mesh.nodes[i];
        TOXAL_REQUIRE_NEAR(solved.displacement[i][0], 0.1*p.x, 1.0e-8);
        TOXAL_REQUIRE_NEAR(solved.displacement[i][1], 0.0, 1.0e-8);
        TOXAL_REQUIRE_NEAR(solved.displacement[i][2], 0.0, 1.0e-8);
    }
    for (const auto& stress : solved.cell_stress) {
        TOXAL_REQUIRE_NEAR(stress[0], 10.0, 1.0e-6);
        for (std::size_t c = 1; c < 6U; ++c) {
            TOXAL_REQUIRE_NEAR(stress[c], 0.0, 1.0e-6);
        }
    }
    TOXAL_REQUIRE_NEAR(solved.strain_energy_joules, 0.5, 1.0e-7);
}

TOXAL_TEST(elasticity_3d_orientation_independent_constitutive_recovery) {
    LinearElasticity3DProblem problem;
    problem.mesh.nodes = {{0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}};
    problem.mesh.elements = {{0,1,2,3}};
    problem.cell_materials = {{2000.0,0.25}};
    for (std::size_t node=0; node<4U; ++node) {
        problem.prescribed_displacements.push_back({
            node, affine_displacement(problem.mesh.nodes[node])});
    }
    const auto forward = solve_linear_elasticity_3d(problem);
    std::swap(problem.mesh.elements[0][1], problem.mesh.elements[0][2]);
    const auto reversed = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(forward.linear_solver.converged);
    TOXAL_REQUIRE(reversed.linear_solver.converged);
    TOXAL_REQUIRE_NEAR(forward.strain_energy_joules,
                      reversed.strain_energy_joules, 1.0e-12);
    for (std::size_t i=0; i<6U; ++i) {
        TOXAL_REQUIRE_NEAR(forward.cell_strain[0][i],
                          reversed.cell_strain[0][i], 1.0e-12);
        TOXAL_REQUIRE_NEAR(forward.cell_stress[0][i],
                          reversed.cell_stress[0][i], 1.0e-9);
    }
}

TOXAL_TEST(elasticity_3d_rejects_missing_materials_bad_anchors_and_faces) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 100.0, 0.25);
    fix_exterior(problem, box.boundary_faces, affine_displacement);

    auto bad = problem;
    bad.cell_materials.clear();
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.cell_materials[0].poisson_ratio = 0.5;
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.cell_materials[0].young_modulus = -1.0;
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.prescribed_displacements.resize(2);
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.prescribed_displacements = {
        {0U,{0,0,0}}, {1U,{0,0,0}}, {2U,{0,0,0}}};
    // Independent of the box numbering, three consecutive nodes might
    // not be collinear; enforce a known line x=0, y=0 across the z axis.
    bad.prescribed_displacements.clear();
    for (std::size_t node=0; node<bad.mesh.nodes.size(); ++node) {
        const auto& p=bad.mesh.nodes[node];
        if (p.x==0.0 && p.y==0.0) {
            bad.prescribed_displacements.push_back({node,{0,0,0}});
        }
    }
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.face_tractions.push_back({box.boundary_faces.front(), {1,0,0}});
    bad.face_tractions.push_back({box.boundary_faces.front(), {1,0,0}});
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
    bad = problem;
    bad.cell_body_force_density.assign(bad.mesh.elements.size(), {0,0,0});
    bad.cell_body_force_density[0][0] =
        std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(bad); }));
}


TOXAL_TEST(elasticity_3d_uniform_thermal_expansion_is_stress_free) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 1200.0, 0.25);
    problem.cell_thermal_expansion_per_kelvin.assign(
        problem.mesh.elements.size(), 0.002);
    problem.cell_temperature_change_kelvin.assign(
        problem.mesh.elements.size(), 5.0); // alpha * deltaT = 0.01
    const auto free_dilation = [](const Point3D& p) -> ElasticVector3D {
        return {0.01*p.x, 0.01*p.y, 0.01*p.z};
    };
    fix_exterior(problem, box.boundary_faces, free_dilation);
    const auto solved = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    for (std::size_t n=0; n<problem.mesh.nodes.size(); ++n) {
        const auto expected = free_dilation(problem.mesh.nodes[n]);
        for (std::size_t c=0; c<3U; ++c) {
            TOXAL_REQUIRE_NEAR(solved.displacement[n][c], expected[c], 1.0e-8);
        }
    }
    for (std::size_t e=0; e<solved.cell_stress.size(); ++e) {
        const auto& total_strain = solved.cell_strain[e];
        for (std::size_t c=0; c<3U; ++c) {
            TOXAL_REQUIRE_NEAR(total_strain[c], 0.01, 1.0e-8);
        }
        for (std::size_t c=3; c<6U; ++c) {
            TOXAL_REQUIRE_NEAR(total_strain[c], 0.0, 1.0e-8);
        }
        for (const double stress : solved.cell_stress[e]) {
            TOXAL_REQUIRE_NEAR(stress, 0.0, 1.0e-5);
        }
    }
    TOXAL_REQUIRE_NEAR(solved.strain_energy_joules, 0.0, 1.0e-8);
}

TOXAL_TEST(elasticity_3d_fully_clamped_thermal_stress_and_stored_energy) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,2U,2U,2U);
    auto problem = make_model(box, 1200.0, 0.25);
    problem.cell_thermal_expansion_per_kelvin.assign(
        problem.mesh.elements.size(), 0.002);
    problem.cell_temperature_change_kelvin.assign(
        problem.mesh.elements.size(), 5.0);
    // E=1200, nu=0.25 => lambda=mu=480, 3*lambda+2*mu=2400.
    // Clamped alpha*deltaT=0.01 gives sigma_ii=-24 Pa and U=0.36 J.
    for (std::size_t node=0; node<problem.mesh.nodes.size(); ++node) {
        problem.prescribed_displacements.push_back({node,{0.0,0.0,0.0}});
    }
    const auto solved = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    for (const auto& u : solved.displacement) {
        for (const double component : u) {
            TOXAL_REQUIRE_NEAR(component, 0.0, 1.0e-12);
        }
    }
    for (std::size_t e=0; e<solved.cell_stress.size(); ++e) {
        for (std::size_t c=0; c<6U; ++c) {
            TOXAL_REQUIRE_NEAR(solved.cell_strain[e][c], 0.0, 1.0e-12);
            TOXAL_REQUIRE_NEAR(solved.cell_stress[e][c],
                              c<3U ? -24.0 : 0.0, 1.0e-8);
        }
    }
    TOXAL_REQUIRE_NEAR(solved.strain_energy_joules, 0.36, 1.0e-9);
}

TOXAL_TEST(elasticity_3d_rejects_malformed_or_nonfinite_thermal_inputs) {
    const auto box = make_box_mesh_3d(
        0.0,1.0,0.0,1.0,0.0,1.0,1U,1U,1U);
    auto problem = make_model(box, 1200.0, 0.25);
    const auto zero = [](const Point3D&) -> ElasticVector3D {
        return {0.0,0.0,0.0};
    };
    fix_exterior(problem, box.boundary_faces, zero);
    const auto cell_count = problem.mesh.elements.size();
    problem.cell_thermal_expansion_per_kelvin.assign(cell_count, 0.002);
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(problem); }));
    problem.cell_temperature_change_kelvin.assign(cell_count - 1U, 5.0);
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(problem); }));
    problem.cell_temperature_change_kelvin.assign(cell_count, 5.0);
    problem.cell_thermal_expansion_per_kelvin[0] =
        std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(problem); }));
    problem.cell_thermal_expansion_per_kelvin[0] =
        std::numeric_limits<double>::max();
    TOXAL_REQUIRE(rejects([&] { return solve_linear_elasticity_3d(problem); }));
    // Zero thermal strain must exactly preserve the source-free path.
    problem.cell_thermal_expansion_per_kelvin.assign(cell_count, 0.0);
    const auto solved = solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(solved.linear_solver.converged);
    TOXAL_REQUIRE_NEAR(solved.strain_energy_joules, 0.0, 1.0e-12);
}

TOXAL_TEST(elasticity_3d_clamped_reactions_use_thermal_stress_and_both_applied_loads) {
    LinearElasticity3DProblem p;
    p.mesh.nodes={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    p.mesh.elements={{0,2,1,3}}; // inverted orientation must not change forces
    p.cell_materials={{2000.,.25}};
    p.cell_thermal_expansion_per_kelvin={.001};
    p.cell_temperature_change_kelvin={10.};
    p.cell_body_force_density={{12.,24.,36.}};
    p.face_tractions={{{0,2,3},{3.,6.,9.}}};
    for (std::size_t node=0;node<4;++node) p.prescribed_displacements.push_back({node,{}});
    const auto without=solve_linear_elasticity_3d(p);
    TOXAL_REQUIRE(without.nodal_force_residual_N.empty());
    p.recover_nodal_force_residual=true;
    const auto r=solve_linear_elasticity_3d(p);
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE(r.displacement==without.displacement);
    TOXAL_REQUIRE(r.cell_stress==without.cell_stress);
    TOXAL_REQUIRE(r.nodal_force_residual_N.size()==4);
    // V = 1/6; actual stress = -40 I Pa. Consistent body load is
    // f/24 per node; the traction contributes t/6 to the x=0 vertices.
    constexpr std::array<ElasticVector3D,4> gradients{{
        {-1.,-1.,-1.},{1.,0.,0.},{0.,1.,0.},{0.,0.,1.}}};
    for (std::size_t node=0;node<4;++node) {
        for (std::size_t axis=0;axis<3;++axis) {
            const auto expected=-40.*gradients[node][axis]/6. -
                static_cast<double>(axis+1)*(node==1?.5:1.);
            TOXAL_REQUIRE_NEAR(r.nodal_force_residual_N[node][axis],expected,1e-12);
        }
    }
}

TOXAL_TEST(elasticity_3d_does_not_report_support_reactions_from_an_incomplete_solve) {
    const auto box=make_box_mesh_3d(0.,1.,0.,1.,0.,1.,3U,3U,3U);
    auto p=make_model(box,2000.,.25);
    for (std::size_t node=0;node<p.mesh.nodes.size();++node)
        if (p.mesh.nodes[node].x==0.) p.prescribed_displacements.push_back({node,{}});
    p.cell_body_force_density.assign(p.mesh.elements.size(),{1.,2.,3.});
    p.recover_nodal_force_residual=true;
    const auto r=solve_linear_elasticity_3d(p,{1,1e-12,1e-14,toxal::linalg::PreconditionerType::Jacobi});
    TOXAL_REQUIRE(!r.linear_solver.converged);
    TOXAL_REQUIRE(r.nodal_force_residual_N.empty());
}

TOXAL_TEST(elasticity_3d_minimal_cartesian_restraints_allow_stress_free_expansion) {
    const auto box=make_box_mesh_3d(.25,1.25,-.5,.5,2.,3.,2U,2U,2U);
    auto p=make_model(box,2000.,.3);
    p.cell_thermal_expansion_per_kelvin.assign(p.mesh.elements.size(),.001);
    p.cell_temperature_change_kelvin.assign(p.mesh.elements.size(),12.);
    const auto find_node=[&](double x,double y,double z) {
        for (std::size_t i=0;i<p.mesh.nodes.size();++i) {
            const auto point=p.mesh.nodes[i];
            if (point.x==x && point.y==y && point.z==z) return i;
        }
        throw std::runtime_error("missing anchor");
    };
    const auto origin=find_node(.25,-.5,2.);
    const auto x_axis=find_node(1.25,-.5,2.);
    const auto y_axis=find_node(.25,.5,2.);
    // Three, two and one restrictions; the remaining components are free.
    // Nonzero inactive values must not accidentally become constraints.
    p.prescribed_displacements={{origin,{0.,0.,0.}},
                                {x_axis,{7.,0.,0.},{false,true,true}},
                                {y_axis,{8.,9.,0.},{false,false,true}}};
    p.recover_nodal_force_residual=true;
    const auto r=solve_linear_elasticity_3d(p,{5000,1e-12,1e-14,toxal::linalg::PreconditionerType::IncompleteCholesky0});
    TOXAL_REQUIRE(r.linear_solver.converged);
    TOXAL_REQUIRE(r.nodal_force_residual_N.size()==p.mesh.nodes.size());
    for (std::size_t i=0;i<p.mesh.nodes.size();++i) {
        const auto q=p.mesh.nodes[i];
        TOXAL_REQUIRE_NEAR(r.displacement[i][0],.012*(q.x-.25),1e-11);
        TOXAL_REQUIRE_NEAR(r.displacement[i][1],.012*(q.y+.5),1e-11);
        TOXAL_REQUIRE_NEAR(r.displacement[i][2],.012*(q.z-2.),1e-11);
        for (const auto value:r.nodal_force_residual_N[i]) TOXAL_REQUIRE_NEAR(value,0.,1e-8);
    }
    for (const auto& stress:r.cell_stress)
        for (const auto value:stress) TOXAL_REQUIRE_NEAR(value,0.,1e-8);
    TOXAL_REQUIRE_NEAR(r.strain_energy_joules,0.,1e-18);
    p.prescribed_displacements.pop_back();
    TOXAL_REQUIRE(rejects([&]{return solve_linear_elasticity_3d(p);}));
}

TOXAL_TEST(elasticity_3d_checks_cartesian_restraint_rank_on_every_component) {
    LinearElasticity3DProblem p;
    p.mesh.nodes={{0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},{3,0,0},{2,1,0},{2,0,1}};
    p.mesh.elements={{0,1,2,3},{4,5,6,7}};
    p.cell_materials={{2000.,.25},{2000.,.25}};
    p.prescribed_displacements={{0,{}},{1,{}},{2,{}},
        {4,{}, {true,true,true}},{5,{}, {false,true,true}},{6,{}, {false,true,false}}};
    // Six active DOFs on the second component are not sufficient: the
    // two z restraints there lie on the x-axis, leaving rotation about x.
    TOXAL_REQUIRE(rejects([&]{return solve_linear_elasticity_3d(p);}));
    p.prescribed_displacements.back().active={false,false,true};
    TOXAL_REQUIRE(solve_linear_elasticity_3d(p).linear_solver.converged);
    p.prescribed_displacements.back().active={false,false,false};
    TOXAL_REQUIRE(rejects([&]{return solve_linear_elasticity_3d(p);}));
}

TOXAL_TEST(elasticity_3d_near_auxetic_prescribed_volumetric_and_thermal_response) {
    using namespace toxal::physics;
    using namespace toxal::fem;
    // Fully prescribed unit tetrahedron: this tests the constitutive law
    // and recovered reactions, not conditioning of a near-singular free solve.
    constexpr double E=1., strain=0.0625;
    for(double nu:{std::nextafter(-1.,0.),-1.+1e-12,-0.9,std::nextafter(.5,0.)}){
        const long double K=static_cast<long double>(E)/(3.L*(1.L-2.L*nu));
        for(int thermal=0;thermal<3;++thermal){
            LinearElasticity3DProblem problem;
            problem.mesh.nodes={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
            problem.mesh.elements={{0,1,2,3}};
            problem.cell_materials={{E,nu}};
            problem.recover_nodal_force_residual=true;
            if(thermal!=0){
                problem.cell_thermal_expansion_per_kelvin={strain};
                problem.cell_temperature_change_kelvin={1.};
            }
            for(std::size_t node=0;node<4;++node){
                const auto& p=problem.mesh.nodes[node];
                const double s=thermal==1?0.:strain;
                problem.prescribed_displacements.push_back({node,{s*p.x,s*p.y,s*p.z}});
            }
            const auto r=solve_linear_elasticity_3d(problem);
            TOXAL_REQUIRE(r.linear_solver.converged);
            const double elastic=thermal==0?strain:thermal==1?-strain:0.;
            const double pressure=static_cast<double>(3.L*K*elastic);
            const double energy=static_cast<double>(.5L/6.L*K*9.L*elastic*elastic);
            if(elastic==0.){
                for(double v:r.cell_stress[0])TOXAL_REQUIRE(v==0.);
                TOXAL_REQUIRE(r.strain_energy_joules==0.);
            }else{
                for(std::size_t i=0;i<3;++i)
                    TOXAL_REQUIRE(std::abs(r.cell_stress[0][i]/pressure-1.)<2e-14);
                for(std::size_t i=3;i<6;++i)TOXAL_REQUIRE(r.cell_stress[0][i]==0.);
                TOXAL_REQUIRE(std::abs(r.strain_energy_joules/energy-1.)<2e-14);
                for(std::size_t i=0;i<3;++i){
                    TOXAL_REQUIRE(std::abs(r.nodal_force_residual_N[0][i]/(-pressure/6.)-1.)<2e-14);
                    TOXAL_REQUIRE(std::abs(r.nodal_force_residual_N[i+1][i]/(pressure/6.)-1.)<2e-14);
                }
            }
        }
    }
}

TOXAL_TEST(elasticity_3d_near_auxetic_prescribed_deviatoric_response) {
    using namespace toxal::physics;
    using namespace toxal::fem;
    const double nu=std::nextafter(-1.,0.);
    constexpr double E=1.,s=.0625;
    const long double mu=static_cast<long double>(E)/(2.L*(1.L+nu));
    LinearElasticity3DProblem problem;
    problem.mesh.nodes={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    problem.mesh.elements={{0,1,2,3}};
    problem.cell_materials={{E,nu}};
    for(std::size_t node=0;node<4;++node){
        const auto& p=problem.mesh.nodes[node];
        problem.prescribed_displacements.push_back({node,{s*p.x,-s*p.y,0.}});
    }
    const auto r=solve_linear_elasticity_3d(problem);
    TOXAL_REQUIRE(r.linear_solver.converged);
    const double stress=static_cast<double>(2.L*mu*s);
    TOXAL_REQUIRE(std::abs(r.cell_stress[0][0]/stress-1.)<2e-14);
    TOXAL_REQUIRE(std::abs(r.cell_stress[0][1]/(-stress)-1.)<2e-14);
    for(std::size_t i=2;i<6;++i)TOXAL_REQUIRE(r.cell_stress[0][i]==0.);
    const double energy=static_cast<double>(2.L*mu*s*s/6.L);
    TOXAL_REQUIRE(std::abs(r.strain_energy_joules/energy-1.)<2e-14);
}
