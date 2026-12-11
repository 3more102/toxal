#include "toxal/physics/linear_elasticity_3d.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <utility>
#include <vector>

int main(int argc,char** argv) {
    using namespace toxal;
    bool scale=false, large=false, sliding=false, settlement=false;
    for (int i=1;i<argc;++i) {
        const std::string_view arg=argv[i];
        if (arg=="--scale" && !scale && !large) scale=true;
        else if (arg=="--large" && !scale && !large) large=true;
        else if (arg=="--sliding" && !sliding) sliding=true;
        else if (arg=="--settlement" && !settlement) settlement=true;
        else return 2;
    }
    const auto n=large?32U:(scale?14U:3U);
    constexpr double x=.2,y=.3,z=.4,young=1e6,traction=1500.;
    auto box=fem::make_box_mesh_3d(0,x,0,y,0,z,n,n,n);
    physics::LinearElasticity3DProblem p;
    p.mesh=std::move(box.mesh);
    const double nu=sliding?.29:0.;
    const physics::ElasticVector3D shift=settlement?
        physics::ElasticVector3D{.0002,-.0003,.00045}:physics::ElasticVector3D{};
    p.cell_materials.assign(p.mesh.elements.size(),{young,nu});
    std::size_t constrained_components=0;
    for (std::size_t node=0;node<p.mesh.nodes.size();++node) {
        const auto q=p.mesh.nodes[node];
        if (q.x!=0.) continue;
        if (!sliding) {
            p.prescribed_displacements.push_back({node,shift});
            constrained_components+=3;
        } else {
            const auto first=q.y==0. && q.z==0.;
            const auto second=q.y==y && q.z==0.;
            p.prescribed_displacements.push_back({node,shift,{true,first,first||second}});
            constrained_components+=1U+static_cast<unsigned>(first)+static_cast<unsigned>(first||second);
        }
    }
    std::vector<double> expected(p.mesh.nodes.size());
    const auto triangle_force=traction*y*z/(2.*n*n);
    for (const auto& face:box.boundary_faces) {
        const auto all_at=[&](double coord) {
            return std::all_of(face.begin(),face.end(),[&](auto i){return p.mesh.nodes[i].x==coord;});
        };
        if (all_at(x)) p.face_tractions.push_back({face,{traction,0.,0.}});
        if (all_at(0.))
            for (const auto i:face) expected[i]-=triangle_force/3.;
    }
    const linalg::SolverOptions options{5000,1e-11,1e-13,linalg::PreconditionerType::IncompleteCholesky0};
    const auto solve=[&] {
        const auto start=std::chrono::steady_clock::now();
        auto result=physics::solve_linear_elasticity_3d(p,options);
        const auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        return std::pair{std::move(result),elapsed};
    };
    const auto [before,before_seconds]=solve();
    p.recover_nodal_force_residual=true;
    const auto [after,after_seconds]=solve();
    if (!before.linear_solver.converged || !after.linear_solver.converged ||
        !before.nodal_force_residual_N.empty() ||
        before.displacement!=after.displacement || before.cell_stress!=after.cell_stress ||
        before.strain_energy_joules!=after.strain_energy_joules) return 1;
    double total=0, displacement_error=0, reaction_error=0, free_residual=0;
    for (std::size_t i=0;i<expected.size();++i) {
        const auto q=p.mesh.nodes[i];
        displacement_error=std::max({displacement_error,
            std::abs(after.displacement[i][0]-shift[0]-traction*q.x/young),
            std::abs(after.displacement[i][1]-shift[1]+nu*traction*q.y/young),
            std::abs(after.displacement[i][2]-shift[2]+nu*traction*q.z/young)});
        const auto& force=after.nodal_force_residual_N.at(i);
        reaction_error=std::max({reaction_error,std::abs(force[0]-expected[i]),
            std::abs(force[1]),std::abs(force[2])});
        const auto on_support=q.x==0.;
        if (on_support) total+=force[0];
        const bool fix_y=on_support && (!sliding || (q.y==0. && q.z==0.));
        const bool fix_z=on_support && (!sliding || ((q.y==0. || q.y==y) && q.z==0.));
        free_residual=std::max(free_residual,std::hypot(
            on_support?0.:force[0],fix_y?0.:force[1],fix_z?0.:force[2]));
    }
    const auto energy_error=std::abs(after.strain_energy_joules-.5*traction*traction/young*x*y*z);
    std::uint64_t hash=14695981039346656037ULL;
    const auto word=[&](std::uint64_t value){hash^=value; hash*=1099511628211ULL;};
    const auto real=[&](double value){word(std::bit_cast<std::uint64_t>(value));};
    const auto field=[&](const auto& values) {
        for (const auto& entry:values)
            for (const auto value:entry) real(value);
    };
    field(after.displacement);
    field(after.cell_strain);
    field(after.cell_stress);
    field(after.nodal_force_residual_N);
    real(after.strain_energy_joules);
    real(after.linear_solver.initial_residual_norm);
    real(after.linear_solver.residual_norm);
    word(after.linear_solver.iterations);
    std::cout<<std::setprecision(12)<<"sliding="<<sliding<<" settlement="<<settlement<<" tetrahedra="<<p.mesh.elements.size()
             <<" total_dof="<<p.mesh.nodes.size()*3
             <<" free_dof="<<p.mesh.nodes.size()*3-constrained_components
             <<" support_N="<<total<<" max_force_error_N="<<reaction_error
             <<" max_free_residual_N="<<free_residual<<" max_displacement_error_m="<<displacement_error
             <<" energy_error_J="<<energy_error<<" fingerprint="<<std::hex<<hash<<std::dec
             <<" seconds_without="<<before_seconds<<" seconds_with="<<after_seconds<<'\n';
    return std::abs(total+traction*y*z)<1e-6 && reaction_error<2e-6 &&
            free_residual<2e-6 && displacement_error<1e-10 && energy_error<1e-10 ? 0 : 1;
}
