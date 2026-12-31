#include "toxal/physics/maxwell_cavity_order2_3d.hpp"
#include "../linalg/streaming_csr_builder.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <stdexcept>

namespace toxal::physics {
namespace {
using Key=fem::NedelecOrder2Dof3D;
constexpr auto invalid=std::numeric_limits<std::size_t>::max();
}
MaxwellCavityOrder2Matrices3D assemble_maxwell_cavity_order2_3d(
    const fem::TetrahedralMesh3D& mesh,std::span<const MaxwellCellMaterial3D> materials) {
    mesh.validate();
    if(materials.size()!=mesh.elements.size())
        throw std::invalid_argument("Second-order cavity material count mismatch.");
    for(const auto& m:materials)if(!(m.relative_permittivity.real()>0.)||
        !std::isfinite(m.relative_permittivity.real())||m.relative_permittivity.imag()!=0.||
        !(m.relative_permeability>0.)||!std::isfinite(m.relative_permeability))
        throw std::invalid_argument("Second-order cavity requires positive real materials.");
    std::set<Key> boundary;
    for(auto face:fem::extract_boundary_faces_3d(mesh)) {
        std::sort(face.begin(),face.end());
        for(unsigned mode:{0u,1u}) {
            boundary.insert({Key::Entity::Face,face,mode});
            for(unsigned i=0;i<3;++i)for(unsigned j=i+1;j<3;++j)
                boundary.insert({Key::Entity::Edge,{face[i],face[j],face[j]},mode});
        }
    }
    std::map<Key,std::size_t> index;
    for(std::size_t c=0;c<mesh.elements.size();++c)
        for(const auto& key:fem::make_nedelec_order2_tetrahedron_3d(mesh,c).dofs)
            index.try_emplace(key,invalid);
    std::vector<Key> keys;
    std::vector<std::size_t> free;
    for(auto& [key,i]:index) {
        if(!boundary.contains(key)) {
            i=free.size();free.push_back(keys.size());
        }
        keys.push_back(key);
    }
    if(free.empty())throw std::invalid_argument("Second-order cavity has no free DOFs.");
    linalg::detail::StreamingCsrBuilder stiffness(free.size(),free.size(),true),mass(free.size(),free.size(),true);
    for(std::size_t c=0;c<mesh.elements.size();++c) {
        const auto e=fem::make_nedelec_order2_tetrahedron_3d(mesh,c);
        const auto mat=fem::nedelec_order2_element_matrices_3d(e);
        std::array<std::size_t,20> map{};
        for(std::size_t i=0;i<20;++i)map[i]=index.at(e.dofs[i]);
        for(std::size_t i=0;i<20;++i)if(map[i]!=invalid)
            for(std::size_t j=0;j<20;++j)if(map[j]!=invalid) {
                const double k=mat.curl_curl[i][j]/materials[c].relative_permeability;
                const double m=mat.mass[i][j]*materials[c].relative_permittivity.real();
                if(!std::isfinite(k)||!std::isfinite(m))
                    throw std::overflow_error("Second-order cavity matrix overflow.");
                stiffness.add(map[i],map[j],k);mass.add(map[i],map[j],m);
            }
    }
    return {std::move(keys),std::move(free),std::move(stiffness).finish(),std::move(mass).finish()};
}
MaxwellCavityOrder2Result3D solve_maxwell_cavity_order2_3d(
    const MaxwellCavityOrder2Matrices3D& a,std::size_t max_modes,double tol,
    const linalg::SymmetricEigenOptions& options) {
    if(max_modes==0||!(tol>0.)||tol>=1.||!std::isfinite(tol)||
       a.free_dofs.size()!=a.stiffness.rows())
        throw std::invalid_argument("Invalid second-order cavity solver options.");
    for(std::size_t i=0;i<a.free_dofs.size();++i)
        if(a.free_dofs[i]>=a.dofs.size()||(i&&a.free_dofs[i]<=a.free_dofs[i-1]))
            throw std::invalid_argument("Invalid second-order cavity free DOF ordering.");
    if(!std::is_sorted(a.dofs.begin(),a.dofs.end())||
       std::adjacent_find(a.dofs.begin(),a.dofs.end())!=a.dofs.end())
        throw std::invalid_argument("Invalid second-order cavity key ordering.");
    const auto eig=linalg::solve_symmetric_generalized_eigen(a.stiffness,a.mass,options);
    MaxwellCavityOrder2Result3D out;out.converged=eig.converged;out.sweeps=eig.sweeps;
    double scale=0.;
    for(const auto& p:eig.eigenpairs)scale=std::max(scale,std::abs(p.eigenvalue));
    out.nullspace_cutoff=scale*tol;
    for(const auto& p:eig.eigenpairs) {
        if(p.eigenvalue < -out.nullspace_cutoff)
            throw std::runtime_error("Second-order cavity has negative curl eigenvalue.");
        if(std::abs(p.eigenvalue)<=out.nullspace_cutoff) {++out.nullspace_dimension;continue;}
        if(out.modes.size()==max_modes)continue;
        MaxwellCavityOrder2Mode3D m;
        m.vacuum_wavenumber_squared=p.eigenvalue;
        m.frequency_hz=299792458./(2*std::numbers::pi)*std::sqrt(p.eigenvalue);
        if(!std::isfinite(m.frequency_hz))throw std::overflow_error("Cavity frequency overflow.");
        m.relative_residual=p.relative_residual;
        m.dof_field.resize(a.dofs.size());
        for(std::size_t i=0;i<a.free_dofs.size();++i)m.dof_field[a.free_dofs[i]]=p.eigenvector[i];
        out.modes.push_back(std::move(m));
    }
    return out;
}
} // namespace toxal::physics
