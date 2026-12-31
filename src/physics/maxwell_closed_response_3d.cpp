#include "toxal/physics/maxwell_closed_response_3d.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <utility>
namespace toxal::physics {
namespace {
using W=long double;
using CW=std::complex<W>;
using C=std::complex<double>;
using linalg::Triplet;
using linalg::CsrMatrix;
bool positive(double x){return std::isfinite(x)&&x>0;}
double narrow(W x){
    if(!std::isfinite(x)||std::abs(x)>std::numeric_limits<double>::max())
        throw std::overflow_error("closed Maxwell response numerical range exceeded");
    return static_cast<double>(x);
}
C narrow(CW x){return {narrow(x.real()),narrow(x.imag())};}
CW wide(C x){return {x.real(),x.imag()};}
void append_complex(std::vector<Triplet>& t,size_t n,size_t i,size_t j,C z){
    if(z.real()!=0){t.push_back({i,j,z.real()});t.push_back({i+n,j+n,z.real()});}
    if(z.imag()!=0){t.push_back({i,j+n,-z.imag()});t.push_back({i+n,j,z.imag()});}
}
CsrMatrix block(const CsrMatrix& real,const CsrMatrix& mass,double loss,
                const std::vector<CW>* scaling){
    size_t n=real.rows();
    std::vector<Triplet> t;
    const size_t max=std::numeric_limits<size_t>::max();
    if(real.non_zeros()>max-mass.non_zeros()||
       real.non_zeros()+mass.non_zeros()>max/4)
        throw std::length_error("closed Maxwell block exceeds supported size");
    t.reserve(4*(real.non_zeros()+mass.non_zeros()));
    real.for_each_nonzero([&](size_t i,size_t j,double v){
        CW z{v,0};if(scaling)z*=(*scaling)[i];append_complex(t,n,i,j,narrow(z));
    });
    mass.for_each_nonzero([&](size_t i,size_t j,double v){
        CW z{0,-static_cast<W>(loss)*v};if(scaling)z*=(*scaling)[i];
        append_complex(t,n,i,j,narrow(z));
    });
    return CsrMatrix::from_triplets(2*n,2*n,t);
}
}
ClosedMaxwellResponse3D::ClosedMaxwellResponse3D(fem::TetrahedralMesh3D mesh,
    std::vector<MaxwellCellMaterial3D> material)
    : mesh_(std::move(mesh)),materials_(std::move(material)),
      matrices_(assemble_maxwell_cavity_3d(mesh_,materials_)) {
    if(matrices_.free_edges.empty())throw std::invalid_argument("closed Maxwell cavity has no free edges");
}
ClosedMaxwellResponseResult3D ClosedMaxwellResponse3D::solve(
    const ClosedMaxwellResponsePoint3D& point,
    std::span<const C> edge_load,const linalg::GmresOptions& options)const {
    if(!positive(point.vacuum_wavenumber)||!positive(point.loss_tangent)||
       !positive(options.solver.relative_tolerance)||options.solver.relative_tolerance>=1||
       !std::isfinite(options.solver.absolute_tolerance)||options.solver.absolute_tolerance<0||
       options.solver.preconditioner!=linalg::PreconditionerType::None)
        throw std::invalid_argument("invalid closed Maxwell response point/options; additional preconditioner not supported");
    const auto& a=matrices_;const size_t n=a.free_edges.size();
    if(edge_load.size()!=a.edges.size()||n>std::numeric_limits<size_t>::max()/2)
        throw std::invalid_argument("closed Maxwell load dimension mismatch");
    for(C z:edge_load)if(!std::isfinite(z.real())||!std::isfinite(z.imag()))
        throw std::invalid_argument("nonfinite closed Maxwell weak load");
    const double k2=narrow(static_cast<W>(point.vacuum_wavenumber)*point.vacuum_wavenumber);
    const double loss=narrow(static_cast<W>(k2)*point.loss_tangent);
    if(!positive(k2)||!positive(loss))throw std::overflow_error("closed Maxwell loss coefficient underflow");
    auto lossy=materials_;
    for(auto& m:lossy){
        const double imaginary=narrow(static_cast<W>(m.relative_permittivity.real())*point.loss_tangent);
        if(!positive(imaginary))throw std::overflow_error("closed Maxwell cell loss underflow");
        m.relative_permittivity={m.relative_permittivity.real(),imaginary};
    }
    auto real=CsrMatrix::linear_combination(a.stiffness,1,a.mass,-k2);
    const auto rd=real.diagonal(),md=a.mass.diagonal();
    std::vector<CW> inv(n);
    std::vector<C> scaled_load(edge_load.size());
    ClosedMaxwellResponseResult3D out{};
    out.mass_loss_coefficient=loss;
    out.minimum_complex_diagonal_magnitude=std::numeric_limits<double>::infinity();
    W scaled_rhs_norm=0,original_rhs_norm=0;
    for(size_t i=0;i<n;i++){
        // Paired complex diagonal (not only Re A_ii). Strict passive loss
        // protects cancellation of the real diagonal near resonance.
        const W damping_diagonal=static_cast<W>(loss)*md[i];
        if(!positive(narrow(damping_diagonal)))throw std::overflow_error("closed Maxwell loss diagonal underflow");
        const CW diagonal{rd[i],-damping_diagonal};
        const W norm=std::abs(diagonal);
        if(!(norm>0)||!std::isfinite(norm)||!(md[i]>0))
            throw std::runtime_error("invalid closed Maxwell complex diagonal");
        inv[i]=CW{1,0}/diagonal;
        const double mag=narrow(norm);
        if(!positive(mag))throw std::overflow_error("closed Maxwell diagonal underflow");
        out.minimum_complex_diagonal_magnitude=std::min(out.minimum_complex_diagonal_magnitude,mag);
        out.maximum_complex_diagonal_magnitude=std::max(out.maximum_complex_diagonal_magnitude,mag);
        const auto j=a.free_edges[i];scaled_load[j]=narrow(inv[i]*wide(edge_load[j]));
        scaled_rhs_norm=std::hypot(scaled_rhs_norm,std::abs(wide(scaled_load[j])));
        original_rhs_norm=std::hypot(original_rhs_norm,std::abs(wide(edge_load[j])));
        if(edge_load[j]!=C{}&&scaled_load[j]==C{})
            throw std::overflow_error("scaled Maxwell weak load underflow");
    }
    auto scaled_system=MaxwellSystem3D{a.edges,a.free_edges,block(real,a.mass,loss,&inv)};
    auto inner=options;
    inner.solver.absolute_tolerance=0;
    // ||r_original|| <= max|D_ii|*||r_scaled||. Target the original
    // requested residual with margin instead of assuming scaled GMRES
    // convergence implies physical-pencil convergence.
    if(scaled_rhs_norm>0){
        const W original_target=std::max(static_cast<W>(options.solver.absolute_tolerance),
            static_cast<W>(options.solver.relative_tolerance)*original_rhs_norm);
        const W scaled_target=(original_target/out.maximum_complex_diagonal_magnitude)/scaled_rhs_norm;
        inner.solver.relative_tolerance=narrow(std::min(static_cast<W>(options.solver.relative_tolerance),scaled_target)/2);
        if(!positive(inner.solver.relative_tolerance))throw std::overflow_error("scaled Maxwell residual tolerance underflow");
    }
    out.field=solve_maxwell_3d(scaled_system,scaled_load,inner);
    auto original=MaxwellSystem3D{a.edges,a.free_edges,block(real,a.mass,loss,nullptr)};
    std::vector<double> x(2*n),b(2*n);
    for(size_t i=0;i<n;i++){auto j=a.free_edges[i];x[i]=out.field.edge_field[j].real();x[i+n]=out.field.edge_field[j].imag();b[i]=edge_load[j].real();b[i+n]=edge_load[j].imag();}
    const auto ax=original.real_block.multiply(x);
    W rn=0,bn=0;
    for(size_t i=0;i<2*n;i++){
        rn=std::hypot(rn,static_cast<W>(b[i])-ax[i]);
        bn=std::hypot(bn,static_cast<W>(b[i]));
    }
    out.original_relative_residual=bn>0?narrow(rn/bn):(rn==0?0:std::numeric_limits<double>::infinity());
    out.converged_original=out.field.diagnostics.converged&&std::isfinite(rn)&&
        rn<=std::max(static_cast<W>(options.solver.absolute_tolerance),
                     static_cast<W>(options.solver.relative_tolerance)*bn);
    out.power=audit_maxwell_power_3d(mesh_,lossy,point.vacuum_wavenumber,
                                      original,edge_load,out.field.edge_field);
    return out;
}
}
