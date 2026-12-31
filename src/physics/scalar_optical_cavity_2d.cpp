#include "toxal/physics/scalar_optical_cavity_2d.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <stdexcept>
namespace toxal::optics {
namespace {
using W=long double;
using linalg::CsrMatrix;
using linalg::Triplet;
bool positive(double v){return std::isfinite(v)&&v>0;}
double finite(W v){
    if(!std::isfinite(v)||std::abs(v)>std::numeric_limits<double>::max())
        throw std::overflow_error("scalar cavity numeric range exceeded");
    return static_cast<double>(v);
}
W dot(const std::vector<double>& a,const std::vector<double>& b){
    W s=0;for(size_t i=0;i<a.size();i++)s+=static_cast<W>(a[i])*b[i];return s;
}
W norm(const std::vector<double>& x){
    W v=0;for(double x_i:x)v=std::hypot(v,static_cast<W>(x_i));return v;
}
struct Components{
    std::vector<size_t> p;
    explicit Components(size_t n):p(n){std::iota(p.begin(),p.end(),size_t{});}
    size_t root(size_t i){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
    void join(size_t a,size_t b){a=root(a);b=root(b);if(a!=b)p[std::max(a,b)]=std::min(a,b);}
};
}
ScalarCavityMatrices2D assemble_scalar_optical_cavity_2d(const ScalarCavityProblem2D& problem){
    const auto& mesh=problem.mesh;mesh.validate();
    if(problem.cell_relative_permittivity.size()!=mesh.elements.size())
        throw std::invalid_argument("scalar cavity needs one relative permittivity per triangle");
    for(double e:problem.cell_relative_permittivity)if(!positive(e))
        throw std::invalid_argument("scalar cavity permittivity must be positive finite");
    W xmin=mesh.nodes.front().x,xmax=xmin,ymin=mesh.nodes.front().y,ymax=ymin;
    for(auto p:mesh.nodes){xmin=std::min(xmin,static_cast<W>(p.x));xmax=std::max(xmax,static_cast<W>(p.x));ymin=std::min(ymin,static_cast<W>(p.y));ymax=std::max(ymax,static_cast<W>(p.y));}
    const double L=finite(std::max(xmax-xmin,ymax-ymin));
    if(!positive(L))throw std::invalid_argument("invalid cavity length scale");
    const size_t n=mesh.nodes.size();
    std::map<std::pair<size_t,size_t>,size_t> edges;
    Components comps(n);
    for(auto t:mesh.elements)for(size_t j=0;j<3;j++){
        size_t a=t[j],b=t[(j+1)%3];comps.join(a,b);
        ++edges[{std::min(a,b),std::max(a,b)}];
    }
    std::vector<size_t> boundary_degree(n,0);
    for(const auto& [edge,count]:edges)if(count==1){++boundary_degree[edge.first];++boundary_degree[edge.second];}
    std::vector<bool> anchored(n,false);
    std::vector<size_t> free_nodes,local(n,std::numeric_limits<size_t>::max());
    for(size_t i=0;i<n;i++){
        if(boundary_degree[i]!=0&&boundary_degree[i]!=2)
            throw std::invalid_argument("scalar cavity boundary must form manifold closed loops");
        if(boundary_degree[i])anchored[comps.root(i)]=true;
        else{local[i]=free_nodes.size();free_nodes.push_back(i);}
    }
    for(size_t i=0;i<n;i++)if(!anchored[comps.root(i)])
        throw std::invalid_argument("scalar cavity connected component lacks Dirichlet boundary");
    if(free_nodes.empty())throw std::invalid_argument("scalar cavity mesh has no interior nodal DOFs");
    if(mesh.elements.size()>std::numeric_limits<size_t>::max()/9)
        throw std::length_error("scalar cavity assembly size exceeds range");
    std::vector<Triplet> K,M;K.reserve(9*mesh.elements.size());M.reserve(9*mesh.elements.size());
    for(size_t e=0;e<mesh.elements.size();e++){
        auto t=mesh.elements[e];
        // Local edge differences scaled before determinant. No cancellation
        // from constructing global normalized coordinates near an offset.
        const auto p=mesh.nodes[t[0]],q=mesh.nodes[t[1]],r=mesh.nodes[t[2]];
        const W ax=(static_cast<W>(q.x)-p.x)/L,ay=(static_cast<W>(q.y)-p.y)/L;
        const W bx=(static_cast<W>(r.x)-p.x)/L,by=(static_cast<W>(r.y)-p.y)/L;
        const W det=ax*by-ay*bx,area=std::abs(det)/2;
        if(!(area>0))throw std::invalid_argument("degenerate scaled cavity triangle");
        const std::array<W,3> gx{ay-by,by,-ay},gy{bx-ax,-bx,ax};
        for(size_t i=0;i<3;i++)if(!boundary_degree[t[i]])for(size_t j=0;j<3;j++)if(!boundary_degree[t[j]]){
            const double k=finite((gx[i]*gx[j]+gy[i]*gy[j])/(4*area));
            const double m=finite(area*problem.cell_relative_permittivity[e]*(i==j?1.L/6:1.L/12));
            if(!(m>0))throw std::overflow_error("scaled cavity mass underflow");
            K.push_back({local[t[i]],local[t[j]],k});M.push_back({local[t[i]],local[t[j]],m});
        }
    }
    const size_t dim=free_nodes.size();
    return {CsrMatrix::from_triplets(dim,dim,K),CsrMatrix::from_triplets(dim,dim,M),
            std::move(free_nodes),L};
}
ScalarCavityResult2D solve_scalar_optical_cavity_2d(const ScalarCavityProblem2D& problem,
    const linalg::SparseSymmetricEigenOptions& options){
    auto a=assemble_scalar_optical_cavity_2d(problem);
    const size_t n=a.free_nodes.size();
    if(!options.max_modes||options.max_modes>n||options.max_modes>options.max_subspace)
        throw std::invalid_argument("invalid requested scalar cavity mode count");
    // K is SPD for a conforming fully Dirichlet mesh; inverse iteration
    // through existing generalized eigensolver with swapped pencil.
    auto eig=linalg::solve_sparse_symmetric_generalized_eigen(a.mass,a.stiffness,options);
    ScalarCavityResult2D out{};
    out.free_nodes=n;out.constrained_nodes=problem.mesh.nodes.size()-n;
    out.subspace_dimension=eig.subspace_dimension;out.operator_applications=eig.operator_applications;
    out.linear_iterations=eig.mass_solve_iterations;out.converged=eig.converged;
    std::vector<std::vector<double>> vectors;
    constexpr W c=299792458.L;
    for(auto& pair:eig.eigenpairs){
        if(!positive(pair.eigenvalue)){out.converged=false;continue;}
        auto x=std::move(pair.eigenvector);auto mx=a.mass.multiply(x);
        const W m2=dot(x,mx);
        if(!(m2>0)||!std::isfinite(m2))throw std::runtime_error("invalid scalar cavity Ritz mass norm");
        const W normalization=1/std::sqrt(m2);
        for(auto& z:x)z=finite(static_cast<W>(z)*normalization);
        mx=a.mass.multiply(x);auto kx=a.stiffness.multiply(x);
        const W lambda=dot(x,kx)/dot(x,mx);
        if(!(lambda>0)||!std::isfinite(lambda)){out.converged=false;continue;}
        W res=0;for(size_t j=0;j<n;j++)res=std::hypot(res,static_cast<W>(kx[j])-lambda*mx[j]);
        res/=norm(kx)+lambda*norm(mx);
        // Compare independently in original pencil (swapped Frobenius residual
        // alone is insufficient for relative low eigenvalue accuracy).
        if(!std::isfinite(res)||res>options.relative_tolerance)out.converged=false;
        const W wavenumber=std::sqrt(lambda)/a.length_scale_m;
        const double k0=finite(wavenumber),frequency=finite(c*wavenumber/(2*std::numbers::pi_v<W>));
        if(!positive(k0)||!positive(frequency))throw std::overflow_error("scalar cavity frequency underflow");
        ScalarCavityMode2D m{finite(lambda),k0,frequency,std::vector<double>(problem.mesh.nodes.size(),0),finite(res),{}};
        for(size_t j=0;j<n;j++)m.nodal_field[a.free_nodes[j]]=x[j];
        out.maximum_mass_orthogonality_error=std::max(out.maximum_mass_orthogonality_error,finite(std::abs(dot(x,mx)-1)));
        for(size_t j=0;j<vectors.size();j++)
            out.maximum_mass_orthogonality_error=std::max(out.maximum_mass_orthogonality_error,finite(std::abs(dot(vectors[j],mx))));
        vectors.push_back(std::move(x));out.modes.push_back(std::move(m));
    }
    std::sort(out.modes.begin(),out.modes.end(),[](const auto& a,const auto& b){return a.scaled_eigenvalue<b.scaled_eigenvalue;});
    for(size_t i=0;i+1<out.modes.size();i++)
        out.modes[i].relative_gap_to_next=(out.modes[i+1].scaled_eigenvalue-out.modes[i].scaled_eigenvalue)/out.modes[i].scaled_eigenvalue;
    if(out.modes.size()!=options.max_modes||out.maximum_mass_orthogonality_error>10*options.relative_tolerance)
        out.converged=false;
    return out;
}
}
