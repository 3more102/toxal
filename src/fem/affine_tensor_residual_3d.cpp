#include "toxal/fem/affine_tensor_residual_3d.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace toxal::fem {
namespace {
using W=long double;
using V=std::array<W,3>;
using Tensor=std::array<W,6>;
using Face=BoundaryFace3D;
V vec(Point3D p){return {p.x,p.y,p.z};}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V mul(V a,W s){return {a[0]*s,a[1]*s,a[2]*s};}
W dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
W norm(V a){return std::hypot(a[0],a[1],a[2]);}
Tensor tensor(const SymmetricTensor3D& k){return {k.xx,k.yy,k.zz,k.xy,k.xz,k.yz};}
V flux(Tensor k,V g){
    return {-(k[0]*g[0]+k[3]*g[1]+k[4]*g[2]),
            -(k[3]*g[0]+k[1]*g[1]+k[5]*g[2]),
            -(k[4]*g[0]+k[5]*g[1]+k[2]*g[2])};
}
bool finite(V a){return std::isfinite(a[0])&&std::isfinite(a[1])&&std::isfinite(a[2]);}
double checked(W x){
    if(!std::isfinite(x)||std::abs(x)>static_cast<W>(std::numeric_limits<double>::max()))
        throw std::overflow_error("Affine tensor residual result exceeds range.");
    return static_cast<double>(x);
}

// Nonnegative exact consistent P1 mass norm from vertex values.
// On a tetra use root_volume/sqrt(20); on triangle root_area/sqrt(12).
template<std::size_t N> W mass_norm(const std::array<W,N>& x,W scale){
    W n=0,sum=0;
    for(W a:x){W z=a*scale;n=std::hypot(n,z);sum+=z;}
    return std::hypot(n,sum);
}
struct Local {
    std::array<V,4> q;
    W volume{},strong{},div{},inside{},natural{};
};
struct Owner {std::size_t cell{},opposite{};};
struct FaceData {std::array<Owner,2> owners{};unsigned count{};};
struct BoundaryData {
    AffineResidualFaceKind3D kind;
    std::array<W,3> values{};
    W h{};
};
Face canonical(Face f){std::sort(f.begin(),f.end());return f;}
template<class Boundary> std::array<W,3> reorder(const Face& sorted,const Boundary& item,
                                                  const std::array<double,3>& input){
    std::array<W,3> output{};
    for(unsigned i=0;i<3;++i){
        auto j=std::find(item.nodes.begin(),item.nodes.end(),sorted[i]);
        if(j==item.nodes.end())throw std::invalid_argument("Invalid natural face node.");
        const auto s=static_cast<std::size_t>(j-item.nodes.begin());
        if(!std::isfinite(input[s]))throw std::invalid_argument("Nonfinite natural face data.");
        output[i]=input[s];
    }
    return output;
}
} // namespace

AffineTensorResidualReport3D estimate_affine_tensor_residual_3d(
    const TetrahedralMesh3D& mesh,std::span<const double> u,
    std::span<const AffineTensorResidualCell3D> cells,
    std::span<const AffineNeumannResidualFace3D> neumann,
    std::span<const AffineRobinResidualFace3D> robin){
    mesh.validate();
    if(u.size()!=mesh.nodes.size()||cells.size()!=mesh.elements.size())
        throw std::invalid_argument("Affine tensor residual field dimensions mismatch.");
    for(double x:u)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite nodal values.");
    std::vector<Local> local(cells.size());
    std::map<Face,FaceData> faces;
    for(std::size_t c=0;c<cells.size();++c){
        const auto& t=mesh.elements[c];const auto& mat=cells[c];auto& l=local[c];
        std::array<V,4> p{};
        std::array<Tensor,4> kt{};
        for(unsigned a=0;a<4;++a){
            p[a]=vec(mesh.nodes[t[a]]);validate_symmetric_tensor_3d(mat.conductivity[a]);
            kt[a]=tensor(mat.conductivity[a]);
            if(!std::isfinite(mat.source[a]))throw std::invalid_argument("Nonfinite affine cell source.");
        }
        const V e1=sub(p[1],p[0]),e2=sub(p[2],p[0]),e3=sub(p[3],p[0]);
        const V c1=cross(e2,e3),c2=cross(e3,e1),c3=cross(e1,e2);
        const W det=dot(e1,c1);
        if(!std::isfinite(det)||det==0)throw std::invalid_argument("Invalid affine residual geometry.");
        const W rv=std::sqrt(std::abs(det))/std::sqrt(W{6});
        if(!(rv>0)||!std::isfinite(rv))throw std::overflow_error("Affine residual volume range.");
        const std::array<V,3> grad_basis{mul(c1,1/det),mul(c2,1/det),mul(c3,1/det)};
        V g{};
        for(unsigned a=1;a<4;++a){
            const W d=static_cast<W>(u[t[a]])-u[t[0]];
            for(unsigned j=0;j<3;++j)g[j]+=d*grad_basis[a-1][j];
        }
        if(!finite(g))throw std::overflow_error("Affine residual gradient range.");
        W h=0;
        for(unsigned a=0;a<4;++a){
            l.q[a]=flux(kt[a],g);
            if(!finite(l.q[a]))throw std::overflow_error("Affine residual flux range.");
            // Differentiate the affine tensor first, so constant coefficients
            // give an exactly zero divergence independent of a large flux offset.
            if(a!=0){Tensor delta{};for(unsigned j=0;j<6;++j)delta[j]=kt[a][j]-kt[0][j];
                l.div+=dot(flux(delta,g),grad_basis[a-1]);}
            for(unsigned b=0;b<a;++b)h=std::max(h,norm(sub(p[a],p[b])));
            Face f{};unsigned j=0;for(unsigned b=0;b<4;++b)if(b!=a)f[j++]=t[b];
            auto& owners=faces[canonical(f)];
            if(owners.count>=2)throw std::invalid_argument("Nonmanifold affine residual face.");
            owners.owners[owners.count++]={c,a};
        }
        if(!std::isfinite(l.div))throw std::overflow_error("Affine residual divergence range.");
        std::array<W,4> r{};
        for(unsigned a=0;a<4;++a)r[a]=static_cast<W>(mat.source[a])-l.div;
        l.strong=mass_norm(r,rv/std::sqrt(W{20}));l.volume=h*l.strong;
    }

    std::map<Face,BoundaryData> selected;
    auto validate_face=[&](const Face& f){
        auto it=faces.find(f);
        if(it==faces.end()||it->second.count!=1||selected.contains(f))
            throw std::invalid_argument("Natural residual faces must be unique exterior faces.");
    };
    for(const auto& item:neumann){
        const auto f=canonical(item.nodes);validate_face(f);
        selected.emplace(f,BoundaryData{AffineResidualFaceKind3D::Neumann,
            reorder(f,item,item.outward_flux),0});
    }
    for(const auto& item:robin){
        const auto f=canonical(item.nodes);validate_face(f);
        if(!(item.transfer_coefficient>=0)||!std::isfinite(item.transfer_coefficient))
            throw std::invalid_argument("Invalid constant Robin transfer.");
        selected.emplace(f,BoundaryData{AffineResidualFaceKind3D::Robin,
            reorder(f,item,item.ambient),item.transfer_coefficient});
    }
    AffineTensorResidualReport3D result;
    for(const auto& [f,data]:faces){
        const auto bc=selected.find(f);
        const bool internal=data.count==2;
        if(!internal&&bc==selected.end())continue;
        const auto owner=data.owners[0];
        const V a=vec(mesh.nodes[f[0]]),b=vec(mesh.nodes[f[1]]),c=vec(mesh.nodes[f[2]]);
        V normal=cross(sub(b,a),sub(c,a));
        const W length=norm(normal);
        if(!(length>0)||!std::isfinite(length))throw std::invalid_argument("Invalid affine residual face geometry.");
        if(dot(normal,sub(vec(mesh.nodes[mesh.elements[owner.cell][owner.opposite]]),a))>0)normal=mul(normal,-1);
        normal=mul(normal,1/length);
        const W hf=std::max({norm(sub(a,b)),norm(sub(a,c)),norm(sub(b,c))});
        const W scale=std::sqrt(length)/std::sqrt(W{24}); // sqrt(area/12)
        std::array<W,3> r{};
        auto q_at=[&](std::size_t cell,std::size_t node){
            const auto& t=mesh.elements[cell];auto j=std::find(t.begin(),t.end(),node);
            if(j==t.end())throw std::logic_error("Affine residual internal incidence.");
            return local[cell].q[static_cast<std::size_t>(j-t.begin())];
        };
        for(unsigned j=0;j<3;++j){
            const auto q=q_at(owner.cell,f[j]);
            if(internal)r[j]=dot(sub(q,q_at(data.owners[1].cell,f[j])),normal);
            else if(bc->second.kind==AffineResidualFaceKind3D::Neumann)
                r[j]=dot(q,normal)-bc->second.values[j];
            else r[j]=dot(q,normal)-bc->second.h*(static_cast<W>(u[f[j]])-bc->second.values[j]);
        }
        const W raw=mass_norm(r,scale),indicator=std::sqrt(hf)*raw;
        auto& l=local[owner.cell];
        if(internal){
            const auto second=data.owners[1].cell;const W split=indicator/std::sqrt(W{2});
            l.inside=std::hypot(l.inside,split);
            local[second].inside=std::hypot(local[second].inside,split);
            result.faces.push_back({f,owner.cell,second,AffineResidualFaceKind3D::Interior,
                checked(raw),checked(indicator)});
        }else{
            l.natural=std::hypot(l.natural,indicator);
            result.faces.push_back({f,owner.cell,0,bc->second.kind,checked(raw),checked(indicator)});
        }
    }
    W total=0;
    for(const auto& l:local){
        const W norm0=std::hypot(l.volume,l.inside,l.natural);
        total=std::hypot(total,norm0);
        result.cells.push_back({checked(l.div),checked(l.strong),checked(l.volume),
            checked(l.inside),checked(l.natural),checked(norm0)});
    }
    result.global_indicator=checked(total);
    return result;
}
} // namespace toxal::fem
