#include "toxal/physics/cartesian_tetra_heat_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace toxal::physics {
namespace {
using Vec3=std::array<long double,3>;
using Bary=std::array<long double,4>;
struct Vertex{Vec3 p;Bary b;};
using Face=std::vector<Vertex>;
using Poly=std::vector<Face>;
constexpr long double tol=1e-10L;
Vec3 point(const fem::Point3D& p){return {p.x,p.y,p.z};}
bool near(const Vertex& a,const Vertex& b){
    constexpr long double eps=32*std::numeric_limits<long double>::epsilon();
    for(std::size_t i=0;i<4;++i)if(std::abs(a.b[i]-b.b[i])>eps)return false;
    return true;
}
void append(Face& f,const Vertex& v) {
    if(f.empty()||!near(f.back(),v))f.push_back(v);
}
void unique_append(Face& f,const Vertex& v) {
    if(std::none_of(f.begin(),f.end(),[&](const auto& q){return near(v,q);}))f.push_back(v);
}
Vertex intersection(const Vertex& a,const Vertex& b,std::size_t axis,long double cut){
    // Canonical ordering makes a shared edge's two occurrences produce
    // the same cut vertex even when the polygon orientations differ.
    const Vertex* lo=&a;const Vertex* hi=&b;
    if(lo->p[axis]>hi->p[axis])std::swap(lo,hi);
    const auto den=hi->p[axis]-lo->p[axis];
    if(!(den>0))throw std::range_error("unresolved Cartesian/tetra clipping edge");
    const auto t=(cut-lo->p[axis])/den;
    if(!(t>=0&&t<=1))throw std::range_error("Cartesian/tetra edge parameter outside segment");
    Vertex v{};
    for(std::size_t q=0;q<3;++q)v.p[q]=std::lerp(lo->p[q],hi->p[q],t);
    for(std::size_t q=0;q<4;++q)v.b[q]=std::lerp(lo->b[q],hi->b[q],t);
    v.p[axis]=cut;
    return v;
}
void clip(Poly& poly,std::size_t axis,long double cut,bool upper) {
    const auto signed_d=[&](const Vertex& v){return upper?v.p[axis]-cut:cut-v.p[axis];};
    bool inside=false,outside=false;
    for(const auto& f:poly)for(const auto& v:f){
        const auto d=signed_d(v);inside=inside||d<0;outside=outside||d>0;
    }
    if(!outside)return;
    if(!inside){poly.clear();return;}
    Poly clipped;Face cap;
    for(const auto& f:poly){
        Face g;
        for(std::size_t i=0;i<f.size();++i){
            const auto& a=f[i];const auto& b=f[(i+1)%f.size()];
            const bool ai=signed_d(a)<=0,bi=signed_d(b)<=0;
            if(ai)append(g,a);
            if(ai!=bi)append(g,intersection(a,b,axis,cut));
        }
        if(g.size()>1&&near(g.front(),g.back()))g.pop_back();
        if(g.size()<3)continue;
        for(const auto& q:g)if(q.p[axis]==cut)unique_append(cap,q);
        clipped.push_back(std::move(g));
    }
    if(cap.size()<3)throw std::range_error("unresolved Cartesian/tetra clipped cap");
    const std::size_t u=(axis+1)%3,v=(axis+2)%3;
    long double uc=0,vc=0;
    for(const auto& q:cap){uc+=q.p[u];vc+=q.p[v];}
    uc/=cap.size();vc/=cap.size();
    std::sort(cap.begin(),cap.end(),[&](const auto& a,const auto& b){
        return std::atan2(a.p[v]-vc,a.p[u]-uc)<std::atan2(b.p[v]-vc,b.p[u]-uc);
    });
    clipped.push_back(std::move(cap));
    poly=std::move(clipped);
}
// Reference determinant: absolute determinant of barycentric (lambda1..3)
// differences equals fraction of whole original tetra volume.
long double determinant(const Bary& o,const Bary& a,const Bary& b,const Bary& c){
    const Vec3 u{a[1]-o[1],a[2]-o[2],a[3]-o[3]};
    const Vec3 v{b[1]-o[1],b[2]-o[2],b[3]-o[3]};
    const Vec3 w{c[1]-o[1],c[2]-o[2],c[3]-o[3]};
    return u[0]*(v[1]*w[2]-v[2]*w[1])-u[1]*(v[0]*w[2]-v[2]*w[0])+u[2]*(v[0]*w[1]-v[1]*w[0]);
}
struct Cut{long double fraction{};Bary moments{};};
Cut integrate(const std::array<Vertex,4>& vertices,const Vec3& lo,const Vec3& hi){
    bool contained=true;
    for(const auto& v:vertices)for(std::size_t a=0;a<3;++a)
        if(v.p[a]<lo[a]||v.p[a]>hi[a])contained=false;
    if(contained)return {1,{.25L,.25L,.25L,.25L}};
    Poly faces{{vertices[0],vertices[1],vertices[2]},{vertices[0],vertices[1],vertices[3]},
               {vertices[0],vertices[2],vertices[3]},{vertices[1],vertices[2],vertices[3]}};
    for(std::size_t a=0;a<3;++a){
        clip(faces,a,lo[a],false);if(faces.empty())return {};
        clip(faces,a,hi[a],true);if(faces.empty())return {};
    }
    Bary center{};std::size_t count=0;
    for(const auto& f:faces)for(const auto& v:f){
        for(std::size_t i=0;i<4;++i)center[i]+=v.b[i];
        ++count;
    }
    if(count<12)throw std::range_error("unresolved Cartesian/tetra clipped volume");
    for(auto& q:center)q/=count;
    Cut cut;
    for(const auto& f:faces)for(std::size_t j=1;j+1<f.size();++j){
        const auto& a=f[0].b;const auto& b=f[j].b;const auto& c=f[j+1].b;
        const auto fraction=std::abs(determinant(center,a,b,c));
        cut.fraction+=fraction;
        for(std::size_t i=0;i<4;++i)
            cut.moments[i]+=fraction*(center[i]+a[i]+b[i]+c[i])/4;
    }
    long double m=0;
    for(auto q:cut.moments){if(!(q>=0)||!std::isfinite(q))throw std::range_error("negative or unresolved clipped P1 moment");m+=q;}
    if(!(cut.fraction>0)||!std::isfinite(cut.fraction)||cut.fraction>1+tol||
        std::abs(m-cut.fraction)>tol*cut.fraction)
        throw std::range_error("unresolved Cartesian/tetra cut integral");
    return cut;
}
struct Cartesian{
    std::array<std::vector<long double>,3> axis;
    std::array<std::size_t,3> n;
    Vec3 origin,span;
    std::size_t count;
};
Cartesian source_grid(const fvm::CartesianCellFaces3D& faces){
    Cartesian g{};g.count=1;
    const auto max=std::numeric_limits<std::size_t>::max();
    for(std::size_t a=0;a<3;++a){
        const auto& f=faces[a];
        if(f.size()<2||!std::isfinite(f.front()))throw std::invalid_argument("invalid Cartesian source extent");
        for(std::size_t j=1;j<f.size();++j)
            if(!std::isfinite(f[j])||!(f[j]>f[j-1]))throw std::invalid_argument("Cartesian source faces not strictly increasing");
        g.origin[a]=f.front();g.span[a]=static_cast<long double>(f.back())-f.front();
        if(!(g.span[a]>0)||!std::isfinite(g.span[a]))throw std::invalid_argument("Cartesian source extent out of range");
        g.n[a]=f.size()-1;
        if(g.count>max/g.n[a])throw std::invalid_argument("Cartesian source size overflow");
        g.count*=g.n[a];
        for(double v:f)g.axis[a].push_back((static_cast<long double>(v)-g.origin[a])/g.span[a]);
        for(std::size_t j=1;j<g.axis[a].size();++j)
            if(!(g.axis[a][j]>g.axis[a][j-1]))throw std::range_error("Cartesian source normalized faces unresolved");
    }
    return g;
}
double output(long double v,bool positive_required=false){
    if(!std::isfinite(v)||v>std::numeric_limits<double>::max()||v<0)
        throw std::overflow_error("Cartesian/tetra heat value out of range");
    const auto x=static_cast<double>(v);
    if(positive_required&&v>0&&x==0)throw std::overflow_error("Cartesian/tetra heat value underflow");
    return x;
}
}
CartesianTetraHeat3D project_cartesian_tetra_heat_3d(
    const fvm::CartesianCellFaces3D& faces,std::span<const double> density,
    const fem::TetrahedralMesh3D& mesh){
    const auto g=source_grid(faces);
    if(density.size()!=g.count)throw std::invalid_argument("Cartesian heat source shape mismatch");
    for(double q:density)if(!(q>=0)||!std::isfinite(q))throw std::invalid_argument("Cartesian heat source must be finite nonnegative");
    mesh.validate();
    if(mesh.elements.empty())throw std::invalid_argument("Cartesian/tetra requires nonempty mesh");
    // Require every exterior face to lie on an outer box side; internal
    // holes/disconnected exterior faces fail closed.
    for(const auto& face:fem::extract_boundary_faces_3d(mesh)){
        bool outer=false;
        for(std::size_t a=0;a<3;++a)for(double edge:{faces[a].front(),faces[a].back()}){
            bool all=true;for(auto node:face)all=all&&point(mesh.nodes[node])[a]==edge;
            outer=outer||all;
        }
        if(!outer)throw std::invalid_argument("thermal mesh exterior is not on the Cartesian box");
    }
    std::vector<Vec3> normalized(mesh.nodes.size());
    for(std::size_t i=0;i<mesh.nodes.size();++i){
        const auto p=point(mesh.nodes[i]);
        for(std::size_t a=0;a<3;++a){
            normalized[i][a]=(p[a]-g.origin[a])/g.span[a];
            if(!(normalized[i][a]>=0&&normalized[i][a]<=1))
                throw std::invalid_argument("thermal mesh node outside Cartesian box");
        }
    }
    std::vector<long double> coverage(g.count),expected(g.count),nodal(mesh.nodes.size());
    long double source_power=0;
    Vec3 source_moment{};
    const auto [nx,ny,nz]=g.n;
    for(std::size_t k=0;k<nz;++k)for(std::size_t j=0;j<ny;++j)for(std::size_t i=0;i<nx;++i){
        const auto id=i+nx*(j+ny*k);const std::array<std::size_t,3> ijk{i,j,k};
        long double volume=1;
        for(std::size_t a=0;a<3;++a)volume*=static_cast<long double>(faces[a][ijk[a]+1])-faces[a][ijk[a]];
        if(!(volume>0)||!std::isfinite(volume))throw std::overflow_error("Cartesian source cell volume out of range");
        expected[id]=volume;
        const auto power=volume*density[id];source_power+=power;
        for(std::size_t a=0;a<3;++a)
            source_moment[a]+=power*(g.axis[a][ijk[a]]+g.axis[a][ijk[a]+1])/2;
    }
    CartesianTetraHeat3D result{};
    result.source_power_W=output(source_power,true);
    result.cell_density_W_m3.reserve(mesh.elements.size());
    long double cell_deposited=0;
    for(std::size_t e=0;e<mesh.elements.size();++e){
        const auto& tet=mesh.elements[e];
        std::array<Vertex,4> vertices{};
        Vec3 min{1,1,1},max{0,0,0};
        for(std::size_t i=0;i<4;++i){
            vertices[i].p=normalized[tet[i]];vertices[i].b[i]=1;
            for(std::size_t a=0;a<3;++a){min[a]=std::min(min[a],vertices[i].p[a]);max[a]=std::max(max[a],vertices[i].p[a]);}
        }
        const long double volume=std::abs(fem::evaluate_tetrahedron_p1_physical_gradients_3d(mesh,e).signed_jacobian_determinant)/6.0L;
        if(!(volume>0)||!std::isfinite(volume))throw std::overflow_error("thermal tetra volume out of range");
        std::array<std::size_t,3> first{},last{};
        for(std::size_t a=0;a<3;++a){
            first[a]=static_cast<std::size_t>(std::upper_bound(g.axis[a].begin(),g.axis[a].end(),min[a])-g.axis[a].begin()-1);
            last[a]=static_cast<std::size_t>(std::lower_bound(g.axis[a].begin(),g.axis[a].end(),max[a])-g.axis[a].begin());
            if(first[a]>=last[a]||last[a]>g.n[a])throw std::range_error("thermal tetra extent outside source resolution");
        }
        long double total=0,power=0;Bary moments{};
        for(std::size_t k=first[2];k<last[2];++k)for(std::size_t j=first[1];j<last[1];++j)for(std::size_t i=first[0];i<last[0];++i){
            const auto id=i+nx*(j+ny*k);
            ++result.candidate_pairs;
            const auto cut=integrate(vertices,{g.axis[0][i],g.axis[1][j],g.axis[2][k]},
                        {g.axis[0][i+1],g.axis[1][j+1],g.axis[2][k+1]});
            if(cut.fraction==0)continue;
            ++result.positive_intersections;
            total+=cut.fraction;coverage[id]+=cut.fraction*volume;
            const auto source=volume*density[id];power+=source*cut.fraction;
            for(std::size_t a=0;a<4;++a){moments[a]+=cut.moments[a];nodal[tet[a]]+=source*cut.moments[a];}
        }
        const auto defect=std::abs(total-1);
        result.max_relative_tetra_volume_defect=std::max(result.max_relative_tetra_volume_defect,static_cast<double>(defect));
        if(defect>tol)throw std::range_error("Cartesian cuts do not cover thermal tetra");
        for(auto m:moments)if(std::abs(m-.25L)>tol)throw std::range_error("Cartesian cuts do not recover tetra P1 moments");
        const double rounded=output(power/volume,true);
        result.cell_density_W_m3.push_back(rounded);
        cell_deposited+=rounded*volume;
    }
    result.source_cell_covered_volume_m3.reserve(g.count);
    for(std::size_t i=0;i<g.count;++i){
        const auto defect=std::abs(coverage[i]/expected[i]-1);
        if(defect>tol||!std::isfinite(defect))throw std::invalid_argument("thermal mesh does not cover Cartesian source cell");
        result.max_relative_source_volume_defect=std::max(result.max_relative_source_volume_defect,static_cast<double>(defect));
        result.source_cell_covered_volume_m3.push_back(output(coverage[i],true));
    }
    long double deposited=0;Vec3 moment{};
    result.nodal_load_W.reserve(nodal.size());
    for(std::size_t i=0;i<nodal.size();++i){
        const auto q=output(nodal[i],true);
        result.nodal_load_W.push_back(q);deposited+=q;
        for(std::size_t a=0;a<3;++a)moment[a]+=q*normalized[i][a];
    }
    result.deposited_power_W=output(deposited,true);
    if(source_power>0){
        if(std::abs(deposited-source_power)>tol*source_power||std::abs(cell_deposited-source_power)>tol*source_power)
            throw std::range_error("Cartesian/tetra heat power imbalance");
        for(std::size_t a=0;a<3;++a){
            const auto defect=std::abs(moment[a]-source_moment[a])/source_power;
            if(!std::isfinite(defect)||defect>tol)throw std::range_error("Cartesian/tetra first heat moment imbalance");
            result.max_normalized_first_moment_defect=std::max(result.max_normalized_first_moment_defect,static_cast<double>(defect));
        }
    }else if(deposited!=0||cell_deposited!=0)throw std::range_error("unexpected heat from dark input");
    return result;
}
CartesianOpticalTetraHeat3D project_cartesian_optical_tetra_heat_3d(
    const fvm::CartesianCellFaces3D& source_faces,std::span<const double> optical_planes,
    std::span<const optics::Complex> epsilon,const PlanarIllumination& illumination,
    const fem::TetrahedralMesh3D& mesh) {
    auto cart=project_cartesian_optical_heat_3d(source_faces,optical_planes,epsilon,illumination);
    auto tetra=project_cartesian_tetra_heat_3d(source_faces,cart.cell_density_W_m3,mesh);
    if(std::abs(tetra.deposited_power_W-cart.absorbed_W)>tol*cart.absorbed_W)
        throw std::range_error("Cartesian optical to tetrahedral power balance failed");
    return {std::move(cart),std::move(tetra)};
}
}
