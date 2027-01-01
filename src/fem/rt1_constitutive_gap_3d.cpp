#include "toxal/fem/rt1_constitutive_gap_3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace toxal::fem {
namespace {
using W=long double;
using Vec=std::array<W,3>;
using Coefficients=std::array<Vec,10>;
using Gram=std::array<std::array<W,10>,10>;

[[nodiscard]] Vec point(Point3D x) { return {x.x,x.y,x.z}; }
[[nodiscard]] Vec sub(Vec a,Vec b) {return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
[[nodiscard]] Vec cross(Vec a,Vec b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
[[nodiscard]] W dot(Vec a,Vec b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
[[nodiscard]] bool finite(Vec v) {return std::isfinite(v[0])&&std::isfinite(v[1])&&std::isfinite(v[2]);}
[[nodiscard]] double narrow(W x) {
    if (!(x>=0) || !std::isfinite(x) || x>static_cast<W>(std::numeric_limits<double>::max()))
        throw std::overflow_error("RT1 constitutive gap is not representable.");
    return static_cast<double>(x);
}

struct ScaledNorm {
    W scale{}, squares{};
    void add(W v) {
        const W x=std::abs(v);
        if (!std::isfinite(x)) throw std::overflow_error("RT1 gap component is not finite.");
        if (x==0) return;
        if (x>scale) {
            const W r=scale/x;squares=1+squares*r*r;scale=x;
        } else {
            const W r=x/scale;squares+=r*r;
        }
    }
    [[nodiscard]] W value() const { return scale*std::sqrt(squares); }
};

// Degree-two tetrahedral Bernstein coefficients: four vertices then six
// edges. Normalized product moments are exact integer ratios:
// <B_a B_b> = c_a c_b prod(alpha_i+beta_i)! / 840.
constexpr std::array<std::array<unsigned,2>,10> pairs{{
    {0,0},{1,1},{2,2},{3,3},{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}
}};
constexpr std::array<unsigned,5> factorial{1,1,2,6,24};
[[nodiscard]] const Gram& mass_factor() {
    static const Gram lower=[] {
        Gram l{};
        for (std::size_t i=0;i<pairs.size();++i) {
            for (std::size_t j=0;j<=i;++j) {
                std::array<unsigned,4> count{};
                for (auto p:pairs[i]) ++count[p];
                for (auto p:pairs[j]) ++count[p];
                W v=(pairs[i][0]==pairs[i][1]?1:2)*(pairs[j][0]==pairs[j][1]?1:2);
                for(auto c:count) v*=factorial[c];
                v/=840;
                for(std::size_t k=0;k<j;++k) v-=l[i][k]*l[j][k];
                if(i==j) {
                    if(!(v>0)) throw std::logic_error("RT1 Bernstein Gram is not SPD.");
                    l[i][j]=std::sqrt(v);
                } else l[i][j]=v/l[j][j];
            }
        }
        return l;
    }();
    return lower;
}

struct InverseFactor {
    W dx,dy,dz,xy,xz,ly,zy,lz;
    [[nodiscard]] Vec apply(Vec x) const {
        // K=D R D, R=L L^T; z=L^-1 D^-1 x; |z|^2=x^T K^-1 x.
        const W a=x[0]/dx,b=(x[1]/dy-xy*a)/ly;
        return {a,b,(x[2]/dz-xz*a-zy*b)/lz};
    }
};

[[nodiscard]] InverseFactor factor(const SymmetricTensor3D& k) {
    validate_symmetric_tensor_3d(k);
    const W dx=std::sqrt(static_cast<W>(k.xx));
    const W dy=std::sqrt(static_cast<W>(k.yy));
    const W dz=std::sqrt(static_cast<W>(k.zz));
    const W xy=static_cast<W>(k.xy)/dx/dy;
    const W xz=static_cast<W>(k.xz)/dx/dz;
    const W yz=static_cast<W>(k.yz)/dy/dz;
    const W ly=std::sqrt(1-xy*xy),zy=(yz-xy*xz)/ly;
    const W lz=std::sqrt(1-xz*xz-zy*zy);
    if (!(ly>0 && lz>0)) throw std::invalid_argument("RT1 gap unresolved SPD factor.");
    return {dx,dy,dz,xy,xz,ly,zy,lz};
}

[[nodiscard]] Vec conductive_gradient(const SymmetricTensor3D& k, Vec g) {
    return {static_cast<W>(k.xx)*g[0]+static_cast<W>(k.xy)*g[1]+static_cast<W>(k.xz)*g[2],
            static_cast<W>(k.xy)*g[0]+static_cast<W>(k.yy)*g[1]+static_cast<W>(k.yz)*g[2],
            static_cast<W>(k.xz)*g[0]+static_cast<W>(k.yz)*g[1]+static_cast<W>(k.zz)*g[2]};
}
} // namespace

RT1ConstitutiveGap3D compute_rt1_constitutive_gap_3d(
    const TetrahedralMesh3D& mesh,
    std::span<const double> nodal_temperature,
    std::span<const SymmetricTensor3D> conductivity,
    std::span<const RT1FluxCell3D> flux_cells) {
    mesh.validate();
    if(nodal_temperature.size()!=mesh.nodes.size() ||
       conductivity.size()!=mesh.elements.size() ||
       flux_cells.size()!=mesh.elements.size())
        throw std::invalid_argument("RT1 gap fields must match mesh sizes.");
    for(double u:nodal_temperature)
        if(!std::isfinite(u)) throw std::invalid_argument("RT1 gap temperature must be finite.");

    RT1ConstitutiveGap3D result;
    result.cell_gaps.reserve(mesh.elements.size());
    ScaledNorm global;
    const auto& l=mass_factor();
    for(std::size_t c=0;c<mesh.elements.size();++c) {
        const auto& t=mesh.elements[c];
        const auto& cell=flux_cells[c];
        std::array<Vec,4> p{},v{};
        for(std::size_t a=0;a<4;++a) {
            p[a]=point(mesh.nodes[t[a]]);
            if(point(cell.vertices[a])!=p[a])
                throw std::invalid_argument("RT1 gap cell geometry/order mismatch.");
            v[a]=point(cell.flux_at_vertices_W_m2[a]);
            if(!finite(v[a]) || !std::isfinite(cell.affine_source_at_vertices_W_m3[a]))
                throw std::invalid_argument("RT1 gap flux/source data must be finite.");
        }
        const Vec e1=sub(p[1],p[0]),e2=sub(p[2],p[0]),e3=sub(p[3],p[0]);
        const Vec c1=cross(e2,e3),c2=cross(e3,e1),c3=cross(e1,e2);
        const W det=dot(e1,c1);
        if(!std::isfinite(det)||det==0) throw std::invalid_argument("RT1 gap invalid geometry.");
        const W root_v=std::sqrt(std::abs(det))/std::sqrt(W{6});
        if(!(root_v>0)||!std::isfinite(root_v)) throw std::overflow_error("RT1 gap volume range.");
        const W u0=nodal_temperature[t[0]],
            u1=static_cast<W>(nodal_temperature[t[1]])-u0,
            u2=static_cast<W>(nodal_temperature[t[2]])-u0,
            u3=static_cast<W>(nodal_temperature[t[3]])-u0;
        Vec grad{};
        for(unsigned j=0;j<3;++j) grad[j]=(u1*c1[j]+u2*c2[j]+u3*c3[j])/det;
        if(!finite(grad)) throw std::overflow_error("RT1 gap gradient range.");
        const auto& k=conductivity[c];
        const auto inv=factor(k);
        const auto kg=conductive_gradient(k,grad);
        for(auto& q:v) for(unsigned j=0;j<3;++j) q[j]+=kg[j];
        Coefficients b{};
        for(unsigned a=0;a<4;++a) b[a]=v[a];
        // q_RT1 correction = -1/4 sum_{i<j} lambda_i lambda_j
        // (x_i-x_j)(f_i-f_j); edge Bernstein basis is 2 lambda_i lambda_j.
        for(unsigned a=4;a<10;++a) {
            const auto i=pairs[a][0],j=pairs[a][1];
            const auto dx=sub(p[i],p[j]);
            const W df=static_cast<W>(cell.affine_source_at_vertices_W_m3[i])-
                cell.affine_source_at_vertices_W_m3[j];
            for(unsigned d=0;d<3;++d)
                b[a][d]=v[i][d]/2+v[j][d]/2-dx[d]*df/8;
        }
        for(auto& q:b) {
            q=inv.apply(q);
            for(auto& x:q) x*=root_v;
        }
        ScaledNorm local;
        // Positive Gram Cholesky factors in the tensor and Bernstein spaces.
        for(unsigned a=0;a<10;++a) for(unsigned d=0;d<3;++d) {
            W sum=0; for(unsigned j=a;j<10;++j) sum+=l[j][a]*b[j][d];
            local.add(sum);
        }
        const W gap=local.value();
        const double cell_gap=narrow(gap);
        result.cell_gaps.push_back(cell_gap);
        result.maximum_cell_gap=std::max(result.maximum_cell_gap,cell_gap);
        global.add(gap);
    }
    result.global_gap=narrow(global.value());
    return result;
}
} // namespace toxal::fem
