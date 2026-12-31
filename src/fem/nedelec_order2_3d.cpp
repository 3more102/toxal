#include "toxal/fem/nedelec_order2_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace toxal::fem {
namespace {
using LVec=std::array<long double,3>;
LVec cross(const EdgeVector3D& a,const EdgeVector3D& b) {
    return {static_cast<long double>(a[1])*b[2]-static_cast<long double>(a[2])*b[1],
            static_cast<long double>(a[2])*b[0]-static_cast<long double>(a[0])*b[2],
            static_cast<long double>(a[0])*b[1]-static_cast<long double>(a[1])*b[0]};
}
long double dot(const LVec& a,const LVec& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
LVec scaled(LVec a,long double factor) {
    for(auto& x:a)x*=factor;
    return a;
}
LVec widen(const EdgeVector3D& a) {return {a[0],a[1],a[2]};}
double finite_result(long double x) {
    const auto d=static_cast<double>(x);
    if(!std::isfinite(d))throw std::overflow_error("Second-order Nedelec numerical overflow.");
    return d;
}
template<class IndexRange>
long double moment(double volume,const IndexRange& ids) {
    std::array<unsigned,4> exponents{};
    for(unsigned i:ids)++exponents[i];
    constexpr std::array<unsigned,8> factorial{{1,1,2,6,24,120,720,5040}};
    long double numerator=6.0L*volume;
    for(auto a:exponents)numerator*=factorial[a];
    return numerator/factorial[3+ids.size()];
}
void validate(const NedelecOrder2Tetrahedron3D& e) {
    if(!(e.volume>0)||!std::isfinite(e.volume))
        throw std::invalid_argument("Invalid second-order Nedelec volume.");
    for(const auto& g:e.gradients)for(double x:g)if(!std::isfinite(x))
        throw std::invalid_argument("Invalid second-order Nedelec gradient.");
    for(const auto& i:e.basis_indices) {
        if(*std::max_element(i.begin(),i.end())>=4 || i[1]==i[2])
            throw std::invalid_argument("Invalid second-order Nedelec basis index.");
    }
}
struct BasisTerm {
    std::array<unsigned,2> m{};
    LVec vector{};
};
struct CurlTerm {
    unsigned m{};
    LVec vector{};
};
struct Polynomial {
    std::array<BasisTerm,2> value{};
    std::array<CurlTerm,3> curl{};
};
Polynomial polynomial(const NedelecOrder2Tetrahedron3D& e,std::size_t i) {
    const auto [a,b,c]=e.basis_indices[i];
    const auto& g=e.gradients;
    return {{{{{a,b},widen(g[c])},{{a,c},scaled(widen(g[b]),-1)}}},
            {{{b,cross(g[a],g[c])},{c,scaled(cross(g[a],g[b]),-1)},
             {a,scaled(cross(g[b],g[c]),2)}}}};
}
} // namespace
NedelecOrder2Tetrahedron3D make_nedelec_order2_tetrahedron_3d(
    const TetrahedralMesh3D& mesh,std::size_t element) {
    const auto p=evaluate_tetrahedron_p1_physical_gradients_3d(mesh,element);
    NedelecOrder2Tetrahedron3D out;
    out.gradients=p.gradients;out.volume=std::abs(p.signed_jacobian_determinant)/6.;
    const auto& ids=mesh.elements.at(element);
    std::array<unsigned,4> order{0,1,2,3};
    std::sort(order.begin(),order.end(),[&](unsigned a,unsigned b){return ids[a]<ids[b];});
    std::size_t j=0;
    for(unsigned u=0;u<4;++u)for(unsigned v=u+1;v<4;++v) {
        const auto a=order[u],b=order[v];
        for(unsigned mode:{0u,1u}) {
            out.dofs[j]={NedelecOrder2Dof3D::Entity::Edge,{ids[a],ids[b],ids[b]},mode};
            out.basis_indices[j++]={mode==0?a:b,a,b};
        }
    }
    for(unsigned u=0;u<4;++u)for(unsigned v=u+1;v<4;++v)for(unsigned w=v+1;w<4;++w) {
        const auto a=order[u],b=order[v],c=order[w];
        out.dofs[j]={NedelecOrder2Dof3D::Entity::Face,{ids[a],ids[b],ids[c]},0};
        out.basis_indices[j++]={a,b,c};
        out.dofs[j]={NedelecOrder2Dof3D::Entity::Face,{ids[a],ids[b],ids[c]},1};
        out.basis_indices[j++]={b,c,a};
    }
    validate(out);
    return out;
}
NedelecOrder2Evaluation3D evaluate_nedelec_order2_3d(
    const NedelecOrder2Tetrahedron3D& e,double r,double s,double t) {
    validate(e);
    const auto lambda=evaluate_tetrahedron_p1_basis_3d(r,s,t).values;
    NedelecOrder2Evaluation3D out;
    for(std::size_t i=0;i<20;++i) {
        const auto poly=polynomial(e,i);
        for(unsigned d=0;d<3;++d) {
            long double v=0,c=0;
            for(const auto& q:poly.value)v+=static_cast<long double>(lambda[q.m[0]])*lambda[q.m[1]]*q.vector[d];
            for(const auto& q:poly.curl)c+=static_cast<long double>(lambda[q.m])*q.vector[d];
            out.value[i][d]=finite_result(v);out.curl[i][d]=finite_result(c);
        }
    }
    return out;
}
NedelecOrder2Matrices3D nedelec_order2_element_matrices_3d(
    const NedelecOrder2Tetrahedron3D& e) {
    validate(e);
    std::array<Polynomial,20> p{};
    for(std::size_t i=0;i<20;++i)p[i]=polynomial(e,i);
    NedelecOrder2Matrices3D out;
    for(std::size_t i=0;i<20;++i)for(std::size_t j=i;j<20;++j) {
        long double m=0,k=0;
        for(const auto& a:p[i].value)for(const auto& b:p[j].value)
            m+=dot(a.vector,b.vector)*moment(e.volume,std::array{a.m[0],a.m[1],b.m[0],b.m[1]});
        for(const auto& a:p[i].curl)for(const auto& b:p[j].curl)
            k+=dot(a.vector,b.vector)*moment(e.volume,std::array{a.m,b.m});
        out.mass[i][j]=out.mass[j][i]=finite_result(m);
        out.curl_curl[i][j]=out.curl_curl[j][i]=finite_result(k);
    }
    return out;
}
} // namespace toxal::fem
