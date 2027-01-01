#include "toxal/fem/affine_robin_operator_3d.hpp"
#include "../linalg/csr_exact_dot.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <set>
#include <stdexcept>

namespace toxal::fem {
namespace {
using W=long double;
using V=std::array<W,3>;
using Matrix=std::array<V,3>;
using Factors=std::array<Matrix,3>;

V point(Point3D p){
    if(!std::isfinite(p.x)||!std::isfinite(p.y)||!std::isfinite(p.z))
        throw std::invalid_argument("Affine Robin face coordinates must be finite.");
    return {p.x,p.y,p.z};
}
V sub(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
W norm(V v){return std::hypot(v[0],v[1],v[2]);}
double checked(W x){
    if(!std::isfinite(x)||std::abs(x)>static_cast<W>(std::numeric_limits<double>::max()))
        throw std::overflow_error("Affine Robin result is not representable.");
    return static_cast<double>(x);
}
constexpr std::array<unsigned,4> fac{1,1,2,6};
// Integral of lambda_i lambda_j lambda_k divided by face area.
unsigned moment_numerator(unsigned i,unsigned j,unsigned k){
    std::array<unsigned,3> count{};++count[i];++count[j];++count[k];
    return fac[count[0]]*fac[count[1]]*fac[count[2]];
}
W moment(unsigned i,unsigned j,unsigned k){
    return static_cast<W>(moment_numerator(i,j,k))/60;
}
// Each vertex weight lambda_k is positive in the relative interior.
// The three weighted mass matrices are SPD; factor once for the squared
// temperature-gap norm without expanding a signed quadratic form.
const Factors& moment_factors(){
    static const Factors factors=[]{
        Factors out{};
        for(unsigned k=0;k<3;++k)for(unsigned i=0;i<3;++i)for(unsigned j=0;j<=i;++j){
            W t=moment(i,j,k);
            for(unsigned a=0;a<j;++a)t-=out[k][i][a]*out[k][j][a];
            if(i==j){
                if(!(t>0))throw std::logic_error("Affine Robin moment Gram not SPD.");
                out[k][i][j]=std::sqrt(t);
            }else out[k][i][j]=t/out[k][j][j];
        }
        return out;
    }();
    return factors;
}
struct Sum{
    W s{},c{};
    void add(W x){
        const W t=s+x;
        c+=std::abs(s)>=std::abs(x)?(s-t)+x:(x-t)+s;
        s=t;
    }
    W value()const{return s+c;}
};
// Exact signed dyadic product numerators, reusing the native CSR limb
// accumulator. Integer moment multiplicities are added before division
// or geometric scaling. Extract a nearest-even working significand,
// then combine exponents with the positive face area; the numerator may
// lie outside binary64 even if the integrated output is representable.
struct ExactProductSum{
    using Acc=toxal::linalg::detail::ExactAccumulator;
    Acc positive{},negative{};
    void add(double x,double y,unsigned multiplicity){
        for(unsigned m=0;m<multiplicity;++m)
            toxal::linalg::detail::add_exact_product(positive,negative,x,y);
    }
    W scaled(W area,W denominator)const{
        namespace exact=toxal::linalg::detail;
        const auto end=exact::differing_limb_end(positive,negative);
        if(end==0)return 0;
        const bool neg=negative[end-1]>positive[end-1];
        const auto magnitude=neg?exact::subtract_accumulators(negative,positive,end):
                                 exact::subtract_accumulators(positive,negative,end);
        const int highest=exact::highest_set_bit(magnitude,end);
        const int shift=std::max(0,highest-std::numeric_limits<W>::digits+1);
        W significand=0;
        for(int b=highest;b>=shift;--b)
            significand=2*significand+(exact::get_bit(magnitude,static_cast<std::size_t>(b))?1:0);
        if(shift>0 && exact::get_bit(magnitude,static_cast<std::size_t>(shift-1)) &&
           (exact::any_bits_below(magnitude,static_cast<std::size_t>(shift-1)) ||
            exact::get_bit(magnitude,static_cast<std::size_t>(shift)))) ++significand;
        int es=0,ea=0;
        const W ms=std::frexp(significand,&es),ma=std::frexp(area,&ea);
        const W result=std::scalbn(ms*ma/denominator,
            exact::kProductBaseExponent+shift+es+ea);
        return neg?-result:result;
    }
};
struct WideFace{
    W area{},net{},gap{};
    Matrix matrix{};
    V load{},residual{};
};
WideFace integrate(const std::array<Point3D,3>& vertices,
                   const std::array<double,3>& transfer,
                   const std::array<double,3>& ambient,
                   const std::array<double,3>& u){
    if(std::fegetround()!=FE_TONEAREST)
        throw std::invalid_argument("Affine Robin exact product sums require nearest rounding.");
    V h{},ta{},d{};
    for(unsigned i=0;i<3;++i){
        if(!(transfer[i]>=0)||!std::isfinite(transfer[i])||
           !std::isfinite(ambient[i])||!std::isfinite(u[i]))
            throw std::invalid_argument("Affine Robin values must be finite and h nonnegative.");
        h[i]=transfer[i];ta[i]=ambient[i];
        d[i]=static_cast<W>(u[i])-ta[i];
        if(!std::isfinite(d[i]))throw std::overflow_error("Affine Robin temperature difference range.");
    }
    const auto p=point(vertices[0]);
    const W area=norm(cross(sub(point(vertices[1]),p),sub(point(vertices[2]),p)))/2;
    if(!(area>0)||!std::isfinite(area))
        throw std::invalid_argument("Affine Robin face geometry must have positive finite area.");
    WideFace r;r.area=area;
    for(unsigned i=0;i<3;++i)for(unsigned j=0;j<=i;++j){
        W m=0;
        for(unsigned k=0;k<3;++k)m+=h[k]*moment(i,j,k);
        r.matrix[i][j]=r.matrix[j][i]=area*m;
    }
    for(unsigned i=0;i<3;++i){
        ExactProductSum ambient_load,residual;
        for(unsigned j=0;j<3;++j)for(unsigned k=0;k<3;++k){
            const unsigned numerator=moment_numerator(i,j,k);
            ambient_load.add(transfer[k],ambient[j],numerator);
            // Sum both signed dyadic products exactly before rounding;
            // no separately rounded M*u and M*ambient subtraction.
            residual.add(transfer[k],u[j],numerator);
            residual.add(transfer[k],-ambient[j],numerator);
        }
        r.load[i]=ambient_load.scaled(area,60);
        r.residual[i]=residual.scaled(area,60);
    }
    ExactProductSum net;
    for(unsigned j=0;j<3;++j)for(unsigned k=0;k<3;++k){
        const unsigned numerator=j==k?2:1;
        net.add(transfer[k],u[j],numerator);
        net.add(transfer[k],-ambient[j],numerator);
    }
    r.net=net.scaled(area,12);
    // h-weighted gap via a sum of squared Gram factors, no subtracting
    // two separately assembled large energies. Scale before combining.
    const auto& l=moment_factors();
    W total=0;
    for(unsigned k=0;k<3;++k)if(h[k]>0){
        const W scale=std::sqrt(area)*std::sqrt(h[k]);
        for(unsigned i=0;i<3;++i){
            Sum component;
            for(unsigned j=i;j<3;++j)component.add(l[k][j][i]*(scale*d[j]));
            total=std::hypot(total,component.value());
        }
    }
    r.gap=total;
    return r;
}
AffineRobinFaceOperator3D narrow(const WideFace& a){
    AffineRobinFaceOperator3D r;
    r.area=checked(a.area);
    if(r.area==0)throw std::overflow_error("Affine Robin area below output resolution.");
    for(unsigned i=0;i<3;++i){
        for(unsigned j=0;j<3;++j)r.matrix[i][j]=checked(a.matrix[i][j]);
        r.ambient_load[i]=checked(a.load[i]);r.outward_nodal_heat[i]=checked(a.residual[i]);
    }
    r.net_outward_heat=checked(a.net);r.weighted_temperature_gap=checked(a.gap);
    return r;
}
BoundaryFace3D canonical(BoundaryFace3D f){std::sort(f.begin(),f.end());return f;}
} // namespace

AffineRobinFaceOperator3D integrate_affine_robin_face_3d(
    const std::array<Point3D,3>& vertices,const std::array<double,3>& transfer,
    const std::array<double,3>& ambient,const std::array<double,3>& temperature){
    return narrow(integrate(vertices,transfer,ambient,temperature));
}
AffineRobinBoundaryOperator3D assemble_affine_robin_boundary_3d(
    const TetrahedralMesh3D& mesh,std::span<const double> u,
    std::span<const AffineRobinFaceData3D> faces){
    if(u.size()!=mesh.nodes.size())throw std::invalid_argument("Affine Robin temperature size mismatch.");
    for(double x:u)if(!std::isfinite(x))throw std::invalid_argument("Nonfinite nodal temperatures.");
    std::set<BoundaryFace3D> exterior;
    for(auto f:extract_boundary_faces_3d(mesh))exterior.insert(canonical(f));
    std::set<BoundaryFace3D> seen;
    std::vector<Sum> nodal(u.size());
    Sum net;W gap=0;
    AffineRobinBoundaryOperator3D r;r.faces.reserve(faces.size());
    for(const auto& f:faces){
        const auto key=canonical(f.nodes);
        if(!exterior.contains(key)||!seen.insert(key).second)
            throw std::invalid_argument("Affine Robin faces must be unique actual exterior faces.");
        std::array<Point3D,3> p{};std::array<double,3> t{};
        for(unsigned i=0;i<3;++i){p[i]=mesh.nodes[f.nodes[i]];t[i]=u[f.nodes[i]];}
        const auto a=integrate(p,f.transfer,f.ambient,t);
        for(unsigned i=0;i<3;++i)nodal[f.nodes[i]].add(a.residual[i]);
        net.add(a.net);gap=std::hypot(gap,a.gap);
        r.faces.push_back(narrow(a));
    }
    r.outward_nodal_heat.reserve(u.size());
    for(const auto& n:nodal)r.outward_nodal_heat.push_back(checked(n.value()));
    r.net_outward_heat=checked(net.value());r.weighted_temperature_gap=checked(gap);
    return r;
}
} // namespace toxal::fem
