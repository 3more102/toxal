#include "toxal/linalg/certified_affine_envelope.hpp"
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
namespace toxal::linalg {
namespace {
const double inf=std::numeric_limits<double>::infinity();
struct Interval{double lo,hi;};
bool supported(){
#if defined(__FAST_MATH__)
    return false;
#else
    if(!std::numeric_limits<double>::is_iec559||std::numeric_limits<double>::radix!=2||
       std::numeric_limits<double>::digits!=53||FLT_EVAL_METHOD!=0||
       std::numeric_limits<double>::has_denorm!=std::denorm_present||std::fegetround()!=FE_TONEAREST)return false;
    volatile double tiny=std::numeric_limits<double>::denorm_min();
    volatile double sum=tiny+tiny;
    volatile double half=0.5;
    volatile double normal=std::numeric_limits<double>::min();
    volatile double sub=normal*half;
    return tiny>0&&sum>tiny&&sub>0&&sub<normal&&std::nextafter(0.,1.)==tiny;
#endif
}
double down(double x){return std::nextafter(x,-inf);}
double up(double x){return std::nextafter(x,inf);}
bool add(double a,double b,bool upward,double& v){
    // Adding exact 0, or exactly opposite finite numbers, is exact.
    if(a==0){v=b;return std::isfinite(v);}
    if(b==0){v=a;return std::isfinite(v);}
    if(a==-b){v=0;return true;}
    const double x=a+b;
    if(!std::isfinite(x))return false;
    v=upward?up(x):down(x);return std::isfinite(v);
}
bool mul(double a,double b,bool upward,double& v){
    if(a==0||b==0){v=0;return true;}
    if(a==1){v=b;return std::isfinite(v);}
    if(b==1){v=a;return std::isfinite(v);}
    const double x=a*b;
    if(!std::isfinite(x))return false;
    v=upward?up(x):down(x);return std::isfinite(v);
}
bool midpoint(const Interval& a,const Interval& b,Interval& m){
    // Identical bounds and values keep exact constants tight.
    if(a.lo==b.lo&&a.hi==b.hi){m=a;return true;}
    double l0,l1,u0,u1;
    return mul(a.lo,0.5,false,l0)&&mul(b.lo,0.5,false,l1)&&add(l0,l1,false,m.lo)&&
           mul(a.hi,0.5,true,u0)&&mul(b.hi,0.5,true,u1)&&add(u0,u1,true,m.hi);
}
double lower_abs(Interval x){
    if(x.lo>=0)return x.lo;
    if(x.hi<=0)return -x.hi;
    return 0;
}
double upper_abs(Interval x){return std::max(std::abs(x.lo),std::abs(x.hi));}
struct Top{double first{},second{};std::size_t index{std::numeric_limits<std::size_t>::max()};};
Top top(const std::vector<Interval>& x){
    Top t;
    for(std::size_t i=0;i<x.size();++i){const double v=upper_abs(x[i]);
        if(v>t.first){t.second=t.first;t.first=v;t.index=i;}
        else t.second=std::max(t.second,v);
    }
    return t;
}
struct Leaf{std::vector<Interval> a,b;std::size_t depth{};};
bool scaled(double x,double width,bool upward,double& v){
    if(!mul(x,width,upward,v))return false;
    v=std::max(0.,v);return true;
}
bool chord(double a,double b,double width,bool upward,double& out){
    // Convex average first: avoid overflow of a+b; identical exact values
    // can avoid artificial widening before multiplication by dyadic width.
    if(a==b)return scaled(a,width,upward,out);
    double x,y,z;
    if(!scaled(a,0.5,upward,x)||!scaled(b,0.5,upward,y)||!add(x,y,upward,z))return false;
    return scaled(std::max(0.,z),width,upward,out);
}
bool leaf_bounds(const Leaf& leaf,std::vector<Interval>& mid,double& lo,double& hi,bool& linear){
    const auto n=leaf.a.size();mid.resize(n);linear=false;
    const auto at=top(leaf.a),bt=top(leaf.b);
    const double width=std::ldexp(1.,-static_cast<int>(leaf.depth));
    // Test dominance of a single signed line at both closed endpoints.
    for(std::size_t i=0;i<n;++i){
        const auto a=leaf.a[i],b=leaf.b[i];const double oa=at.index==i?at.second:at.first,ob=bt.index==i?bt.second:bt.first;
        if(a.lo>=oa&&b.lo>=ob&&a.lo>=0&&b.lo>=0){
            linear=true;return chord(a.lo,b.lo,width,false,lo)&&chord(a.hi,b.hi,width,true,hi);
        }
        if(-a.hi>=oa&&-b.hi>=ob&&a.hi<=0&&b.hi<=0){
            linear=true;return chord(-a.hi,-b.hi,width,false,lo)&&chord(-a.lo,-b.lo,width,true,hi);
        }
    }
    double jensen=0;
    for(std::size_t i=0;i<n;++i){
        if(!midpoint(leaf.a[i],leaf.b[i],mid[i]))return false;
        jensen=std::max(jensen,lower_abs(mid[i]));
    }
    return scaled(jensen,width,false,lo)&&chord(at.first,bt.first,width,true,hi);
}
}
CertifiedEnvelopeIntegral enclose_affine_absolute_envelope(
    std::span<const Binary64AffineLine> lines,const CertifiedEnvelopeOptions& o){
    if(lines.empty()||!std::isfinite(o.absolute_tolerance)||o.absolute_tolerance<0||
       !std::isfinite(o.relative_tolerance)||o.relative_tolerance<0||o.maximum_depth>52)
       throw std::invalid_argument("certified envelope inputs");
    double scale=0;
    for(const auto& l:lines){
        if(!std::isfinite(l.left)||!std::isfinite(l.right))throw std::invalid_argument("certified envelope endpoint");
        scale=std::max({scale,std::abs(l.left),std::abs(l.right)});
    }
    CertifiedEnvelopeIntegral bad;
    if(!supported()){bad.status=CertifiedEnvelopeStatus::ArithmeticUnsupported;return bad;}
    if(lines.size()>o.maximum_lines||o.maximum_leaves==0){bad.status=CertifiedEnvelopeStatus::BudgetLimited;bad.upper=scale;return bad;}
    // Requested tolerance chosen from supplied scale, computed downward so
    // classifying Enclosed never relies on rounding the requested tolerance up.
    double rel,target;
    if(!scaled(scale,o.relative_tolerance,false,rel)||!add(rel,o.absolute_tolerance,false,target))return bad;
    target=std::max(0.,target);
    Leaf initial;initial.a.reserve(lines.size());initial.b.reserve(lines.size());
    for(const auto& l:lines){initial.a.push_back({l.left,l.left});initial.b.push_back({l.right,l.right});}
    std::vector<Leaf> pending;pending.push_back(std::move(initial));std::size_t leaves=1,splits=0,linear_count=0,depth=0;
    double global_lo=0,global_hi=0;
    while(!pending.empty()){
        Leaf leaf=std::move(pending.back());pending.pop_back();
        std::vector<Interval> mid;
        double lo,hi;bool linear;
        if(!leaf_bounds(leaf,mid,lo,hi,linear)||lo<0||hi<lo)return bad;
        const double width=std::ldexp(1.,-static_cast<int>(leaf.depth));
        double gap,local_tolerance;
        if(!add(hi,-lo,true,gap)||!scaled(target,width,false,local_tolerance))return bad;
        gap=std::max(0.,gap);
        if(!linear&&gap>local_tolerance&&leaves<o.maximum_leaves&&leaf.depth<o.maximum_depth){
            // Midpoint intervals computed by leaf_bounds are used by both children.
            Leaf left{std::move(leaf.a),mid,leaf.depth+1};
            Leaf right{std::move(mid),std::move(leaf.b),leaf.depth+1};
            pending.push_back(std::move(right));pending.push_back(std::move(left));
            ++leaves;++splits;continue;
        }
        if(linear)++linear_count;
        depth=std::max(depth,leaf.depth);
        if(!add(global_lo,lo,false,global_lo)||!add(global_hi,hi,true,global_hi))return bad;
        global_lo=std::max(0.,global_lo);
    }
    // Trivial pointwise bound f<=max endpoint magnitude, independent of all
    // subdivision rounding. It can safely sharpen the accumulated upper.
    global_hi=std::min(global_hi,scale);
    double gap;
    if(global_hi<global_lo||!add(global_hi,-global_lo,true,gap))return bad;
    const auto status=gap<=target?CertifiedEnvelopeStatus::Enclosed:CertifiedEnvelopeStatus::BudgetLimited;
    return {status,global_lo,global_hi,leaves,splits,linear_count,depth};
}
}
