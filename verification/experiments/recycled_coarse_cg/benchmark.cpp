#include "toxal/linalg/recycled_coarse_cg.hpp"
#include "alloc_tracker.hpp"
#include <chrono>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
using namespace toxal::linalg;
using V=std::vector<double>;
CsrMatrix matrix(unsigned family,unsigned n){
 std::vector<Triplet> t;
 if(family==0){for(unsigned i=0;i<n;++i)t.push_back({i,i,i<8?1e-7*(i+1):1.+4.*(i%31)/30});}
 else if(family==1){for(unsigned i=0;i<n;++i){t.push_back({i,i,2.});if(i){t.push_back({i,i-1,-1.});t.push_back({i-1,i,-1.});}}}
 else{
  const unsigned side=std::sqrt(n);V diag(n);auto k=[&](unsigned i){return i%side<side/2?1.:1000.;};
  for(unsigned i=0;i<n;++i){
   unsigned x=i%side,y=i/side;
   for(auto j:{x+1<side?i+1:n,y+1<side?i+side:n})if(j<n){
    double w=2/(1/k(i)+1/k(j));t.push_back({i,j,-w});t.push_back({j,i,-w});diag[i]+=w;diag[j]+=w;
   }
   if(x==0)diag[i]+=k(i);if(y==0)diag[i]+=k(i);if(x+1==side)diag[i]+=k(i);if(y+1==side)diag[i]+=k(i);
  }
  for(unsigned i=0;i<n;++i)t.push_back({i,i,diag[i]});
 }
 return CsrMatrix::from_triplets(n,n,t);
}
V training(unsigned n,unsigned j){
 unsigned side=std::sqrt(n);V b(n);for(unsigned i=0;i<n;++i){double x=std::numbers::pi*(i%side+1)/(side+1),y=std::numbers::pi*(i/side+1)/(side+1);b[i]=std::sin((j==1?2.:1.)*x)*std::sin((j==2?2.:1.)*y);}return b;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;std::filesystem::create_directories(argv[1]);std::string dir=argv[1];
 auto csv=[&](auto n,auto h){std::ofstream f(dir+"/"+n);f<<std::setprecision(17)<<h<<"\n";return f;};
 auto su=csv("summary.csv","id,family,n,base,rhs,method,converged,iterations,residual,limit,validated,dimension,coarse_builds,base_builds,coarse_slots,matvecs");
 auto mat=csv("matrix.csv","id,i,j,v");auto bs=csv("basis.csv","id,basis,i,v");auto aug=csv("augment.csv","id,accepted,dependent,capacity,dimension,builds,training_solves");
 auto sol=csv("solutions.csv","id,rhs,method,i,b,x");auto probe=csv("inverse.csv","id,probe,i,b,z");auto co=csv("cost.csv","id,rhs,method,us,peak,requests");
 auto setup=csv("setup-cost.csv","id,setup_and_training_us");
 unsigned id=0;
 for(unsigned family=0;family<4;++family)for(unsigned lev=0;lev<3;++lev){
  const unsigned n=family==0?std::array{64u,256u,1024u}[lev]:family==1?std::array{64u,256u,1024u}[lev]:std::array{64u,256u,576u}[lev];
  auto A=matrix(family,n);const auto base=family==0?PreconditionerType::None:family==3?PreconditionerType::IncompleteCholesky0:PreconditionerType::Jacobi;
  A.for_each_nonzero([&](auto i,auto j,double x){mat<<id<<','<<i<<','<<j<<','<<x<<"\n";});
  SolverOptions plain{6000,1e-10,1e-14,base};CachedConjugateGradient cached_plain;
  auto start=std::chrono::steady_clock::now();RecycledCoarseCgOptions ro;ro.base_preconditioner=base;
  RecycledCoarseCg rec(A,ro);std::vector<V> Z;
  if(family<2){for(unsigned j=0;j<8;++j){V z(n);for(unsigned i=0;i<n;++i)z[i]=family==0?double(i==j):std::sin(std::numbers::pi*(i+1)*(j+1)/(n+1));Z.push_back(std::move(z));}}
  else for(unsigned j=0;j<3;++j){auto r=family==3?cached_plain.solve(A,training(n,j),plain):solve_conjugate_gradient(A,training(n,j),plain);if(!r.converged)return 4;Z.push_back(std::move(r.solution));}
  const auto a=rec.augment(Z);
  auto setup_t=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
  setup<<id<<','<<setup_t<<"\n";aug<<id<<','<<a.accepted<<','<<a.dependent<<','<<a.capacity_rejected<<','<<a.dimension<<','<<a.coarse_builds<<','<<(family>=2?3:0)<<"\n";
  for(unsigned j=0;j<Z.size();++j)for(unsigned i=0;i<n;++i)bs<<id<<','<<j<<','<<i<<','<<Z[j][i]<<"\n";
  for(unsigned j=0;j<3;++j){
   V b(n);if(family>=2&&j<2){auto b0=training(n,0),b1=training(n,1),b2=training(n,2);for(unsigned i=0;i<n;++i)b[i]=.7*b0[i]-.3*b1[i]+.2*b2[i]+(j?.01*std::sin(.37*(i+1)):0.);}
   else for(unsigned i=0;i<n;++i)b[i]=std::sin((.19+.07*j)*(i+1))+.5*std::cos((.41+.05*j)*(i+1))+.2;
   for(unsigned method=0;method<2;++method){
    SolverResult r;double residual,lim;bool valid;std::size_t dim=0,coarse=0,baseb=0,slots=0,matvecs=0;
    alloc::start();auto t0=std::chrono::steady_clock::now();
    if(method==0){r=family==3?cached_plain.solve(A,b,plain):solve_conjugate_gradient(A,b,plain);baseb=cached_plain.factor_builds();auto ax=A.multiply(r.solution);residual=0.;for(unsigned i=0;i<n;++i)residual=std::hypot(residual,b[i]-ax[i]);lim=std::max(plain.absolute_tolerance,plain.relative_tolerance*r.initial_residual_norm);valid=r.converged&&residual<=lim;}
    else{auto o=plain;o.preconditioner=PreconditionerType::None;auto q=rec.solve(b,o);r=std::move(q.solver);residual=q.independently_recomputed_residual_norm;lim=q.original_residual_limit;valid=q.residual_validated;dim=q.coarse_dimension;coarse=q.coarse_builds;baseb=q.base_factor_builds;slots=q.stored_coarse_doubles;matvecs=q.timings.matvec_calls;}
    double us=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-t0).count();auto mem=alloc::stop();
    co<<id<<','<<j<<','<<method<<','<<us<<','<<mem.peak<<','<<mem.requests<<"\n";
    su<<id<<','<<family<<','<<n<<','<<int(base)<<','<<j<<','<<method<<','<<r.converged<<','<<r.iterations<<','<<residual<<','<<lim<<','<<valid<<','<<dim<<','<<coarse<<','<<baseb<<','<<slots<<','<<matvecs<<"\n";
    for(unsigned i=0;i<n;++i)sol<<id<<','<<j<<','<<method<<','<<i<<','<<b[i]<<','<<r.solution[i]<<"\n";
   }
  }
  unsigned count=n==64?n:3;
  for(unsigned p=0;p<count+Z.size();++p){
   V b(n);if(p<count){if(n==64)b[p]=1.;else for(unsigned i=0;i<n;++i)b[i]=std::sin(.21*(p+1)*(i+1));}
   else b=A.multiply(Z[p-count]);
   const auto x=rec.apply_inverse(b);
   for(unsigned i=0;i<n;++i)probe<<id<<','<<p<<','<<i<<','<<b[i]<<','<<x[i]<<"\n";
  }
  ++id;
 }
 std::cout<<"12 matrices, 72 original/recycled native CG solves, 18 native training solves, inverse-action probes\n";
}
