#include "alloc_tracker.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/linalg/conjugate_gradient.hpp"
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>
using namespace toxal::fem;using namespace toxal::linalg;
using Clock=std::chrono::steady_clock;
template<class T>auto stream(const std::filesystem::path&p,T h){std::ofstream f(p);f<<h<<"\n"<<std::setprecision(17);return f;}
struct Solve{SolverResult r;double shift{};unsigned attempts{};std::string err;};
SolverOptions opts(unsigned m){
 SolverOptions o{10000,1e-11,1e-12,m==0?PreconditionerType::Jacobi:PreconditionerType::IncompleteCholesky0};
#ifndef BASELINE_ONLY
 if(m==2)o.preconditioner=PreconditionerType::ShiftedIncompleteCholesky0;
#endif
 return o;
}
void metadata(Solve& s){
#ifndef BASELINE_ONLY
 s.shift=s.r.ic0_relative_shift;s.attempts=s.r.ic0_factor_attempts;
#endif
}
int main(int argc,char**argv){
 if(argc<2)return 2;const std::filesystem::path dir=argv[1];std::filesystem::create_directories(dir);
 auto summary=stream(dir/"summary.csv","id,family,n,contrast,mode,dofs,iterations,converged,shift,attempts,residual,reason");
 auto nodes=stream(dir/"values.csv","id,node,x,y,z,value,rhs");
 auto costs=stream(dir/"cost.csv","id,us,peak,largest,requests");
 auto mesh=stream(dir/"tetrahedra.csv","id,a,b,c,d");
 auto matrices=stream(dir/"matrices.csv","id,i,j,value");
 unsigned trial=0,pass=0,strict_fail=0,shift_fail=0;
 for(unsigned fam=0;fam<2;++fam)for(unsigned n:{4,6,8})for(double contrast:{1.,10.,100.})for(unsigned m=0;m<3;++m){
 #ifdef BASELINE_ONLY
 if(m==2)continue;
 #endif
 const std::string id=std::to_string(fam)+"_"+std::to_string(n)+"_"+std::to_string(static_cast<int>(contrast))+"_"+std::to_string(m);
 ++trial;Solve s;std::vector<double>b;ScalarDiffusion3DProblem p;std::size_t dofs{};
 if(fam==0){
   // Algebraic SPD fixture: direct sum of known positive definite 4-cycles
   // plus graph-Laplacian couplings (PSD), then positive diagonal congruence.
   constexpr double B[4][4]={{4,3,0,-5},{3,9,-6,0},{0,-6,9,-4},{-5,0,-4,9}};
   const unsigned blocks=n*n;dofs=4*blocks;std::vector<Triplet> ts;
   std::vector<double> sc(dofs),u(dofs);
   for(unsigned i=0;i<dofs;++i){sc[i]=std::pow(contrast,(i%4)/3.);u[i]=(.25+std::sin(.17*i))/sc[i];}
   for(unsigned block=0;block<blocks;++block)for(unsigned i=0;i<4;++i)for(unsigned j=0;j<4;++j)if(B[i][j]){unsigned a=4*block+i,c=4*block+j;ts.push_back({a,c,sc[a]*B[i][j]*sc[c]});}
   for(unsigned block=0;block+1<blocks;++block){auto a=4*block+3,c=4*(block+1);double k=.04;ts.push_back({a,a,k*sc[a]*sc[a]});ts.push_back({c,c,k*sc[c]*sc[c]});ts.push_back({a,c,-k*sc[a]*sc[c]});ts.push_back({c,a,-k*sc[a]*sc[c]});}
   const auto A=CsrMatrix::from_triplets(dofs,dofs,ts);b=A.multiply(u);
   A.for_each_nonzero([&](std::size_t i,std::size_t j,double v){matrices<<id<<","<<i<<","<<j<<","<<v<<"\n";});
   alloc::start();auto st=Clock::now();
   try{s.r=solve_conjugate_gradient(A,b,opts(m));metadata(s);}catch(const std::exception&e){s.err=e.what();}
   auto stats=alloc::stop();costs<<id<<","<<std::chrono::duration<double,std::micro>(Clock::now()-st).count()<<","<<stats.peak<<","<<stats.largest<<","<<stats.requests<<"\n";
 }else{
   auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);p.mesh=std::move(box.mesh);dofs=p.mesh.nodes.size();
   const double a=(contrast-1)/6.;
   // Rotated conductivity with eigenvalues (1,1,contrast) along (1,-1,2).
   p.diffusivity_tensor=[a](double,double,double){return SymmetricTensor3D{1+a,1+a,1+4*a,-a,2*a,-2*a};};
   p.source=[contrast](double,double,double){return 2*(contrast+2);};
   for(auto f:box.boundary_faces)p.dirichlet_faces.push_back({f,[](double x,double y,double z){return x*(1-x)+y*(1-y)+z*(1-z);}});
   for(auto t:p.mesh.elements)mesh<<id<<","<<t[0]<<","<<t[1]<<","<<t[2]<<","<<t[3]<<"\n";
   alloc::start();auto st=Clock::now();
   try{auto r=solve_scalar_diffusion_3d(p,opts(m));s.r=std::move(r.linear_solver);metadata(s);}catch(const std::exception&e){s.err=e.what();}
   auto stats=alloc::stop();costs<<id<<","<<std::chrono::duration<double,std::micro>(Clock::now()-st).count()<<","<<stats.peak<<","<<stats.largest<<","<<stats.requests<<"\n";
 }
 pass+=s.r.converged;strict_fail+=m==1&&!s.r.converged;shift_fail+=m==2&&!s.r.converged;
 summary<<id<<","<<fam<<","<<n<<","<<contrast<<","<<m<<","<<dofs<<","<<s.r.iterations<<","<<s.r.converged<<","<<s.shift<<","<<s.attempts<<","<<s.r.residual_norm<<","<<(s.err.empty()?"ok":s.err)<<"\n";
 if(s.r.converged)for(std::size_t i=0;i<dofs;++i){
   Point3D x=fam==0?Point3D{}:p.mesh.nodes[i];
   nodes<<id<<","<<i<<","<<x.x<<","<<x.y<<","<<x.z<<","<<s.r.solution[i]<<","<<(fam==0?b[i]:0)<<"\n";
 }
 }
 std::cout<<pass<<"/"<<trial<<" accepted; strict failures="<<strict_fail<<"; shifted failures="<<shift_fail<<"\n";
 return shift_fail?1:0;
}
