#include "toxal/linalg/gmres.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
using namespace toxal::linalg;
int main(int argc,char**argv){
 if(argc!=2)return 2;
 std::ofstream cases(std::string(argv[1])+"/cases.csv"),points(std::string(argv[1])+"/points.csv");
 if(!cases||!points)return 3;
 cases<<std::setprecision(17);points<<std::setprecision(17);
 cases<<"id,n,advection,exponent,jacobi,tol,budget,converged,iterations,initial,reported,message\n";
 points<<"id,index,expected,b,x,ax\n";
 int id=0;
 for(int n:{2,4,8,16,32,64}) for(double a:{0.,.25,4.})for(int exponent:{-400,0,400})for(int pr:{0,1})for(double tol:{1e-14,2e-16,5e-17})for(int bmul:{1,4}){
  const double s=std::ldexp(1.,exponent);
  std::vector<Triplet> ent;std::vector<double>x(n);
  for(int i=0;i<n;++i){
   if(i)ent.push_back({size_t(i),size_t(i-1),(-1-a)*s});
   ent.push_back({size_t(i),size_t(i),(2+a)*s});
   if(i<n-1) ent.push_back({size_t(i),size_t(i+1),-s});
   x[i]=1+(i%7)/8.;
  }
  const auto A=CsrMatrix::from_triplets(n,n,ent);
  const auto b=A.multiply(x);
  GmresOptions o;o.restart=n;o.solver.max_iterations=bmul*n;o.solver.relative_tolerance=tol;o.solver.absolute_tolerance=0.;
  o.solver.preconditioner=pr?PreconditionerType::Jacobi:PreconditionerType::None;
  const auto r=solve_gmres(A,b,o);const auto ax=A.multiply(r.solution);
  cases<<id<<','<<n<<','<<a<<','<<exponent<<','<<pr<<','<<tol<<','<<o.solver.max_iterations<<','<<r.converged<<','<<r.iterations<<','<<r.initial_residual_norm/s<<','<<r.residual_norm/s<<','<<r.message<<'\n';
  for(int i=0;i<n;++i)
   points<<id<<','<<i<<','<<x[i]<<','<<b[i]/s<<','<<r.solution[i]<<','<<ax[i]/s<<'\n';
  ++id;
 }
 std::cout<<"native GMRES solves "<<id<<'\n';
}
