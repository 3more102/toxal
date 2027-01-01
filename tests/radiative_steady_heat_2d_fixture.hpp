#pragma once
#include "toxal/fvm/steady_heat_2d.hpp"
namespace radiative_fixture {
using namespace toxal;using namespace fvm;
struct Fixture{SteadyHeat2DProblem p;std::array<std::optional<ConvectionRadiationBoundary2D>,4> law;std::vector<double> initial;};
inline Fixture fixture(unsigned nx,unsigned ny,int kind){
 Fixture f;auto&p=f.p;p.nx=nx;p.ny=ny;p.width_m=.04;p.height_m=.02;p.depth_m=.01;
 const double left=kind==2?260.:kind==3?900.:420.;
 p.boundary[0]={HeatBoundaryKind::Temperature,[left](double,double){return left;},0};
 p.conductivity_W_m_K.assign(nx*ny,kind==3?.3:kind==2?1.5:2.);
 p.source_W_m3.assign(nx*ny,0.);
 f.law[1]=ConvectionRadiationBoundary2D{kind==1?0.:15.,kind==0?0.:.85,kind==2?340.:300.,kind==2?360.:285.};
 if(kind==4){for(unsigned j=0;j<ny;++j)for(unsigned i=0;i<nx;++i)p.conductivity_W_m_K[i+nx*j]=i<nx/2?.2:3.;}
 if(kind==5){std::fill(p.source_W_m3.begin(),p.source_W_m3.end(),90000.);}
 if(kind==6){
   f.law[2]=ConvectionRadiationBoundary2D{12.,.55,315.,290.};
   p.boundary[3]={HeatBoundaryKind::OutwardFlux,[](double,double){return -25.;},0};
   for(unsigned j=0;j<ny;++j)for(unsigned i=0;i<nx;++i){p.conductivity_W_m_K[i+nx*j]=.35+.12*i+.08*j;p.source_W_m3[i+nx*j]=2000.+1500.*i+4200.*j;}
 }
 f.initial.assign(nx*ny,kind==2?325.:kind==3?400.:350.);
 return f;
}
inline RadiativeSteadyHeat2DOptions options(){
 RadiativeSteadyHeat2DOptions o;o.linear_solver={4000,1e-12,1e-17,linalg::PreconditionerType::IncompleteCholesky0};
 o.absolute_cell_residual_W=2e-11;o.relative_cell_residual=1e-9;return o;
}
}
