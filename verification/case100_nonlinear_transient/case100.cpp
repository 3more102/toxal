#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/io/vtk_legacy_3d.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
using namespace toxal::fem;
constexpr double L=.020,Wy=.002,Wz=.002,C0=2.e6,K0=3.,Q0=3.e6,tp=20.;
const double pi=std::numbers::pi;
struct Law{std::string name;double a,b;};
double pulse(double t){if(t<0||t>tp)return 0.;const double u=std::sin(pi*t/tp);return u*u;}
int main(int argc,char**argv){
  if(argc!=2)throw std::invalid_argument("case100 output_directory");
  std::filesystem::path dir(argv[1]);std::filesystem::create_directories(dir);
  std::ofstream steps(dir/"steps.csv"),nodes(dir/"nodes.csv"),cells(dir/"cells.csv"),cost(dir/"timing.csv");
  steps<<std::setprecision(17);nodes<<std::setprecision(17);cells<<std::setprecision(17);cost<<std::setprecision(17);
  steps<<"law,nx,dt,step,time_s,peak_K,source_J,dirichlet_J,physical_storage_J,physical_balance_J,frozen_balance_J,iterations,fixed_point_defect_K\n";
  nodes<<"law,nx,dt,step,time_s,id,x_m,y_m,z_m,theta_K\n";
  cells<<"nx,id,n0,n1,n2,n3\n";
  cost<<"law,nx,dt,steps,wall_seconds\n";
  std::array<Law,3> laws{{{"constant",0,0},{"capacity",0,.06},{"combined",.08,.06}}};
  std::array<std::pair<int,double>,7> grids{{{8,2.},{16,1.},{32,.5},{8,.5},{16,.5},{32,2.},{32,1.}}};
  for(int nx:{8,16,32}){
    auto m=make_box_mesh_3d(0,L,0,Wy,0,Wz,nx,1,1);
    for(size_t j=0;j<m.mesh.elements.size();++j){const auto&t=m.mesh.elements[j];cells<<nx<<','<<j<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<'\n';}
  }
  for(const auto&law:laws)for(auto[nx,dt]:grids){
    auto mesh=make_box_mesh_3d(0,L,0,Wy,0,Wz,nx,1,1);
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(mesh.mesh);
    p.initial_temperature.assign(p.diffusion.mesh.nodes.size(),0.);
    for(size_t j=0;j<p.diffusion.mesh.nodes.size();++j){
      double x=p.diffusion.mesh.nodes[j].x;if(x==0.||std::abs(x-L)<1.e-15)p.diffusion.dirichlet_constraints.push_back({j,0.});
    }
    p.time_dependent_source=[](double x,double,double,double t){return Q0*std::sin(pi*x/L)*pulse(t);};
    p.source_quadrature=TransientHeatSourceQuadrature3D::DegreeThree;
    NonlinearHeatMaterial3D mat{
      [&law](double th){const double k=K0*(1+law.a*th);return SymmetricTensor3D{k,k,k,0,0,0};},
      [&law](double x,double y){return C0*(1+law.b*(x+y)/2.);}
    };
    NonlinearHeatStep3DOptions opt;opt.time_step=dt;opt.max_iterations=40;opt.absolute_tolerance_kelvin=1e-8;
    opt.solver_options.max_iterations=3000;opt.solver_options.relative_tolerance=1e-10;opt.solver_options.absolute_tolerance=1e-12;
    opt.solver_options.preconditioner=toxal::linalg::PreconditionerType::Jacobi;
    opt.audit_physical_storage=true;
    opt.audit_quadrature=NonlinearHeatAuditQuadrature3D::Gauss8;
    opt.conductivity_quadrature=NonlinearHeatConductivityQuadrature3D::DegreeTwo;
    const int count=static_cast<int>(40/dt);
    auto record_nodes=[&](int step,double t){
      for(size_t j=0;j<p.diffusion.mesh.nodes.size();++j){auto n=p.diffusion.mesh.nodes[j];nodes<<law.name<<','<<nx<<','<<dt<<','<<step<<','<<t<<','<<j<<','<<n.x<<','<<n.y<<','<<n.z<<','<<p.initial_temperature[j]<<'\n';}
    };
    record_nodes(0,0.);
    const auto tstart=std::chrono::steady_clock::now();
    for(int step=1;step<=count;++step){
      opt.start_time=(step-1)*dt;
      auto r=solve_nonlinear_heat_step_3d(p,mat,opt);
      if(!r.converged||!r.physical_storage_audit||!r.frozen_diagnostics)throw std::runtime_error("native step not converged: "+law.name);
      const auto&f=*r.frozen_diagnostics;const auto&s=*r.physical_storage_audit;
      p.initial_temperature=std::move(r.temperature);
      double maxv=*std::max_element(p.initial_temperature.begin(),p.initial_temperature.end());
      steps<<law.name<<','<<nx<<','<<dt<<','<<step<<','<<r.time<<','<<300+maxv<<','<<f.source_energy<<','<<f.dirichlet_energy<<','<<s.enthalpy_change_joules<<','<<s.balance_residual_joules<<','<<f.balance_residual<<','<<r.iterations<<','<<r.max_fixed_point_defect_kelvin<<'\n';
      record_nodes(step,r.time);
      if(nx==32&&dt==.5&&(r.time==10.||r.time==20.||r.time==40.)){
        std::vector<double> physical=p.initial_temperature;for(double&v:physical)v+=300.;
        std::ofstream vtk(dir/(law.name+"_t"+std::to_string(int(r.time))+".vtk"));
        toxal::io::write_legacy_vtk_scalar_3d(vtk,p.diffusion.mesh,physical,"temperature_K");
      }
    }
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-tstart).count();
    cost<<law.name<<','<<nx<<','<<dt<<','<<count<<','<<elapsed<<'\n';
    std::cout<<law.name<<" nx="<<nx<<" dt="<<dt<<" steps="<<count<<" elapsed="<<elapsed<<"s\n"<<std::flush;
  }
}
