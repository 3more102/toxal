#include "toxal/fem/affine_robin_operator_3d.hpp"
#include "toxal/fem/diffusion_3d.hpp"
#include "toxal/fem/energy_balance_3d.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
namespace {
using namespace toxal::fem;
double value(Point3D p){return 1+p.x+2*p.y-p.z;}
double transfer(Point3D p){return 1+p.x+2*p.y;}
double ambient(Point3D p){return 2-p.x+p.y+p.z;}
double max_error(std::span<const double>a,std::span<const double>b){
    if(a.size()!=b.size())throw std::runtime_error("length mismatch");
    double x=0;for(std::size_t i=0;i<a.size();++i)x=std::max(x,std::abs(a[i]-b[i]));return x;
}
}
int main(int argc,char** argv){
    using namespace toxal::fem;
    using namespace toxal::linalg;
    if(argc!=4)throw std::runtime_error("driver nodes cells faces");
    std::ofstream nodes(argv[1]),cells(argv[2]),faces(argv[3]);
    if(!nodes||!cells||!faces)throw std::runtime_error("CSV path error");
    nodes<<std::setprecision(17)<<"n,node,x,y,z,exact,load,degree2_csr,degree4_csr,degree2_mf,degree4_mf\n";
    cells<<"n,cell,n0,n1,n2,n3\n";faces<<"n,face,n0,n1,n2\n";
    std::cout<<std::setprecision(17)<<"n,cells,faces,nodes,default_error,high_error,default_mf_error,high_mf_error,high_csr_vs_mf,default_csr_vs_mf,legacy_exact_trial_free_residual,high_exact_trial_free_residual,legacy_solved_free_residual,high_solved_free_residual,legacy_factors,high_factors,default_iterations,high_iterations,default_mf_iterations,high_mf_iterations\n";
    for(std::size_t n:{1,2,4,8}){
        auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
        auto& mesh=box.mesh;
        for(std::size_t i=0;i<mesh.elements.size();i+=2)std::swap(mesh.elements[i][1],mesh.elements[i][2]);
        ScalarDiffusion3DProblem p;p.mesh=mesh;p.cell_diffusivity.assign(mesh.elements.size(),1.);
        std::vector<double> exact,load(mesh.nodes.size(),0.);
        for(auto x:mesh.nodes)exact.push_back(value(x));
        std::vector<AffineRobinFaceData3D> data;
        for(std::size_t fi=0;fi<box.boundary_faces.size();++fi){
            auto f=box.boundary_faces[fi];
            // Mixed external face winding, preserved local vertex association.
            if(fi%2==0)std::reverse(f.begin(),f.end());
            std::array<double,3> h{},a{};
            for(unsigned i=0;i<3;++i){h[i]=transfer(mesh.nodes[f[i]]);a[i]=ambient(mesh.nodes[f[i]]);}
            data.push_back({f,h,a});
            p.robin_faces.push_back({f,[](double x,double y,double z){return transfer({x,y,z});},
                                    [](double x,double y,double z){return ambient({x,y,z});}});
            unsigned axis=3;double side=-1;
            for(unsigned j=0;j<3;++j)for(double e:{0.,1.}){
                bool all=true;for(auto id:f){const auto q=mesh.nodes[id];const std::array<double,3> s{q.x,q.y,q.z};all&=s[j]==e;}
                if(all){axis=j;side=e;}
            }
            if(axis==3)throw std::runtime_error("non-axis-aligned cube face");
            // Exact volume weak action for affine u, constant conductivity:
            // integral grad(u) dot grad(N_i) = surface integral Ni grad(u)·n.
            const std::array<double,3> g{1,2,-1};
            const double rate=(side==0?-1.:1.)*g[axis]/(6.*static_cast<double>(n)*static_cast<double>(n));
            for(auto id:f)load[id]+=rate;
            faces<<n<<','<<fi<<','<<f[0]<<','<<f[1]<<','<<f[2]<<'\n';
        }
        const auto exact_boundary=assemble_affine_robin_boundary_3d(mesh,exact,data);
        for(std::size_t i=0;i<load.size();++i)load[i]+=exact_boundary.outward_nodal_heat[i];
        const SolverOptions opt{8000,1e-13,1e-15,PreconditionerType::Jacobi};
        // Default must be exactly the legacy rule; no policy change for old callers.
        const auto lo=solve_scalar_diffusion_3d_with_assembled_load(p,load,opt);
        const auto lm=solve_scalar_diffusion_matrix_free_3d(p,opt,load);
        const auto la=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,exact,load);
        const auto ls=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,lo.values,load);
        p.robin_quadrature=RobinFaceQuadrature3D::DegreeFourPositive;
        const auto hi=solve_scalar_diffusion_3d_with_assembled_load(p,load,opt);
        const auto hm=solve_scalar_diffusion_matrix_free_3d(p,opt,load);
        const auto ha=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,exact,load);
        const auto hs=evaluate_diffusion_energy_balance_3d_with_assembled_load(p,hi.values,load);
        if(!lo.linear_solver.converged||!lm.forward.linear_solver.converged||!hi.linear_solver.converged||!hm.forward.linear_solver.converged)
          throw std::runtime_error("stationary manufactured solver did not converge");
        const double he=max_error(hi.values,exact),hfm=max_error(hm.forward.values,exact);
        if(he>1e-9||hfm>1e-9||ha.max_free_equation_residual>1e-12||
           lm.stored_robin_factors!=3*data.size()||hm.stored_robin_factors!=6*data.size())
          throw std::runtime_error("stationary higher rule verification failed");
        std::cout<<n<<','<<mesh.elements.size()<<','<<data.size()<<','<<mesh.nodes.size()<<','
          <<max_error(lo.values,exact)<<','<<he<<','<<max_error(lm.forward.values,exact)<<','<<hfm<<','
          <<max_error(hi.values,hm.forward.values)<<','<<max_error(lo.values,lm.forward.values)<<','
          <<la.max_free_equation_residual<<','<<ha.max_free_equation_residual<<','<<ls.max_free_equation_residual<<','<<hs.max_free_equation_residual<<','
          <<lm.stored_robin_factors<<','<<hm.stored_robin_factors<<','<<lo.linear_solver.iterations<<','<<hi.linear_solver.iterations<<','
          <<lm.forward.linear_solver.iterations<<','<<hm.forward.linear_solver.iterations<<'\n';
        for(std::size_t i=0;i<mesh.nodes.size();++i){
            const auto q=mesh.nodes[i];nodes<<n<<','<<i<<','<<q.x<<','<<q.y<<','<<q.z<<','<<exact[i]<<','<<load[i]<<','
              <<lo.values[i]<<','<<hi.values[i]<<','<<lm.forward.values[i]<<','<<hm.forward.values[i]<<'\n';
        }
        for(std::size_t i=0;i<mesh.elements.size();++i){const auto t=mesh.elements[i];cells<<n<<','<<i<<','<<t[0]<<','<<t[1]<<','<<t[2]<<','<<t[3]<<'\n';}
    }
}
