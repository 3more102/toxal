#include "toxal/fvm/transient_heat_3d.hpp"
#include "toxal/physics/cartesian_optical_heat_3d.hpp"

#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <string_view>
#include <vector>

int main(int argc,char** argv) {
    using namespace toxal;
    const std::string_view output=argc>1?argv[1]:"ledger";
    const std::string_view optical=argc>2?argv[2]:"lit";
    if (argc>3 || (output!="ledger" && output!="profile") ||
        (optical!="lit" && optical!="dark")) {
        std::cerr<<"Usage: toxal_cartesian_photothermal_3d [ledger|profile] [lit|dark]\n";
        return 2;
    }
    try {
        constexpr std::size_t nx=5, ny=4, nz=17, slabs=256;
        constexpr double depth=0x1p-20, width=2*depth, height=3*depth;
        constexpr double conductivity=1.7, capacity=1.6e6, initial=300.;
        fvm::CartesianCellFaces3D grid;
        const auto create_faces=[](std::size_t count,double extent,bool graded) {
            std::vector<double> axis;
            for (std::size_t i=0;i<=count;++i) {
                const double t=static_cast<double>(i)/static_cast<double>(count);
                axis.push_back(extent*t*(graded?.75+.25*t:1.));
            }
            axis.back()=extent;
            return axis;
        };
        grid[0]=create_faces(nx,width,false);
        grid[1]=create_faces(ny,height,false);
        grid[2]=create_faces(nz,depth,true);
        const auto planes=create_faces(slabs,depth,false);
        std::vector<optics::Complex> epsilon;
        for (std::size_t i=0;i<slabs;++i) {
            const optics::Complex index=i<slabs/2?optics::Complex{1.7,0.}:optics::Complex{2.25,.18};
            epsilon.push_back(index*index);
        }
        const auto heat=physics::project_cartesian_optical_heat_3d(grid,planes,epsilon,
            {1.5*depth,1.,1.35,optical=="lit"?5e8:0.});
        fvm::TransientHeat3DProblem p;
        p.spatial.nx=nx; p.spatial.ny=ny; p.spatial.nz=nz;
        p.spatial.width_m=width; p.spatial.height_m=height; p.spatial.depth_m=depth;
        p.spatial.axis_faces_m=grid;
        p.spatial.conductivity_W_m_K.assign(nx*ny*nz,conductivity);
        p.spatial.source_W_m3=heat.cell_density_W_m3;
        p.volumetric_capacity_J_m3_K.assign(nx*ny*nz,capacity);
        p.initial_temperature_K.assign(nx*ny*nz,initial);
        p.dt_s=.5e-9;
        p.steps=8;
        p.energy_limit_J=1e-21;
        p.source_schedule={{0.,0.},{.5e-9,1.},{2.25e-9,0.}};
        const auto r=fvm::solve_transient_heat_3d(p,
            {2000,1e-13,1e-22,linalg::PreconditionerType::IncompleteCholesky0});
        if (r.state!=fvm::HeatRunState::Complete || r.accepted.size()!=p.steps) {
            std::cerr<<"Photothermal solve did not reach the final time.\n";
            return 1;
        }
        std::cout.imbue(std::locale::classic());
        std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
        if (output=="ledger") {
            std::cout<<"time_s,source_J,outward_J,stored_J,balance_defect_J,linear_iterations\n";
            for (const auto& row:r.accepted) {
                std::cout<<row.time_s<<','<<row.source_J<<','<<row.outward_J<<','
                         <<row.stored_J<<','<<row.signed_balance_defect_J<<','
                         <<row.linear_iterations<<'\n';
            }
        } else {
            std::cout<<"z_left_m,z_right_m,illuminated_source_W_m3,final_temperature_K\n";
            for (std::size_t k=0;k<nz;++k) {
                const auto index=nx/2+nx*(ny/2+ny*k);
                std::cout<<grid[2][k]<<','<<grid[2][k+1]<<','<<heat.cell_density_W_m3[index]
                         <<','<<r.temperature_K[index]<<'\n';
            }
        }
        if (!std::cout) {
            std::cerr<<"Failed writing the photothermal results.\n";
            return 1;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
