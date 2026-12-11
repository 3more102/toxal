#include "toxal/physics/cartesian_optical_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <vector>

int main(int argc, char** argv) {
    using namespace toxal;
    const bool scale=argc==2 && std::string_view(argv[1])=="--scale";
    if (argc>2 || (argc==2 && !scale)) return 2;
    constexpr double depth=0x1p-20;
    const std::array extents{2*depth,3*depth,depth};
    const std::array layers{optics::Layer{{1.7,0.},depth/2},
                            optics::Layer{{2.25,.18},depth/2}};
    const physics::PlanarIllumination light{1.5*depth,1.,1.35,5e8};
    constexpr std::size_t n=256;
    const std::size_t m=scale?96:5, kmax=scale?97:7;
    fvm::CartesianCellFaces3D grid;
    for (std::size_t a=0;a<3;++a) {
        const auto count=a==2?kmax:m;
        for (std::size_t i=0;i<=count;++i) {
            const double t=static_cast<double>(i)/static_cast<double>(count);
            grid[a].push_back(extents[a]*t*(.75+.25*t));
        }
        grid[a].back()=extents[a];
    }
    std::vector<double> planes;
    std::vector<optics::Complex> epsilon;
    for (std::size_t i=0;i<=n;++i)
        planes.push_back(depth*static_cast<double>(i)/n);
    for (std::size_t i=0;i<n;++i) {
        const auto index=layers[i<n/2?0:1].index;
        epsilon.push_back(index*index);
    }
    const auto start=std::chrono::steady_clock::now();
    const auto r=physics::project_cartesian_optical_heat_3d(grid,planes,epsilon,light);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    const auto stack=optics::normal_incidence_stack(
        light.vacuum_wavelength_m,light.incident_index,light.exit_index,layers);
    const auto reference=light.irradiance_W_m2*extents[0]*extents[1]*stack.absorptance;
    long double integrated=0.;
    std::size_t c=0;
    double max_local_relative_error=0.;
    for (std::size_t k=0;k<kmax;++k) {
        const auto hi=grid[2][k+1],lo=grid[2][k];
        // Independent 1D all-interval integration, no Cartesian sweep data.
        long double loss=0.;
        for (std::size_t i=0;i<n;++i)
            loss+=r.optical.cell_absorptance[i]*
                std::max(0.,std::min(hi,planes[i+1])-std::max(lo,planes[i]))/(planes[i+1]-planes[i]);
        const auto expected=light.irradiance_W_m2*loss/(hi-lo);
        for (std::size_t j=0;j<m;++j)
            for (std::size_t i=0;i<m;++i) {
                const auto q=r.cell_density_W_m3.at(c++);
                max_local_relative_error=std::max(max_local_relative_error,
                    static_cast<double>(std::abs(q-expected)/std::max(1.L,std::abs(expected))));
                integrated+=static_cast<long double>(q)*(hi-lo)*
                    (grid[0][i+1]-grid[0][i])*(grid[1][j+1]-grid[1][j]);
            }
    }
    const auto relative_optical=std::abs(r.absorbed_W-reference)/reference;
    std::vector<double> coarse_planes;
    std::vector<optics::Complex> coarse_epsilon;
    for (std::size_t i=0;i<=n;i+=2) coarse_planes.push_back(planes[i]);
    for (std::size_t i=0;i<n;i+=2) coarse_epsilon.push_back(epsilon[i]);
    const auto coarse=optics::solve_helmholtz_1d(light.vacuum_wavelength_m,
        light.incident_index,light.exit_index,coarse_planes,coarse_epsilon);
    const auto coarse_error=std::abs(r.incident_W*coarse.absorptance-reference)/reference;
    const auto conservation=std::abs(integrated-r.absorbed_W);
    std::cout << std::setprecision(13) << "slabs=" << n << " cells=" << c << " seconds=" << seconds
              << " incident_W=" << r.incident_W << " absorbed_W=" << r.absorbed_W
              << " independent_stack_W=" << reference << " stack_relative_error=" << relative_optical
              << " coarse_stack_relative_error=" << coarse_error
              << " transfer_defect_W=" << conservation
              << " max_local_relative_error=" << max_local_relative_error << '\n';
    return c==r.cell_density_W_m3.size() && relative_optical<2e-4 && relative_optical<.35*coarse_error &&
            conservation<1e-16L && max_local_relative_error<1e-12 ? 0 : 1;
}
