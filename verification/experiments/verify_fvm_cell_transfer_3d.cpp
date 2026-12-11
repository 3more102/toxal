#include "toxal/fvm/conservative_cell_transfer_3d.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <string_view>
#include <vector>

int main(int argc, char** argv) {
    using toxal::fvm::CartesianCellFaces3D;
    const bool scale=argc==2 && std::string_view(argv[1])=="--scale";
    if (argc>2 || (argc==2 && !scale)) return 2;
    const std::size_t n=scale?80:8, m=scale?96:11;
    const std::array<double,3> cut{.25,.5,.75};
    const std::array<double,3> low{-1.,2.,-2.}, high{3.,5.,4.};
    CartesianCellFaces3D src,dst;
    std::array<std::vector<double>,3> exact_axis;
    for (std::size_t a=0;a<3;++a) {
        for (std::size_t i=0;i<=n;++i)
            src[a].push_back(static_cast<double>(i)/static_cast<double>(n));
        for (std::size_t i=0;i<=m;++i) {
            const double t=static_cast<double>(i)/static_cast<double>(m);
            dst[a].push_back(t*(.65+.35*t));
        }
        dst[a].back()=1.;
        // Closed-form antiderivative of one discontinuous scalar factor.
        const auto primitive=[&](double x) {
            return low[a]*x+(high[a]-low[a])*std::max(0.,x-cut[a]);
        };
        for (std::size_t i=0;i<m;++i)
            exact_axis[a].push_back((primitive(dst[a][i+1])-primitive(dst[a][i]))/
                                    (dst[a][i+1]-dst[a][i]));
    }
    std::vector<double> input;
    input.reserve(n*n*n);
    for (std::size_t k=0;k<n;++k)
        for (std::size_t j=0;j<n;++j)
            for (std::size_t i=0;i<n;++i)
                input.push_back((src[0][i]<cut[0]?low[0]:high[0])*
                                (src[1][j]<cut[1]?low[1]:high[1])*
                                (src[2][k]<cut[2]?low[2]:high[2]));
    const auto start=std::chrono::steady_clock::now();
    const auto result=toxal::fvm::transfer_cell_averages_3d(src,dst,input);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    long double whole=0;
    double max_error=0;
    std::size_t cell=0;
    for (std::size_t k=0;k<m;++k)
        for (std::size_t j=0;j<m;++j)
            for (std::size_t i=0;i<m;++i) {
                const double q=result[cell++];
                const double reference=exact_axis[0][i]*exact_axis[1][j]*exact_axis[2][k];
                max_error=std::max(max_error,std::abs(q-reference));
                const auto volume=static_cast<long double>(dst[0][i+1]-dst[0][i])*
                        (dst[1][j+1]-dst[1][j])*(dst[2][k+1]-dst[2][k]);
                whole+=volume*q;
            }
    const auto true_defect=std::abs(whole+3.5L); // 2 * 3.5 * (-.5) W.
    std::cout << std::setprecision(12) << "source_cells=" << input.size()
              << " destination_cells=" << result.size() << " seconds=" << seconds
              << " integrated_W=" << whole << " defect_W=" << true_defect
              << " max_error_W_m3=" << max_error << '\n';
    return true_defect<=5e-12L && max_error<=5e-11 ? 0 : 1;
}
