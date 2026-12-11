#include "toxal/fem/mesh3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include "../../src/fem/element_jacobian_sequence.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

int main() {
    using namespace toxal::fem;
    try {
        for (auto nz:{128U,208U}) {
            auto box=make_box_mesh_3d(0,1,0,.5,0,.25,128,128,nz);
            const auto n=box.mesh.elements.size();
            detail::ElementJacobianSequence values(n);
            const auto jac=[&](std::size_t k) {
                return std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(box.mesh,k)
                                .signed_jacobian_determinant);
            };
            std::size_t runs=0;
            double last=0;
            for (std::size_t k=0;k<n;++k) {
                const auto v=jac(k);
                if (!std::isfinite(v) || !(v>0)) throw std::runtime_error("Invalid determinant");
                if (v!=last) { ++runs; last=v; }
                values.append(v);
            }
            auto cursor=values.cursor();
            for (std::size_t k=0;k<n;++k) {
                if (cursor.next()!=jac(k)) throw std::runtime_error("Lossy determinant replay");
            }
            if (values.is_dense() || values.run_count()!=runs) throw std::runtime_error("Unexpected representation");
            std::cout<<nz<<','<<n<<','<<runs<<','<<n*sizeof(double)<<','
                     <<values.run_count()*(sizeof(double)+sizeof(std::size_t))<<'\n';
        }
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
