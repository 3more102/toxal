#include "toxal/linalg/gmres.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>

using namespace toxal::linalg;

int main() {
    std::cout << std::setprecision(12)
              << "side,drift,restart,mode,iterations,relative_residual,max_error,us1,us2,us3,us4,us5\n";
    for (std::size_t n : {8, 16, 24, 32, 40}) {
        for (double drift : {0., 0.25, 1., 5.}) {
            const auto dim = n*n;
            std::vector<Triplet> entries;
            std::vector<double> b(dim);
            // Five-point diffusion plus horizontal upwind term, x = 1.
            for (std::size_t i = 0; i < dim; ++i) {
                entries.push_back({i, i, 4. + drift});
                if (i%n) entries.push_back({i, i-1, -1.-drift});
                if (i%n+1 < n) entries.push_back({i, i+1, -1.});
                if (i >= n) entries.push_back({i, i-n, -1.});
                if (i+n < dim) entries.push_back({i, i+n, -1.});
                b[i] = (i%n == 0 ? 1.+drift : 0.) + (i%n+1 == n)
                     + (i < n) + (i+n >= dim);
            }
            const auto a = CsrMatrix::from_triplets(dim, dim, entries);
            for (std::size_t restart : {8, 30}) {
                GmresOptions opts{};
                opts.restart = restart;
                opts.solver.preconditioner = PreconditionerType::IncompleteLu0;
                std::array<std::array<double, 5>, 2> us{};
                std::array<SolverResult, 2> results;
                for (int rep = -1; rep < 5; ++rep) {
                    for (int j = 0; j < 2; ++j) {
                        int mode = (j + rep + 1) % 2;
                        auto start = std::chrono::steady_clock::now();
                        auto r = (mode ? solve_gmres_refined_ilu0 : solve_gmres)(a, b, opts, {});
                        auto elapsed = std::chrono::steady_clock::now()-start;
                        if (!r.converged) return 1;
                        if (rep >= 0) us[mode][rep] =
                            std::chrono::duration<double, std::micro>(elapsed).count();
                        results[mode] = std::move(r);
                    }
                }
                for (int mode : {0, 1}) {
                    const auto& r = results[mode];
                    const auto ax = a.multiply(r.solution);
                    double err = 0, residual = 0, norm = 0;
                    for (std::size_t i = 0; i < dim; ++i) {
                        err = std::max(err, std::abs(r.solution[i]-1));
                        residual += (ax[i]-b[i])*(ax[i]-b[i]);
                        norm += b[i]*b[i];
                    }
                    double rel = std::sqrt(residual/norm);
                    if (!(rel <= 1e-10 && err < 1e-7)) return 2;
                    std::cout << n << ',' << drift << ',' << restart << ','
                              << (mode ? "two" : "one") << ',' << r.iterations
                              << ',' << rel << ',' << err;
                    for (double v : us[mode]) std::cout << ',' << v;
                    std::cout << '\n';
                }
            }
        }
    }
}
