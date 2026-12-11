#include "space_time_tensor_fixture.hpp"
#if defined(TOXAL_RESTART_CUBIC_CAPACITY)
#include "dynamic_capacity_quadrature_fixture.hpp"
#endif
#include "toxal/io/thermal_checkpoint_3d.hpp"

#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string_view>

#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace {
using namespace thermal_tensor_witness;
constexpr double step = .25;
constexpr std::size_t split = 3;
constexpr std::size_t end = 6;
struct FieldCheck {
    std::uint64_t fingerprint{14695981039346656037ULL};
    double error{};
};

FieldCheck verify_field(const TetrahedralMesh3D& mesh, const std::vector<double>& field,
                        double t) {
    check(field.size()==mesh.nodes.size(),"wrong checkpoint field extent");
    FieldCheck r;
    for (std::size_t j=0; j<field.size(); ++j) {
        const auto& node=mesh.nodes[j];
        check(std::isfinite(field[j]),"nonfinite checkpoint field");
#if defined(TOXAL_RESTART_CUBIC_CAPACITY)
        const double expected=thermal_capacity_witness::temperature(node.x,t);
#else
        const double expected=temperature(node.x,node.y,node.z,t);
#endif
        r.error=std::max(r.error,std::abs(field[j]-expected));
        auto bits=std::bit_cast<std::uint64_t>(field[j]);
        for (unsigned b=0; b<8; ++b,bits>>=8U) {
            r.fingerprint=(r.fingerprint^(bits&255U))*1099511628211ULL;
        }
    }
    check(r.error<=1e-8,"analytical temperature mismatch");
    return r;
}
}

int main(int argc,char** argv) {
    try {
        check(argc==5,"usage: WITNESS 8|16|32|48 full|resume|failure CHECKPOINT BINARY_FIELDS");
        const std::string_view grid=argv[1],mode=argv[2];
        check(grid=="8" || grid=="16" || grid=="32" || grid=="48","invalid restart mesh");
        check(mode=="full" || mode=="resume" || mode=="failure","invalid restart mode");
        const std::filesystem::path file(argv[3]);
        const auto n=static_cast<unsigned>(std::atoi(argv[1]));
#if defined(TOXAL_RESTART_CUBIC_CAPACITY)
        // Compile this recipe into a distinct executable so the existing
        // executable identity sidecar also binds the quadrature selection.
        auto problem=thermal_capacity_witness::make_problem(n,true,true);
#else
        auto problem=make_problem(n,"full");
#endif
        const auto& mesh=problem.diffusion.mesh;
        constexpr auto zero=std::chrono::steady_clock::duration::zero();
        auto write_time=zero;
        auto read_time=zero;
        TransientHeat3DOptions options;
        options.scheme=TransientHeat3DScheme::CrankNicolson;
        options.time_step=step;
        options.steps=end;
        options.retain_step_solutions=false;
        options.solver_options.relative_tolerance=1e-13;
        options.solver_options.preconditioner=toxal::linalg::PreconditionerType::IncompleteCholesky0;
        std::size_t offset=0;
        if (mode=="full") {
            check(!std::filesystem::exists(file),"checkpoint test will not replace an existing file");
        } else {
            const auto started=std::chrono::steady_clock::now();
            auto restored=toxal::io::load_verified_transient_heat_checkpoint_file_3d(file,mesh);
            read_time+=std::chrono::steady_clock::now()-started;
            check(restored.time==static_cast<double>(split)*step,"wrong restart time");
            options.start_time=restored.time;
            problem.initial_temperature=std::move(restored.temperature);
            offset=split;
            options.steps=end-split;
        }
        if (mode=="failure") options.solver_options.max_iterations=1;
        const std::filesystem::path export_path(argv[4]);
        check(!std::filesystem::exists(export_path),"field witness already exists");
        std::ofstream field_bytes(export_path,std::ios::binary);
        check(static_cast<bool>(field_bytes),"cannot create field witness");
        std::size_t accepted=0, published=0;
        options.on_step=[&](std::size_t i,double t,const auto& field) {
            check(i==published && t==static_cast<double>(offset+i)*step,"wrong published step");
            ++published;
            if (i==0) {
                const auto observed=verify_field(mesh,field,t);
                std::cerr<<"initial,"<<observed.fingerprint<<'\n';
            }
        };
        options.on_accepted_step=[&](std::size_t i,const auto& field,const auto& ledger,const auto& solve) {
            check(mode!="failure","forced nonconvergence published an accepted step");
            check(i==accepted+1 && solve.converged,"out-of-order accepted solve");
            ++accepted;
            const auto index=offset+i;
            const auto t=static_cast<double>(index)*step;
            check(ledger.time==t,"wrong ledger time");
            const auto observed=verify_field(mesh,field,t);
#if defined(TOXAL_RESTART_CUBIC_CAPACITY)
            const double expected_storage=thermal_capacity_witness::stored_energy(t);
            const double expected_source=expected_storage-thermal_capacity_witness::stored_energy(t-step);
            const double expected_step_storage=expected_source;
            constexpr double expected_robin=0., expected_dirichlet=0.;
#else
            const double midpoint=t-step/2.;
            const double expected_storage=storage(t);
            const double expected_source=-step*midpoint/8.;
            const double expected_step_storage=expected_storage-storage(t-step);
            const double expected_robin=step*(5.75+midpoint/4.);
            const double expected_dirichlet=-step*4.25;
#endif
            const double independent_closure=expected_step_storage-
                (ledger.source_energy+ledger.neumann_energy+ledger.robin_energy+ledger.dirichlet_energy);
            const std::array<double,7> defects{
                ledger.source_energy-expected_source,ledger.neumann_energy,
                ledger.robin_energy-expected_robin,ledger.dirichlet_energy-expected_dirichlet,
                ledger.heat_content-expected_storage,independent_closure,ledger.balance_residual};
            double max_energy=0.;
            for (const auto d:defects) {
                check(std::isfinite(d) && std::abs(d)<=1e-8,"analytical energy ledger mismatch");
                max_energy=std::max(max_energy,std::abs(d));
            }
            if (mode=="full" && index==split) {
                const auto started=std::chrono::steady_clock::now();
                toxal::io::save_checksummed_transient_heat_checkpoint_file_3d(file,mesh,t,field);
                write_time+=std::chrono::steady_clock::now()-started;
            }
            field_bytes.write(reinterpret_cast<const char*>(field.data()),
                static_cast<std::streamsize>(field.size()*sizeof(double)));
            check(static_cast<bool>(field_bytes),"incomplete binary field witness");
            std::cout<<index<<','<<observed.fingerprint<<','<<std::hexfloat<<t<<','
                     <<ledger.heat_content<<','<<ledger.source_energy<<','<<ledger.neumann_energy<<','
                     <<ledger.robin_energy<<','<<ledger.dirichlet_energy<<','
                     <<ledger.balance_residual<<','<<observed.error<<','<<max_energy<<'\n';
        };
        const auto started=std::chrono::steady_clock::now();
        try {
            const auto result=solve_transient_heat_3d(problem,options);
            check(mode!="failure","one-iteration solve unexpectedly succeeded");
            check(accepted==options.steps && published==accepted+1 &&
                  result.final_time==static_cast<double>(end)*step,"wrong final history");
        } catch (const std::runtime_error& err) {
            if (mode!="failure" || accepted!=0 || published!=1 ||
                !std::string_view(err.what()).starts_with("Transient 3D step 1 failed:")) throw;
            std::cerr<<"forced_nonconvergence,accepted=0,initial=1\n";
        }
        field_bytes.close();
        check(static_cast<bool>(field_bytes),"cannot close binary field witness");
        const double elapsed=std::chrono::duration<double>(
            std::chrono::steady_clock::now()-started).count();
        std::cerr<<std::setprecision(17)<<"timing,"<<mode<<','<<elapsed<<','
                 <<std::chrono::duration<double>(read_time).count()<<','
                 <<std::chrono::duration<double>(write_time).count();
#if defined(__linux__)
        rusage resources{};
        check(getrusage(RUSAGE_SELF,&resources)==0,"missing RSS");
        std::cerr<<','<<resources.ru_maxrss;
#endif
        std::cerr<<'\n';
        return 0;
    } catch (const std::exception& err) {
        std::cerr<<err.what()<<'\n';
        return 1;
    }
}
