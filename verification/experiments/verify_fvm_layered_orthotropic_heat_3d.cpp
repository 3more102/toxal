#include <bit>
#include <cstdint>
#include "toxal/fvm/steady_heat_3d.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

namespace {
using namespace toxal::fvm;
constexpr std::array lengths{1.0, 0.7, 1.3};
constexpr std::array low{0.5, 2.0, 7.0}, high{10.0, 5.0, 1.0};
constexpr double split = 0.37, y_slope = 2.0, z_slope = -3.0, film = 4.0;
constexpr double flux_x = 20.0/(split/low[0]+(1.0-split)/high[0]+1.0/film);

void require(bool valid, const char* reason) {
    if (!valid) throw std::runtime_error(reason);
}

const std::array<double,3>& k(double x) { return x < split ? low : high; }

double temperature(double x, double y, double z) {
    return 310.0-flux_x*(std::min(x,split)/low[0]+std::max(x-split,0.0)/high[0])
        +y_slope*y+z_slope*z;
}

std::vector<double> graded_faces(std::size_t n,double end,double middle) {
    std::vector<double> faces(n+1);
    for (std::size_t i=0;i<=n;++i) {
        const auto u=static_cast<double>(i)/static_cast<double>(n);
        const auto w=i<=n/2 ? 2*u : 2*u-1;
        const auto blend=(w+w*w)/2;
        faces[i]=i<=n/2 ? middle*blend : std::lerp(middle,end,blend);
    }
    faces[n/2]=middle;
    faces.back()=end;
    return faces;
}

SteadyHeat3DProblem make_problem(std::size_t n) {
    SteadyHeat3DProblem p;
    p.nx=p.ny=p.nz=n;
    p.width_m=lengths[0]; p.height_m=lengths[1]; p.depth_m=lengths[2];
    p.axis_faces_m={graded_faces(n,lengths[0],split), graded_faces(n,lengths[1],0.31),
                    graded_faces(n,lengths[2],0.78)};
    for (auto& axis : p.diagonal_conductivity_W_m_K) axis.resize(n*n*n);
    for (std::size_t c=0;c<n*n*n;++c) {
        const auto& tensor=c%n<n/2 ? low : high;
        for (std::size_t d=0;d<3;++d) p.diagonal_conductivity_W_m_K[d][c]=tensor[d];
    }
    p.boundary[0]={HeatBoundaryKind::Temperature,temperature,0.0};
    p.boundary[1]={HeatBoundaryKind::Convection,
        [](double x,double y,double z) { return temperature(x,y,z)-flux_x/film; },film};
    p.boundary[2]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double) { return k(x)[1]*y_slope; },0.0};
    p.boundary[3]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double) { return -k(x)[1]*y_slope; },0.0};
    p.boundary[4]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double) { return k(x)[2]*z_slope; },0.0};
    p.boundary[5]={HeatBoundaryKind::OutwardFlux,
        [](double x,double,double) { return -k(x)[2]*z_slope; },0.0};
    return p;
}

void report(std::size_t n,std::string_view mode,bool fingerprint,bool profile) {
    auto p=make_problem(n);
    const auto digest = [](const auto& fields) {
        std::uint64_t h = 14695981039346656037ULL;
        for (const auto& field : fields)
            for (double value : *field) {
                h ^= std::bit_cast<std::uint64_t>(value);
                h *= 1099511628211ULL;
            }
        return h;
    };
    toxal::linalg::SolverOptions options;
    options.relative_tolerance=5e-13;
    options.absolute_tolerance=1e-15;
    options.max_iterations=5000;
    p.geometric_multigrid=mode!="ic0";
    options.preconditioner=p.geometric_multigrid ? toxal::linalg::PreconditionerType::None :
        toxal::linalg::PreconditionerType::IncompleteCholesky0;
    if (mode=="capped") options.max_iterations=1;
    SteadyHeat3DTimings timings;
    const auto start=std::chrono::steady_clock::now();
    const auto r=profile ? solve_steady_heat_3d(p,options,{},timings)
                         : solve_steady_heat_3d(p,options);
    const auto seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if (profile) {
        const auto& cg=timings.cg;
        const auto seconds_by_role=cg.initial_matvec.seconds+cg.direction_matvec.seconds+
            cg.true_residual_matvec.seconds;
        require(cg.initial_matvec.calls==1 && cg.direction_matvec.calls==r.linear_solver.iterations &&
                cg.true_residual_matvec.calls>=1 &&
                cg.matvec_calls==cg.initial_matvec.calls+cg.direction_matvec.calls+
                    cg.true_residual_matvec.calls &&
                std::isfinite(seconds_by_role) && std::abs(seconds_by_role-cg.matvec_seconds)<1e-8,
                "Profile does not account for the certified residual products");
        if (mode=="capped") require(timings.heat_audit_seconds==0.0,
                                    "Capped solve reached the heat audit");
    }
    if (mode=="capped") {
        if (fingerprint) std::cerr << "failed field " << digest(std::array{&r.linear_solver.solution}) << '\n';
        require(!r.linear_solver.converged && r.linear_solver.iterations==1 &&
            r.x_face_heat_W.empty() && r.y_face_heat_W.empty() && r.z_face_heat_W.empty(),
            "capped solver returned a converged result or published face rates");
        std::cout<<mode<<','<<n<<','<<n*n*n<<','<<r.linear_solver.iterations<<'\n';
        return;
    }
    const auto threshold=std::max(options.absolute_tolerance,
                                 options.relative_tolerance*r.linear_solver.initial_residual_norm);
    require(r.linear_solver.converged && r.linear_solver.residual_norm<=threshold,
            "Conduction solve did not satisfy the true-residual threshold");
    const auto cells=n*n*n;
    require(r.linear_solver.solution.size()==cells && r.x_face_heat_W.size()==(n+1)*n*n &&
            r.y_face_heat_W.size()==n*(n+1)*n && r.z_face_heat_W.size()==n*n*(n+1),
            "field or face dimensions are inconsistent");
    const auto finite=[](const auto& field) {
        return std::all_of(field.begin(),field.end(),[](double value) { return std::isfinite(value); });
    };
    require(finite(r.linear_solver.solution) && finite(r.x_face_heat_W) &&
            finite(r.y_face_heat_W) && finite(r.z_face_heat_W),"nonfinite field data");
    const auto center=[&](std::size_t d,std::size_t i) {
        return std::midpoint(p.axis_faces_m[d][i],p.axis_faces_m[d][i+1]);
    };
    const auto width=[&](std::size_t d,std::size_t i) {
        return p.axis_faces_m[d][i+1]-p.axis_faces_m[d][i];
    };
    double field=0.0;
    std::array<double,3> face_error{};
    for (std::size_t z=0;z<n;++z)
        for (std::size_t y=0;y<n;++y)
            for (std::size_t x=0;x<n;++x) {
                const auto expected=temperature(center(0,x),center(1,y),center(2,z));
                field=std::max(field,std::abs(r.linear_solver.solution[x+n*(y+n*z)]-expected));
            }
    // Integrated face rates in their public ordering; use analytic positive-axis
    // flux densities and actual orthogonal cell areas, not the assembled matrix.
    for (std::size_t z=0;z<=n;++z)
        for (std::size_t y=0;y<=n;++y)
            for (std::size_t x=0;x<=n;++x) {
                if (y<n && z<n) face_error[0]=std::max(face_error[0],
                    std::abs(r.x_face_heat_W[x+(n+1)*(y+n*z)]-flux_x*width(1,y)*width(2,z)));
                if (x<n && z<n) face_error[1]=std::max(face_error[1],
                    std::abs(r.y_face_heat_W[x+n*(y+(n+1)*z)]+k(center(0,x))[1]*y_slope*width(0,x)*width(2,z)));
                if (x<n && y<n) face_error[2]=std::max(face_error[2],
                    std::abs(r.z_face_heat_W[x+n*(y+n*z)]+k(center(0,x))[2]*z_slope*width(0,x)*width(1,y)));
            }
    double film_power=0.0;
    for (std::size_t i=n;i<r.x_face_heat_W.size();i+=n+1) film_power+=r.x_face_heat_W[i];
    std::cout<<mode<<','<<n<<','<<cells<<','<<seconds<<','<<r.linear_solver.iterations<<','
             <<r.linear_solver.residual_norm<<','<<field;
    for (double value : face_error) std::cout<<','<<value;
    std::cout<<','<<film_power<<','<<r.signed_balance_defect_W<<','<<r.max_cell_balance_defect_W;
    if (profile) {
        const auto& cg=timings.cg;
        std::cout<<','<<timings.linear_solver_seconds<<','<<cg.setup_seconds
                 <<','<<cg.preconditioner_seconds;
        for (const auto& phase : {cg.initial_matvec,cg.direction_matvec,cg.true_residual_matvec})
            std::cout<<','<<phase.seconds<<','<<phase.calls;
    }
    std::cout<<'\n';
    if (fingerprint) std::cerr << "four fields " << digest(std::array{&r.linear_solver.solution,
        &r.x_face_heat_W,&r.y_face_heat_W,&r.z_face_heat_W}) << '\n';
    require(field<1e-7 && *std::max_element(face_error.begin(),face_error.end())<1e-8 &&
            std::abs(film_power-flux_x*lengths[1]*lengths[2])<1e-7 &&
            r.generated_heat_W==0.0 && std::abs(r.signed_balance_defect_W)<1e-7 &&
            r.max_cell_balance_defect_W<1e-8,
            "independent temperature, directional flux or balance gate failed");
}
} // namespace

int main(int argc,char** argv) {
    try {
        require(argc>=3 && argc<=5,
                "Usage: toxal_fvm_layered_orthotropic_heat_3d N mg|ic0|capped [--fingerprint] [--profile]");
        bool fingerprint=false,profile=false;
        for (int i=3;i<argc;++i) {
            const std::string_view flag=argv[i];
            if (flag=="--fingerprint" && !fingerprint) fingerprint=true;
            else if (flag=="--profile" && !profile) profile=true;
            else throw std::invalid_argument("Invalid or repeated witness flag");
        }
        const std::string_view size=argv[1],mode=argv[2];
        std::size_t n{};
        const auto parsed=std::from_chars(size.data(),size.data()+size.size(),n);
        require(parsed.ec==std::errc{} && parsed.ptr==size.data()+size.size() &&
                n>=4 && n<=112 && n%2==0,"N must be even and between 4 and 112.");
        require(mode=="mg" || mode=="ic0" || mode=="capped","Unrecognized solver mode.");
        std::cout.imbue(std::locale::classic());
        std::cout<<std::setprecision(14);
        report(n,mode,fingerprint,profile);
    } catch (const std::exception& error) {
        std::cerr<<error.what()<<'\n';
        return 1;
    }
}
