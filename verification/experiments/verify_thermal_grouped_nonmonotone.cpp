#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using namespace toxal::fem;
constexpr auto rows=257u;
constexpr double volume=.375, dt=.5, slope=.03125;
constexpr std::array affine_t{300.125,301.40625,300.375,300.40625};
constexpr std::array offgrid_t{300.1328125,301.4140625,300.3828125,300.4140625};
constexpr std::array temperatures{300.1171875,301.3828125,300.36328125,300.39453125};
constexpr std::array contrast{0u, 3u, 1u, 5u, 2u, 4u, 1u, 6u};

void require(bool ok,const char* why) {
    if (!ok) throw std::runtime_error(why);
}

struct Sample { double t,c; };

auto material_input(bool affine) {
    std::vector<Sample> data;
    std::ostringstream table;
    table.imbue(std::locale::classic());
    table<<std::setprecision(17)<<"TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
    for (unsigned i=0;i<rows;++i) {
        const double t=296.+static_cast<double>(i)/32.;
        constexpr std::array aligned{0u,3u,1u,5u,2u,4u,6u,1u};
        const auto& pattern=affine ? aligned : contrast;
        const double c=180000.+6000.*pattern[i%pattern.size()];
        data.push_back({t,c});
        table<<t<<' '<<c<<" 2 4 7 .2 -.1 .3\n";
    }
    return std::pair{std::move(data),table.str()};
}

// Independently integrate each overlapped linear segment in long double.
// The table really changes slope: these are not inserted collinear knots.
long double enthalpy_change(const std::vector<Sample>& data,double a,double b) {
    const long double low=std::min(a,b),high=std::max(a,b);
    long double integral=0.;
    for (std::size_t i=1;i<data.size();++i) {
        const auto [t0,c0]=data[i-1];
        const auto [t1,c1]=data[i];
        const auto lo=std::max(low,static_cast<long double>(t0));
        const auto hi=std::min(high,static_cast<long double>(t1));
        if (lo>=hi) continue;
        const auto fraction=((lo-t0)+(hi-t0))/(2.L*(t1-t0));
        integral+=(hi-lo)*(c0+(c1-c0)*fraction);
    }
    return a<b ? integral : -integral;
}

struct Result { std::vector<double> temperature; double audit{}; };

auto run(std::size_t n,bool grouped,bool affine,bool offgrid,bool omit_cross_flux=false) {
    const auto& stages=offgrid ? offgrid_t : affine ? affine_t : temperatures;
    const double gradient=affine ? slope : 0.;
    const auto [data,bytes]=material_input(affine);
    std::istringstream input(bytes);
    auto law=grouped ? toxal::model::read_tabulated_thermal_material_3d_grouped(input)
                     : toxal::model::read_tabulated_thermal_material_3d(input);
    const auto underlying=law.enthalpy_secant;
    std::size_t long_calls=0, short_calls=0;
    law.enthalpy_secant=[&](double a,double b) {
        const auto left=std::min(a,b),right=std::max(a,b);
        // Partitions are exact multiples of 1/32 K. Endpoints at a knot
        // are not interior and do not count toward the grouped threshold.
        const double first=std::floor(32.*(left-296.))+1.;
        const double last=std::ceil(32.*(right-296.))-1.;
        if (last-first+1.>=16.) ++long_calls; else ++short_calls;
        return underlying(a,b);
    };
    TransientHeat3DProblem p;
    auto box=make_box_mesh_3d(0.,1.,0.,.75,0.,.5,n,n,n);
    p.diffusion.mesh=std::move(box.mesh);
    const auto& mesh=p.diffusion.mesh;
    for (const auto& node:mesh.nodes) p.initial_temperature.push_back(stages[0]+gradient*node.x);
    if (affine) {
        const auto coordinates=[](const auto& node,std::size_t axis) {
            return std::array{node.x,node.y,node.z}[axis];
        };
        constexpr std::array extent{1.,.75,.5}, column_x{2.,.2,-.1};
        for (const auto& face:box.boundary_faces) {
            for (std::size_t d=0;d<extent.size();++d) {
                if (omit_cross_flux && d!=0) continue;
                for (const auto side:{0.,extent[d]}) {
                    if (!std::ranges::all_of(face,[&](auto j){return coordinates(mesh.nodes[j],d)==side;}))
                        continue;
                    const auto outward=(side==0. ? 1. : -1.)*column_x[d]*gradient;
                    p.diffusion.neumann_faces.push_back({face,[outward](double,double,double) {return outward;}});
                }
            }
        }
        require(p.diffusion.neumann_faces.size()==(omit_cross_flux?4:12)*n*n,"Incomplete manufactured face flux");
    }
    const auto independent_box_change=[&](double a,double b) {
        if (!affine) return volume*enthalpy_change(data,a,b);
        const auto q=[&](double x) {return enthalpy_change(data,a+slope*x,b+slope*x);};
        if (!offgrid) return volume*(q(0.)+4*q(.5)+q(1.))/6.L;
        // The endpoint fields meet their next knots at x=3/4. Split there
        // independently of the element quadrature and integrate each quadratic.
        return volume*(.75L*(q(0.)+4*q(.375)+q(.75))+
                        .25L*(q(.75)+4*q(.875)+q(1.)))/6.L;
    };
    NonlinearHeatStep3DOptions options;
    options.time_step=dt;
    options.integrate_enthalpy_capacity=true;
    options.audit_quadrature=NonlinearHeatAuditQuadrature3D::Gauss8;
    options.max_abs_physical_balance_joules=offgrid ? .02 : 2e-6;
    options.solver_options.relative_tolerance=1e-13;
    options.absolute_tolerance_kelvin=4e-11;
    std::array<Result,temperatures.size()-1> result;
    long double expected_total=0., storage_total=0.;
    for (std::size_t i=0;i<result.size();++i) {
        options.start_time=static_cast<double>(i)*dt;
        const double old=stages[i],expected=stages[i+1];
        p.diffusion.source=[&data,old,expected,gradient](double x,double,double) {
            return static_cast<double>(enthalpy_change(data,old+gradient*x,expected+gradient*x)/dt);
        };
        if (!affine) {
            const double source=p.diffusion.source(0.,0.,0.);
            p.diffusion.source=[source](double,double,double) { return source; };
        }
        long_calls=short_calls=0;
        const auto solved=solve_nonlinear_heat_step_3d(p,law,options);
        require(solved.converged && solved.physical_storage_audit && solved.frozen_diagnostics &&
                solved.time==options.start_time+dt,"Solver did not return an accepted audited step");
        require(short_calls>0 && ((i<2)==(long_calls>0)),"Missing expected short or long range observations");
        const auto& audit=*solved.physical_storage_audit;
        const auto& ledger=*solved.frozen_diagnostics;
        const auto physical=independent_box_change(old,expected);
        const double source_budget=offgrid && n%4!=0 ? .1 : 2e-8;
        const double storage_budget=offgrid ? .12 : 2e-6;
        require(std::abs(ledger.source_energy-physical)<source_budget &&
                std::abs(ledger.neumann_energy)<1e-12 && ledger.robin_energy==0. && ledger.dirichlet_energy==0.,
                "Unexpected source or net wall exchange");
        require(std::abs(audit.enthalpy_change_joules-physical)<storage_budget &&
                std::abs(audit.balance_residual_joules)<*options.max_abs_physical_balance_joules,
                "Independent finite-energy gate failed");
        double error=0.;
        for (std::size_t j=0;j<solved.temperature.size();++j)
            error=std::max(error,std::abs(solved.temperature[j]-(expected+gradient*mesh.nodes[j].x)));
        if (omit_cross_flux)
            require(error>2e-8 && error<1e-3,"Missing transverse flux was not a meaningful field control");
        else
            require(error<(offgrid ? 3e-4 : 2e-8),"Independent manufactured temperature reference failed");
        if (affine) {
            double max_gradient_error=0.;
            for (std::size_t cell=0;cell<mesh.elements.size();++cell) {
                const auto basis=evaluate_tetrahedron_p1_physical_gradients_3d(mesh,cell);
                const auto& ids=mesh.elements[cell];
                std::array<double,3> calculated{};
                for (std::size_t j=1;j<ids.size();++j)
                    for (std::size_t d=0;d<calculated.size();++d)
                        calculated[d]+=(solved.temperature[ids[j]]-solved.temperature[ids[0]])*
                                       basis.gradients[j][d];
                for (std::size_t d=0;d<calculated.size();++d)
                    max_gradient_error=std::max(max_gradient_error,std::abs(calculated[d]-(d==0?slope:0.)));
            }
            if (omit_cross_flux)
                require(max_gradient_error>5e-7,"Missing transverse flux did not change the gradient");
            else
                require(max_gradient_error<(offgrid ? 1e-3 : 1e-6),"Manufactured temperature gradient failed");
            if (offgrid)
                std::cout<<"source_error,"<<n<<','<<grouped<<','<<i+1<<','
                         <<std::abs(ledger.source_energy-physical)<<'\n';
            std::cout<<"gradient,"<<n<<','<<grouped<<','<<i+1<<','<<max_gradient_error<<'\n';
        }
        expected_total+=physical;
        storage_total+=audit.enthalpy_change_joules;
        std::cout<<n<<','<<grouped<<','<<i+1<<','<<expected<<','<<physical<<','
                 <<audit.enthalpy_change_joules<<','<<audit.balance_residual_joules<<','
                 <<error<<','<<long_calls<<','<<short_calls<<','<<solved.iterations<<'\n';
        result[i]={solved.temperature,audit.enthalpy_change_joules};
        p.initial_temperature=solved.temperature;
    }
    const auto total_oracle=independent_box_change(stages.front(),stages.back());
    require(std::abs(expected_total-total_oracle)<2e-8 && std::abs(storage_total-total_oracle)<(offgrid ? .36 : 2e-6),
            "Signed heat/cool cycle did not reproduce cumulative enthalpy");
    return result;
}
}

int main(int argc,char** argv) try {
    std::size_t n=3;
    const auto option=argc==3 ? std::string_view(argv[2]) : std::string_view{};
    const bool split_aligned=option=="--split-aligned";
    const bool offgrid=option=="--offgrid" || split_aligned;
    const bool flux_control=option=="--cross-flux-control";
    const bool affine=offgrid || flux_control || option=="--affine";
    require(argc<=2 || affine,"Usage: toxal_thermal_grouped_nonmonotone [mesh divisions"
            " [--affine|--offgrid|--split-aligned|--cross-flux-control]]");
    if (argc>=2) {
        const std::string_view arg=argv[1];
        const auto result=std::from_chars(arg.data(),arg.data()+arg.size(),n);
        require(result.ec==std::errc{} && result.ptr==arg.data()+arg.size() &&
                n>=2 && n<=16,"Mesh divisions must be in [2,16]");
    }
    require(!offgrid || split_aligned || n%4==3,"Off-grid comparison requires n modulo 4 equal to 3");
    require(!split_aligned || n%4==0,"Aligned split requires n divisible by 4");
    std::cout<<std::setprecision(16);
    std::cout<<"n,grouped,step,exact_K,reference_J,audited_J,balance_J,max_error_K,long_calls,short_calls,iterations\n";
    if (flux_control) {
        const auto correct=run(n,true,true,false);
        std::cout<<"control,transverse_flux_pairs_omitted\n";
        const auto wrong=run(n,true,true,false,true);
        for (std::size_t i=0;i<wrong.size();++i) {
            double delta=0.;
            for (std::size_t j=0;j<wrong[i].temperature.size();++j)
                delta=std::max(delta,std::abs(wrong[i].temperature[j]-correct[i].temperature[j]));
            require(delta>2e-8 && std::abs(wrong[i].audit-correct[i].audit)<2e-6,
                    "Missing face flux should change the field without changing net stored energy");
            std::cout<<"control_delta,"<<n<<','<<i+1<<','<<delta<<'\n';
        }
        return 0;
    }
    const auto sequential=run(n,false,affine,offgrid), grouped=run(n,true,affine,offgrid);
    for (std::size_t i=0;i<sequential.size();++i) {
        double delta=0.;
        for (std::size_t j=0;j<sequential[i].temperature.size();++j)
            delta=std::max(delta,std::abs(sequential[i].temperature[j]-grouped[i].temperature[j]));
        require(delta<2e-9 && std::abs(sequential[i].audit-grouped[i].audit)<2e-6,
                "Grouped secants changed the accepted field or signed energy beyond the gate");
        std::cout<<"difference,"<<n<<','<<i+1<<','<<delta<<'\n';
    }
} catch(const std::exception& err) {
    std::cerr<<err.what()<<'\n';
    return 1;
}
