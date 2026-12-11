#include "toxal/fem/nonlinear_heat_step_3d.hpp"
#include "toxal/fem/tetrahedron_h1.hpp"
#include "toxal/model/tabulated_thermal_material_3d.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace toxal::fem;
constexpr double t0=301.2, slope=3.1, heating=4., dt=.25, k=2.;
constexpr double low=302., high=304.;
constexpr double conductivity_slope=.2;
double axial_conductivity(double temperature) {
    return k+conductivity_slope*(temperature-t0);
}
void require(bool yes,const char* reason) {
    if (!yes) throw std::runtime_error(reason);
}
long double positive_power(long double d,int power) {
    return std::pow(std::max(d,0.L),power);
}
long double h(long double t) {
    return 2*(t-low)+.75L*(positive_power(t-low,2)-positive_power(t-high,2));
}
// Reference simplex identity: mean (t-knot)_+^2 = [z0,z1,z2,z3](z_+^5)/10.
// For nodes wholly in the positive interval, a homogeneous polynomial gives
// the divided difference without subtracting nearly equal values. Mixed
// intervals cross zero, so their nonzero span is a safe denominator.
long double truncated_moment(std::array<long double,4> z) {
    std::sort(z.begin(),z.end());
    std::array<long double,4> divided{};
    for (std::size_t width=0;width<z.size();++width) {
        for (std::size_t i=0;i+width<z.size();++i) {
            const auto j=i+width;
            if (z[j]<=0) {
                divided[i]=0.;
            } else if (z[i]>=0) {
                const auto degree=5-width;
                std::array<long double,6> coefficients{1};
                for (auto k0=i;k0<=j;++k0)
                    for (std::size_t n=1;n<=degree;++n) coefficients[n]+=z[k0]*coefficients[n-1];
                divided[i]=coefficients[degree];
            } else {
                require(width>0 && z[j]>z[i],"Invalid knots in independent simplex oracle");
                divided[i]=(divided[i+1]-divided[i])/(z[j]-z[i]);
            }
        }
    }
    return divided[0]/10;
}
long double mean_h(const std::array<long double,4>& t) {
    std::array<long double,4> l{},r{};
    long double sum=0.;
    for (int i=0;i<4;++i) { l[i]=t[i]-low; r[i]=t[i]-high; sum+=l[i]; }
    return .5L*sum+.75L*(truncated_moment(l)-truncated_moment(r));
}
long double energy(const TetrahedralMesh3D& mesh,const std::vector<double>& old,
                   const std::vector<double>& next) {
    long double sum=0.;
    for (std::size_t e=0;e<mesh.elements.size();++e) {
        const auto& ids=mesh.elements[e];
        const auto volume=std::abs(evaluate_tetrahedron_p1_physical_gradients_3d(mesh,e)
                                   .signed_jacobian_determinant)/6.L;
        std::array<long double,4> a{},b{};
        for (int i=0;i<4;++i) {a[i]=old[ids[i]]; b[i]=next[ids[i]];}
        sum+=volume*(mean_h(b)-mean_h(a));
    }
    return sum;
}
// Integrate each positive truncated quadratic power on its smooth support.
long double curved_cube_energy(long double time,long double curvature) {
    const long double a=t0+heating*time;
    const auto integral=[&](long double knot) {
        const auto offset=knot-a;
        const auto left=offset<=0 ? 0.L :
            2*offset/(slope+std::sqrt(slope*slope+4*curvature*offset));
        if (left>=1) return 0.L;
        constexpr std::array nodes{-.77459666924148337704L,0.L,.77459666924148337704L};
        constexpr std::array weights{5.L/9,8.L/9,5.L/9};
        long double total=0.;
        for (std::size_t i=0;i<3;++i) {
            const auto x=(1+left+(1-left)*nodes[i])/2;
            const auto value=a-knot+slope*x+curvature*x*x;
            total+=weights[i]*value*value;
        }
        return total*(1-left)/2;
    };
    return 2*(a-low+slope/2+curvature/3)+.75L*(integral(low)-integral(high));
}
long double gradient_error(const TetrahedralMesh3D& mesh,const std::vector<double>& local_x,
                           const std::vector<double>& field,const std::array<double,3>& axis,
                           double curvature) {
    long double integral=0.;
    for (std::size_t e=0;e<mesh.elements.size();++e) {
        const auto& cell=mesh.elements[e];
        const auto basis=evaluate_tetrahedron_p1_physical_gradients_3d(mesh,e);
        long double mean=0.;
        for (const auto id:cell) mean+=static_cast<long double>(local_x[id])/4;
        std::array<long double,3> grad{};
        long double variance=0.;
        for (std::size_t i=0;i<4;++i) {
            const auto id=cell[i];
            const auto offset=static_cast<long double>(local_x[id])-mean;
            variance+=offset*offset/20; // Exact barycentric second moment on one tetrahedron.
            for (std::size_t d=0;d<3;++d)
                grad[d]+=(static_cast<long double>(field[id])-field[cell[0]])*basis.gradients[i][d];
        }
        long double local=4.L*curvature*curvature*variance;
        for (std::size_t d=0;d<3;++d) {
            const auto error=grad[d]-axis[d]*(slope+2*curvature*mean);
            local+=error*error;
        }
        integral+=local*std::abs(basis.signed_jacobian_determinant)/6;
    }
    return std::sqrt(integral);
}
long double cube_energy(long double time) {
    const auto a=t0+heating*time,b=a+slope;
    const auto integral=[&](long double knot) {
        return (positive_power(b-knot,3)-positive_power(a-knot,3))/(3*slope);
    };
    return 2*(a-low+slope/2)+.75L*(integral(low)-integral(high));
}
enum class Orientation { Original, Aligned, Rotated, WrongTensor };
struct Measure {
    double nodal{},source_gap{},physical_gap{},discrete_gap{},audit_gap{},sampled_balance{};
    std::uint64_t fingerprint{14695981039346656037ULL};
    std::size_t gated_rejections{};
    std::vector<double> terminal_field;
    double robin_oracle_gap{},dirichlet_reaction{},gradient_l2{};
    std::size_t affine_cells{},interior_cells{};
    double sampled_time{};
    void hash(double value) {
        fingerprint=(fingerprint^std::bit_cast<std::uint64_t>(value))*1099511628211ULL;
    }
};
Measure run(std::size_t n,bool integrated,bool alternate=false,bool profile=false,
            Orientation orientation=Orientation::Original,bool mixed=false,
            bool nonlinear_tensor=false,bool freeze_tensor=false,double curvature=0.,
            bool certified=false,bool dense_knots=false,bool grouped=false) {
    require(!nonlinear_tensor || mixed,"Variable-tensor fixture requires mixed boundaries");
    require(curvature>=0. && (curvature==0. || nonlinear_tensor),"Unsupported reference curvature");
    constexpr double c=0.6,s=0.8;
    const bool rotated=orientation==Orientation::Rotated || orientation==Orientation::WrongTensor;
    auto box=make_box_mesh_3d(0,1,0,1,0,1,n,n,n);
    TransientHeat3DProblem p;
    p.diffusion.mesh=std::move(box.mesh);
    const auto& mesh=p.diffusion.mesh;
    std::vector<double> exact_old,exact_next,local_x;
    for (auto& node:p.diffusion.mesh.nodes) {
        local_x.push_back(node.x);
        p.initial_temperature.push_back(t0+slope*node.x+curvature*node.x*node.x);
        if (rotated) {
            const double x=node.x,y=node.y;
            node.x=c*x-s*y;
            node.y=s*x+c*y;
        }
    }
    exact_old=p.initial_temperature;
    p.time_dependent_source=[rotated,nonlinear_tensor,curvature](double x,double y,double,double time) {
        const double a=rotated ? c*x+s*y : x;
        const auto spatial=t0+slope*a+curvature*a*a;
        const auto grad=slope+2*curvature*a;
        const auto next=spatial+heating*time;
        const auto divergence=conductivity_slope*grad*grad+2*curvature*axial_conductivity(next);
        return static_cast<double>((h(next)-h(spatial+heating*(time-dt)))/dt)
            - (nonlinear_tensor ? divergence : 0.);
    };
    std::vector<BoundaryFace3D> robin_faces;
    for (const auto& face:box.boundary_faces) for (double x:{0.,1.}) {
        if (!std::ranges::all_of(face,[&](auto id){return local_x[id]==x;})) continue;
        if (mixed && x==1.) {
            robin_faces.push_back(face);
            p.time_dependent_robin_faces.push_back({
                face,
                [](double,double,double,double time) { return 3.+2.*time; },
                [nonlinear_tensor,curvature](double,double,double,double time) {
                    const auto wall=t0+slope+curvature+heating*time;
                    return wall+(nonlinear_tensor ? axial_conductivity(wall) : k)*(slope+2*curvature)/(3.+2.*time);
                }});
        } else if (nonlinear_tensor) {
            p.time_dependent_neumann_faces.push_back({face,[](double,double,double,double time) {
                return axial_conductivity(t0+heating*time)*slope;
            }});
        } else {
            p.diffusion.neumann_faces.push_back({face,[=](double,double,double) {
                return (x==0. ? 1. : -1.)*k*slope;
            }});
        }
    }
    require(p.diffusion.neumann_faces.size()+p.time_dependent_neumann_faces.size()==(mixed?2:4)*n*n,"Bad boundary face count");
    if (mixed) {
        require(robin_faces.size()==2*n*n,"Incomplete Robin face");
        for (std::size_t i=0;i<mesh.nodes.size();++i) if (mesh.nodes[i].z==0.) {
            const auto base=p.initial_temperature[i];
            p.time_dependent_dirichlet_constraints.push_back({i,[base](double,double,double,double time) {
                return base+heating*time;
            }});
        }
        require(p.time_dependent_dirichlet_constraints.size()==(n+1)*(n+1),"Incomplete Dirichlet plane");
    }
    // Rotating diag(2,5,7) by the same analytically known 3-4-5 rotation
    // gives (3.92,3.08,7,xy=-1.44). The x-directed gradient therefore still
    // has flux only across the rotated x walls. WrongTensor is a
    // deliberate control that forgets to rotate the conductivity.
    const std::string_view tensor=orientation==Orientation::Original ? "2 2 2 0 0 0" :
        orientation==Orientation::Rotated ? "3.92 3.08 7 -1.44 0 0" : "2 5 7 0 0 0";
    std::ostringstream table;
    table<<"TOXAL_THERMAL_MATERIAL_V1 K J/(m3*K) W/(m*K)\n";
    table<<std::setprecision(17);
    const auto append_row=[&](double temperature,double capacity) {
        table<<temperature<<' '<<capacity<<' ';
        if (!nonlinear_tensor) {
            table<<tensor;
        } else {
            const auto axial=freeze_tensor ? k : axial_conductivity(temperature);
            if (rotated)
                table<<c*c*axial+s*s*5.<<' '<<s*s*axial+c*c*5.<<" 7 "<<c*s*(axial-5.)<<" 0 0";
            else
                table<<axial<<" 5 7 0 0 0";
        }
        table<<'\n';
    };
    if (dense_knots) {
        // 449 binary-exact knots describe the same piecewise-linear capacity
        // and preserve the independently known H(T); no solver changes.
        for (int i=0;i<=448;++i) {
            const double temperature=296.+static_cast<double>(i)/32.;
            append_row(temperature,2.+1.5*std::clamp(temperature-low,0.,2.));
        }
    } else {
        for (auto [temperature,capacity]:std::array{std::pair{296,2},std::pair{302,2},std::pair{304,5},std::pair{310,5}})
            append_row(temperature,capacity);
    }
    std::istringstream input(table.str());
    const auto law=grouped ? toxal::model::read_tabulated_thermal_material_3d_grouped(input)
                           : toxal::model::read_tabulated_thermal_material_3d(input);
    Measure worst;
    for (int i=0;i<2;++i) {
        NonlinearHeatStep3DOptions options;
        options.start_time=i*dt; options.time_step=dt;
        options.integrate_enthalpy_capacity=integrated;
        options.use_certified_affine_capacity=certified;
        options.audit_physical_storage=true;
        options.collect_timings=profile;
        if (alternate) options.audit_quadrature=NonlinearHeatAuditQuadrature3D::Gauss8;
        options.absolute_tolerance_kelvin=4e-10;
        options.solver_options.relative_tolerance=1e-13;
        const auto solved=solve_nonlinear_heat_step_3d(p,law,options);
        require(solved.converged && solved.time==(i+1)*dt && solved.physical_storage_audit,
                "Tabulated nonlinear witness did not converge");
        require(solved.timings.has_value()==profile,"Timing opt-in mismatch");
        if (solved.timings) {
            const auto& timing=*solved.timings;
            require(timing.preparation_affine_capacity_cells+timing.preparation_interior_capacity_cells==
                    (integrated?mesh.elements.size()*solved.iterations:0) &&
                    (certified || timing.preparation_affine_capacity_cells==0),
                    "Inconsistent analytical/sampled capacity cell counts");
            worst.affine_cells+=timing.preparation_affine_capacity_cells;
            worst.interior_cells+=timing.preparation_interior_capacity_cells;
            worst.sampled_time+=timing.preparation_sampled_capacity_seconds;
            require(std::isfinite(timing.total_seconds) && timing.inner_linear_solve_seconds>=0. &&
                    timing.frozen_material_seconds>=0. && timing.physical_audit_seconds>=0. &&
                    timing.inner_seconds>=timing.inner_linear_solve_seconds &&
                    timing.inner_seconds+1e-9>=timing.inner_preparation_seconds+
                                                timing.inner_linear_solve_seconds &&
                    timing.preparation_csr_finalization_seconds>=0. &&
                    timing.inner_preparation_seconds+1e-9>=timing.preparation_volume_seconds+
                                                            timing.preparation_csr_finalization_seconds &&
                    timing.preparation_volume_seconds>=timing.preparation_sampled_capacity_seconds &&
                    timing.preparation_sampled_capacity_seconds>=0. &&
                    (integrated || timing.preparation_sampled_capacity_seconds==0.) &&
                    timing.total_seconds+1e-9>=timing.frozen_material_seconds+timing.inner_seconds+
                                               timing.physical_audit_seconds,
                    "Inconsistent stage durations");
            std::cerr<<std::setprecision(12)<<mesh.elements.size()<<','<<integrated<<','<<(alternate?8:5)
                     <<','<<i<<','<<solved.iterations<<','<<timing.total_seconds<<','
                     <<timing.frozen_material_seconds<<','<<timing.inner_seconds<<','
                     <<timing.inner_linear_solve_seconds<<','<<timing.physical_audit_seconds<<','
                     <<timing.inner_preparation_seconds<<','<<timing.preparation_volume_seconds<<','
                     <<timing.preparation_sampled_capacity_seconds<<','
                     <<timing.preparation_csr_finalization_seconds<<'\n';
        }
        exact_next.clear();
        const auto& d=*solved.frozen_diagnostics;
        for (std::size_t idx=0;idx<mesh.nodes.size();++idx) {
            const auto x=local_x[idx];
            exact_next.push_back(t0+slope*x+curvature*x*x+heating*solved.time);
            worst.hash(solved.temperature[idx]);
            worst.nodal=std::max(worst.nodal,std::abs(solved.temperature[idx]-exact_next.back()));
        }
        for (double value : {d.time,d.heat_content,d.source_energy,d.neumann_energy,
                              d.robin_energy,d.dirichlet_energy,d.balance_residual}) worst.hash(value);
        worst.sampled_balance=std::max(worst.sampled_balance,
                                       std::abs(solved.physical_storage_audit->balance_residual_joules));
        const auto storage=curvature==0. ? cube_energy(solved.time)-cube_energy(options.start_time) :
            curved_cube_energy(solved.time,curvature)-curved_cube_energy(options.start_time,curvature);
        const auto wall=t0+slope+curvature+heating*solved.time;
        const auto left=t0+heating*solved.time;
        const auto div=curvature==0. ? conductivity_slope*slope*slope :
            axial_conductivity(wall)*(slope+2*curvature)-axial_conductivity(left)*slope;
        const auto source=storage-(nonlinear_tensor ? dt*div : 0.);
        if (curvature==0.) {
            require(std::abs(energy(mesh,exact_old,exact_next)-storage)<1e-11,
                    "Reference simplex integral disagrees with exact cube integral");
        } else {
            const auto axis=rotated ? std::array{c,s,0.} : std::array{1.,0.,0.};
            worst.gradient_l2=std::max(worst.gradient_l2,static_cast<double>(
                gradient_error(mesh,local_x,solved.temperature,axis,curvature)));
        }
        const auto physical=energy(mesh,p.initial_temperature,solved.temperature);
        if (mixed) {
            const double transfer=3.+2.*solved.time;
            const double ambient=wall+(nonlinear_tensor ? axial_conductivity(wall) : k)*
                (slope+2*curvature)/transfer;
            long double robin=0.;
            // Each face triangle has the same analytic area 1/(2 n^2).
            // The face average of a P1 temperature is its nodal mean.
            for (const auto& face:robin_faces)
                for (auto id:face) robin+=static_cast<long double>(ambient)-solved.temperature[id];
            robin*=dt*transfer/(6.L*n*n);
            const auto delta=static_cast<double>(std::abs(robin-d.robin_energy));
            require(delta<2e-11,"Robin ledger differs from the independent nodal surface integral");
            const double left_k=nonlinear_tensor ? axial_conductivity(left) : k;
            require(std::abs(d.neumann_energy+dt*left_k*slope)<2e-11,"Neumann ledger has the wrong sign or area");
            for (const auto& bc:p.time_dependent_dirichlet_constraints)
                require(solved.temperature[bc.node]==exact_next[bc.node],"Dirichlet plane differs from prescription");
            worst.robin_oracle_gap=std::max(worst.robin_oracle_gap,delta);
            worst.dirichlet_reaction=std::max(worst.dirichlet_reaction,std::abs(d.dirichlet_energy));
        } else {
            require(std::abs(d.neumann_energy)<1e-11 && d.robin_energy==0. && d.dirichlet_energy==0.,
                    "Opposite wall fluxes did not cancel");
        }
        worst.source_gap=std::max(worst.source_gap,static_cast<double>(std::abs(d.source_energy-source)));
        const auto gap=physical-d.source_energy-d.neumann_energy-d.robin_energy-d.dirichlet_energy;
        worst.physical_gap=std::max(worst.physical_gap,static_cast<double>(std::abs(gap)));
        worst.discrete_gap=std::max(worst.discrete_gap,std::abs(d.balance_residual));
        worst.audit_gap=std::max(worst.audit_gap,static_cast<double>(std::abs(physical-solved.physical_storage_audit->enthalpy_change_joules)));
        if (n==4 && integrated && orientation==Orientation::Original) {
            constexpr double cap=3e-7;
            options.audit_physical_storage=false; // The limit itself enables the selected audit.
            options.max_abs_physical_balance_joules=cap;
            const bool expected=std::abs(solved.physical_storage_audit->balance_residual_joules)>cap;
            const auto before=p.initial_temperature;
            bool rejected=false;
            try {
                const auto gated=solve_nonlinear_heat_step_3d(p,law,options);
                require(gated.converged && gated.temperature==solved.temperature,
                        "Physical audit limit altered an otherwise identical accepted field");
            } catch(const NonlinearHeatPhysicalBalanceLimitExceeded& err) {
                require(err.limit_joules()==cap && err.time()==solved.time &&
                        err.audit().balance_residual_joules==solved.physical_storage_audit->balance_residual_joules,
                        "Rejected audit did not report the selected rule's diagnostic");
                rejected=true;
                ++worst.gated_rejections;
            }
            require(expected==rejected && p.initial_temperature==before,
                    "Selected-rule audit limit did not preserve transactional behavior");
        }
        p.initial_temperature=solved.temperature;
        exact_old=exact_next;
    }
    require(worst.discrete_gap<2e-9,"Assembled balance failure");
    std::cout<<n<<','<<mesh.elements.size()<<','<<integrated<<','<<worst.nodal<<','<<worst.source_gap
             <<','<<worst.physical_gap<<','<<worst.discrete_gap<<','<<worst.audit_gap<<','<<(alternate?8:5)
             <<','<<worst.sampled_balance<<','<<worst.fingerprint<<','<<worst.gated_rejections<<'\n';
    worst.terminal_field=std::move(p.initial_temperature);
    return worst;
}
} // namespace
int main(int argc,char** argv) try {
    std::size_t n=4;
    const bool profile=argc==3 && std::string_view(argv[2])=="--profile";
    const bool oriented=argc==3 && std::string_view(argv[2])=="--oriented";
    const bool mixed=argc==3 && std::string_view(argv[2])=="--mixed-oriented";
    const bool varying=argc==3 && std::string_view(argv[2])=="--varying-tensor";
    const bool curved=argc==3 && std::string_view(argv[2])=="--curved-tensor";
    const auto mode=argc==3 ? std::string_view(argv[2]) : std::string_view{};
    const bool dense_knots=mode.starts_with("--dense-");
    const bool grouped=mode=="--dense-grouped-capacity";
    const bool hybrid=mode=="--hybrid-capacity" || mode=="--dense-hybrid-capacity";
    const bool sampled=mode=="--sampled-capacity" || mode=="--dense-sampled-capacity" || grouped;
    const bool compare_grouped=mode=="--dense-compare-grouped-capacity";
    const bool compare=mode=="--compare-capacity" || mode=="--dense-compare-capacity" || compare_grouped;
    const bool capacity_mode=hybrid || sampled || compare;
    if (argc==2 || profile || oriented || mixed || varying || curved || capacity_mode) {
        const std::string_view arg=argv[1];
        const auto p=std::from_chars(arg.data(),arg.data()+arg.size(),n);
        const std::size_t limit=dense_knots ? 24u : capacity_mode ? 46u : 24u;
        require(p.ec==std::errc{} && p.ptr==arg.data()+arg.size() && n>=2 && n<=limit,
                limit==46u ? "N must be in [2,46] for capacity modes" : "N must be in [2,24]");
    } else require(argc==1,
        "Usage: toxal_thermal_tabulated_storage [N [--profile|--oriented|--mixed-oriented|"
        "--varying-tensor|--curved-tensor|--{hybrid,sampled,compare}-capacity|"
        "--dense-{hybrid,sampled,compare,grouped,compare-grouped}-capacity]]");
    std::cout<<std::setprecision(14);
    if (capacity_mode) {
        const auto probe=[&](bool enable,bool use_grouped) {
            const auto v=run(n,true,true,true,Orientation::Rotated,true,true,false,.8,enable,dense_knots,use_grouped);
            const bool fully_sampled=!enable || dense_knots;
            require(v.interior_cells>0 && (fully_sampled ? v.affine_cells==0 : v.affine_cells>0),
                    "Unexpected combination of affine and sampled capacity cell passes");
            if (dense_knots)
                require(v.nodal<.014 && v.gradient_l2<.13 && v.physical_gap<2e-6,
                        "Dense-knot fixture failed the independent field or energy gate");
            std::cout<<"capacity_paths,"<<n<<','<<enable<<','<<v.affine_cells<<','<<v.interior_cells
                     <<','<<v.gradient_l2<<','<<v.robin_oracle_gap<<','<<v.dirichlet_reaction<<'\n';
            std::cerr<<"capacity_seconds,"<<v.sampled_time<<'\n';
            return v;
        };
        if (compare) {
            const auto base=probe(false,false),fast=probe(!compare_grouped,compare_grouped);
            double difference=0.;
            for (std::size_t i=0;i<base.terminal_field.size();++i)
                difference=std::max(difference,std::abs(base.terminal_field[i]-fast.terminal_field[i]));
            require(difference<2e-9 && std::abs(base.gradient_l2-fast.gradient_l2)<2e-9 &&
                    std::abs(base.physical_gap-fast.physical_gap)<2e-9 &&
                    std::abs(base.audit_gap-fast.audit_gap)<2e-9 &&
                    std::abs(base.dirichlet_reaction-fast.dirichlet_reaction)<2e-9,
                    "Hybrid assembly changed the thermal field or energy beyond the comparison gate");
            if (dense_knots && !compare_grouped) {
                require(base.fingerprint==fast.fingerprint && base.terminal_field==fast.terminal_field &&
                        base.physical_gap==fast.physical_gap && base.audit_gap==fast.audit_gap,
                        "All-fallback opt-in changed field or energy results");
            }
            std::cout<<"capacity_comparison,"<<n<<','<<difference<<'\n';
        } else {
            (void)probe(hybrid,grouped);
        }
        return 0;
    }
    if (curved) {
        constexpr double curvature=.8;
        for (double time:{0.,dt,2*dt})
            require(std::abs(curved_cube_energy(time,0.)-cube_energy(time))<1e-12,
                    "Knot-split reference disagrees with the affine analytic limit");
        const auto aligned=run(n,true,true,false,Orientation::Aligned,true,true,false,curvature);
        const auto rotated=run(n,true,true,false,Orientation::Rotated,true,true,false,curvature);
        const auto frozen=run(n,true,true,false,Orientation::Rotated,true,true,true,curvature);
        double equivalence=0.;
        for (std::size_t i=0;i<aligned.terminal_field.size();++i)
            equivalence=std::max(equivalence,std::abs(aligned.terminal_field[i]-rotated.terminal_field[i]));
        require(equivalence<2e-9 && std::abs(aligned.gradient_l2-rotated.gradient_l2)<2e-9,
                "Curved variable-tensor field/gradient is not rotation equivariant");
        require(frozen.nodal>2.*rotated.nodal && frozen.gradient_l2>rotated.gradient_l2,
                "Curved reference did not distinguish a frozen tensor");
        if (n==4) {
            require(rotated.nodal<.02 && rotated.gradient_l2<.13 &&
                    rotated.source_gap<2e-5 && rotated.physical_gap<2e-6 &&
                    rotated.dirichlet_reaction<.004 && frozen.gradient_l2>.65 &&
                    frozen.physical_gap<2e-6,
                    "Coarse curved nonlinear benchmark exceeded its numerical gate");
        }
        std::cout<<"curved_tensor,"<<n<<','<<equivalence<<','<<rotated.gradient_l2<<','
                 <<frozen.gradient_l2<<','<<rotated.robin_oracle_gap<<','
                 <<rotated.dirichlet_reaction<<','<<frozen.dirichlet_reaction<<'\n';
        return 0;
    }
    if (varying) {
        // div(K(T) grad T)=k'(T) slope^2, independent of the rigid rotation.
        // Holding the tensor at its reference temperature is the negative control.
        const auto aligned=run(n,true,true,false,Orientation::Aligned,true,true);
        const auto rotated=run(n,true,true,false,Orientation::Rotated,true,true);
        const auto frozen=run(n,true,true,false,Orientation::Rotated,true,true,true);
        double equivalence=0.;
        for (std::size_t i=0;i<aligned.terminal_field.size();++i)
            equivalence=std::max(equivalence,std::abs(aligned.terminal_field[i]-rotated.terminal_field[i]));
        require(equivalence<2e-9,"Variable-tensor field is not rotation equivariant");
        require(rotated.nodal<2e-3 && frozen.nodal>std::max(.01,10.*rotated.nodal),
                "Frozen tensor was not distinguished by the field oracle");
        require(rotated.dirichlet_reaction<.02,"Unexpected reaction with the variable tensor");
        if (n==4) {
            require(rotated.nodal<2e-4 && rotated.source_gap<5e-4 &&
                    rotated.physical_gap<2e-6 && rotated.audit_gap<3e-7 &&
                    rotated.dirichlet_reaction<4e-4 && frozen.dirichlet_reaction>.08,
                    "Coarse variable-tensor benchmark exceeded its gate");
        }
        std::cout<<"varying_tensor,"<<n<<','<<equivalence<<','<<rotated.robin_oracle_gap<<','
                 <<rotated.dirichlet_reaction<<','<<frozen.dirichlet_reaction<<'\n';
        return 0;
    }
    if (oriented || mixed) {
        const auto aligned=run(n,true,true,false,Orientation::Aligned,mixed);
        const auto rotated=run(n,true,true,false,Orientation::Rotated,mixed);
        const auto wrong=run(n,true,true,false,Orientation::WrongTensor,mixed);
        double equivariance=0.;
        for (std::size_t i=0;i<aligned.terminal_field.size();++i)
            equivariance=std::max(equivariance,std::abs(aligned.terminal_field[i]-rotated.terminal_field[i]));
        require(equivariance<2e-9,"Rigid material/mesh rotation changed the physical field");
        require(rotated.nodal<2e-3 && wrong.nodal>std::max(1e-2,10.*rotated.nodal),
                "Unrotated tensor was not distinguished by the field oracle");
        std::cout<<"orientation,"<<n<<','<<equivariance<<','<<rotated.nodal<<','<<wrong.nodal
                 <<','<<rotated.physical_gap<<','<<wrong.physical_gap<<'\n';
        if (mixed) {
            require(rotated.dirichlet_reaction<.02,"Unexpected nonzero reaction on correct Dirichlet plane");
            std::cout<<"mixed_wall,"<<n<<','<<rotated.robin_oracle_gap<<','
                     <<rotated.dirichlet_reaction<<','<<wrong.dirichlet_reaction<<'\n';
        }
        return 0;
    }
    const auto nodal=run(n,false,false,profile),integrated=run(n,true,false,profile);
    const auto alternate=run(n,true,true,profile);
    require(alternate.fingerprint==integrated.fingerprint,"Audit changed the accepted field or assembled ledger");
    require(integrated.nodal<nodal.nodal && integrated.physical_gap<nodal.physical_gap,
            "Interior integration did not improve the selected knot-crossing case");
    if (n==4) {
        require(integrated.nodal<3.5e-4 && integrated.physical_gap<2e-6 &&
                integrated.source_gap<5e-4 && integrated.audit_gap<2e-6 &&
                alternate.audit_gap<2e-7 && alternate.audit_gap<integrated.audit_gap &&
                alternate.gated_rejections>0 && integrated.gated_rejections==0,
                "Coarse knot-crossing benchmark exceeded its gate");
    }
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 1;
}
