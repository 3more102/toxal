#include "test_framework.hpp"
#include "toxal/physics/waveguide_mode_tracking_2d.hpp"
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace toxal::physics;
namespace {
WaveguideModeProblem2D space(){
    // Two disconnected equal triangular fans; interior unconstrained nodes
    // 4 and 9 are exactly orthogonal in the geometric P1 mass metric.
    WaveguideModeProblem2D p;
    p.mesh={{{-1,-1},{1,-1},{1,1},{-1,1},{0,0},
            {3,-1},{5,-1},{5,1},{3,1},{4,0}},
            {{0,1,4},{1,2,4},{2,3,4},{3,0,4},{5,6,9},{6,7,9},{7,8,9},{8,5,9}}};
    p.materials.assign(8,{8.,1.});p.vacuum_wavelength_m=2*std::acos(-1.);p.cladding_index=1.;
    return p;
}
WaveguideMode2D mode(double a,double b,double gap,double bound=1e-14){
    WaveguideMode2D m;m.scalar_field.resize(10);m.scalar_field[4]=a;m.scalar_field[9]=b;
    m.light_line_index_squared_gap=gap;m.light_line_gap_residual_bound=bound;return m;
}
WaveguideModesResult2D result(std::initializer_list<WaveguideMode2D> modes){
    WaveguideModesResult2D r;r.converged=true;r.modes=modes;return r;
}
template<class F>bool rejects(F f){try{f();}catch(const std::exception&){return true;}return false;}
}
TOXAL_TEST(waveguide_tracking_sign_scale_permutation_invariant){
    auto p=space();auto a=result({mode(1,0,2),mode(0,1,1)});
    auto b=result({mode(0,-1e150,3),mode(1e-150,0,1)});
    auto r=track_waveguide_modes_2d(p,a,p,b);
    TOXAL_REQUIRE(r.inputs_resolved&&r.matches.size()==2);
    TOXAL_REQUIRE(r.matches[0].previous_group==0&&r.matches[0].current_group==1);
    TOXAL_REQUIRE(r.matches[1].previous_group==1&&r.matches[1].current_group==0);
    for(auto m:r.matches)TOXAL_REQUIRE_NEAR(m.squared_overlap_lower_estimate,1.,1e-12);
}
TOXAL_TEST(waveguide_tracking_degenerate_rotation_matches_only_subspace){
    auto p=space();auto a=result({mode(1,0,2),mode(0,1,2)});
    auto b=result({mode(1,1,2),mode(1,-1,2)});
    auto r=track_waveguide_modes_2d(p,a,p,b);
    TOXAL_REQUIRE(r.matches.size()==1&&r.previous_groups.size()==1&&r.current_groups.size()==1);
    TOXAL_REQUIRE(r.previous_groups[0].modes.size()==2&&r.current_groups[0].modes.size()==2);
    TOXAL_REQUIRE_NEAR(r.matches[0].squared_overlap_lower_estimate,1.,1e-12);
}
TOXAL_TEST(waveguide_tracking_ties_split_merge_withheld){
    auto p=space();auto a=result({mode(1,0,2),mode(0,1,1)});
    auto b=result({mode(1,1,2),mode(1,-1,1)});
    WaveguideTrackingOptions2D opt;opt.minimum_squared_overlap=.4;
    auto r=track_waveguide_modes_2d(p,a,p,b,opt);
    TOXAL_REQUIRE(r.matches.empty()&&r.unmatched_previous.size()==2&&r.unmatched_current.size()==2);
    b.modes[1].light_line_index_squared_gap=2;
    auto split=track_waveguide_modes_2d(p,a,p,b,opt);
    TOXAL_REQUIRE(split.matches.empty()&&split.unmatched_previous.size()==2&&split.unmatched_current.size()==1);
}
TOXAL_TEST(waveguide_tracking_residual_intervals_group_and_unresolved_input_abstains){
    auto p=space();auto a=result({mode(1,0,2,1e-3),mode(0,1,2.001,1e-3)});
    auto r=track_waveguide_modes_2d(p,a,p,a);
    TOXAL_REQUIRE(r.matches.size()==1&&r.previous_groups[0].modes.size()==2);
    a.unresolved_light_line_candidates=1;
    r=track_waveguide_modes_2d(p,a,p,a);
    TOXAL_REQUIRE(!r.inputs_resolved&&r.matches.empty());
}
TOXAL_TEST(waveguide_tracking_rejects_invalid_or_dependent_fields_and_spaces){
    auto p=space();auto a=result({mode(1,0,2),mode(1,0,2)});
    TOXAL_REQUIRE(rejects([&]{(void)track_waveguide_modes_2d(p,a,p,a);}));
    a=result({mode(1,0,2)});
    auto q=p;q.mesh.nodes[0].x-=.01;
    TOXAL_REQUIRE(rejects([&]{(void)track_waveguide_modes_2d(p,a,q,a);}));
    a.modes[0].scalar_field[4]=std::numeric_limits<double>::quiet_NaN();
    TOXAL_REQUIRE(rejects([&]{(void)track_waveguide_modes_2d(p,a,p,a);}));
}
TOXAL_TEST(waveguide_tracking_native_two_patch_crossing_and_degeneracy){
    auto make=[](double delta){
        WaveguideModeProblem2D p;p.vacuum_wavelength_m=1.55e-6;p.cladding_index=1.45;
        const double a=1.2/(2*std::acos(-1.)/p.vacuum_wavelength_m*std::sqrt(.15));
        const double H=6*a,w=H/6.;
        for(int guide=0;guide<2;++guide){
            auto box=toxal::fem::make_rectangle_mesh_2d(guide*3*w,(guide*3+1)*w,-H,H,1,12);
            auto offset=p.mesh.nodes.size();
            for(std::size_t i=0;i<box.mesh.nodes.size();++i){
                auto v=box.mesh.nodes[i];p.mesh.nodes.push_back(v);
                if(std::abs(std::abs(v.y)-H)<1e-12*H)p.dirichlet_boundary_nodes.push_back(offset+i);
            }
            for(auto t:box.mesh.elements){
                double y=0;for(auto i:t)y+=box.mesh.nodes[i].y/3;
                p.materials.push_back({1.45*1.45+(std::abs(y)<a?.15+(guide?-delta:delta):0.),1.});
                for(auto& i:t)i+=offset;
                p.mesh.elements.push_back(t);
            }
        }
        return p;
    };
    auto p=make(-.03),q=make(.03),m=make(0);
    toxal::linalg::SparseSymmetricEigenOptions opt;opt.max_subspace=256;opt.relative_tolerance=1e-8;
    const auto a=solve_waveguide_modes_2d(p,2,opt),b=solve_waveguide_modes_2d(q,2,opt),c=solve_waveguide_modes_2d(m,2,opt);
    TOXAL_REQUIRE(a.converged&&b.converged&&c.converged&&a.modes.size()==2&&b.modes.size()==2&&c.modes.size()==2);
    auto r=track_waveguide_modes_2d(p,a,q,b);
    TOXAL_REQUIRE(r.matches.size()==2&&r.matches[0].current_group==1&&r.matches[1].current_group==0);
    auto d=track_waveguide_modes_2d(p,a,m,c);
    TOXAL_REQUIRE(d.matches.empty()&&d.unmatched_current.size()==1);
    auto same=track_waveguide_modes_2d(m,c,m,c);
    TOXAL_REQUIRE(same.matches.size()==1&&same.previous_groups[0].modes.size()==2);
}
TOXAL_TEST(waveguide_tracking_refuses_native_unresolved_lightline_result){
    auto p=space();
    const auto uncertain=solve_waveguide_modes_2d(p,2);
    TOXAL_REQUIRE(!uncertain.converged || uncertain.unresolved_light_line_candidates);
    const auto r=track_waveguide_modes_2d(p,uncertain,p,uncertain);
    TOXAL_REQUIRE(!r.inputs_resolved&&r.matches.empty());
}
