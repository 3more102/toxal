#pragma once
#include "toxal/physics/scalar_cavity_layout_2d.hpp"
namespace fixture {
using namespace toxal;using namespace optics;
inline fem::TriangleMesh2D mesh(size_t n=6){return fem::make_rectangle_mesh_2d(0,1.2e-6,0,.8e-6,n,n*2/3).mesh;}
inline linalg::SparseSymmetricEigenOptions eigen(){linalg::SparseSymmetricEigenOptions e;e.max_modes=3;e.max_subspace=96;e.relative_tolerance=1e-9;return e;}
inline RobustScalarCavityLayoutOptions2D options(const fem::TriangleMesh2D& m,int kind){
 RobustScalarCavityLayoutOptions2D o;
 o.nominal.high_material_area_fraction=.4;o.nominal.max_iterations=60;o.nominal.projected_tolerance=1e-5;
 for(auto t:m.elements){double x=0;for(auto j:t)x+=m.nodes[j].x/3;o.nominal.cell_groups.push_back(x<.4e-6?0:x<.8e-6?1:2);}
 o.nominal.objective=ScalarCavityLayoutObjective::MatchEigenvalue;
 auto q=o.nominal;q.objective=ScalarCavityLayoutObjective::MinimizeEigenvalue;
 auto ref=evaluate_scalar_cavity_layout_2d(m,std::vector<double>{.4,.4,.4},q,eigen());
 o.nominal.target_scaled_eigenvalue=ref.scaled_eigenvalue*(kind==0?.95:kind==1?1.05:.88);
 o.smoothing_temperature=.001;
 o.scenarios={{.8,3.2,.35},{1.,4.,.4},{1.3,5.,.46}};
 if(kind==1)o.scenarios={{.95,3.7,.39},{1.,4.,.4},{1.05,4.3,.42}};
 if(kind==2)o.scenarios={{.7,2.8,.25},{1.,4.,.4},{1.1,4.4,.45}};
 return o;
}
}
