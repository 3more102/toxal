#include "test_framework.hpp"
#include "toxal/linalg/passive_graph_relaxation.hpp"
#include "toxal/linalg/passive_graph_spectrum.hpp"
#include "toxal/linalg/passive_graph_harmonic.hpp"
#include "toxal/physics/optical_incoherent_transport.hpp"
#include "toxal/physics/optical_coherent_absorption.hpp"
#include <complex>
using namespace toxal::linalg;
TOXAL_TEST(generation7_graph_frequency_spectral_interaction){
 std::vector<double>c{1,1},s{1,2};std::vector<PassiveGraphLink>e{{0,1,1}};
 auto r=enclose_graph_relaxation_rate(c,s,e);auto low=enclose_graph_eigenvalue(c,s,e,0);auto high=enclose_graph_eigenvalue(c,s,e,1);
 TOXAL_REQUIRE(r.status==GraphRelaxationStatus::Certified&&low.status==GraphSpectrumStatus::Certified&&high.status==GraphSpectrumStatus::Certified);
 TOXAL_REQUIRE(std::max(r.rate.lower,low.lower)<=std::min(r.rate.upper,low.upper)&&low.upper<high.lower);
 for(double w:{0.,.125,2.}){auto x=solve_graph_harmonic(c,s,e,std::vector<std::complex<double>>{{1,0},{0,0}},w);TOXAL_REQUIRE(x.status==GraphHarmonicStatus::Certified);
  std::complex<double>a{2,w},b{3,w};auto exact=b/(a*b-1.0);TOXAL_REQUIRE(std::abs(x.field[0]-exact)<=x.component_error_upper[0]+1e-16);
  if(w<1)TOXAL_REQUIRE(x.spectral_rate_lower==r.rate.lower);
 }
}
TOXAL_TEST(generation7_single_coherent_block_power_interaction){
 using namespace toxal::optics;std::vector<Layer>layers{{Complex(2,0.1),170e-9}};
 std::vector<IncoherentSection>sections{CoherentIntensitySection{1.0,1.5,layers}};
 auto a=solve_incoherent_optical_transport(550e-9,sections);auto b=normal_incidence_coherent_absorption(550e-9,1,1.5,layers);
 TOXAL_REQUIRE_NEAR(a.left.absorptance,b.total.left,1e-12);TOXAL_REQUIRE_NEAR(a.right.absorptance,b.total.right,1e-12);
 TOXAL_REQUIRE_NEAR(a.left.reflectance+a.left.transmittance+a.left.absorptance,1,1e-12);
}

#include "test_framework.hpp"
#include "toxal/physics/optical_repeated_stack_log.hpp"
#include "toxal/physics/optical_incoherent_transport.hpp"
#include "toxal/physics/optical_coherent_absorption.hpp"
TOXAL_TEST(generation7_repeated_coherent_single_intensity_block){
 using namespace toxal::optics;std::vector<Layer>cell{{Complex(1.6,.03),120e-9},{Complex(2,.08),150e-9}};
 std::vector<Layer> expanded;for(int j=0;j<8;++j)expanded.insert(expanded.end(),cell.begin(),cell.end());
 auto r=normal_incidence_repeated_stack_log(650e-9,1,cell,8);
 TOXAL_REQUIRE(r.status==RepeatedStackStatus::Resolved&&r.left.has_value());
 std::vector<IncoherentSection>sections{CoherentIntensitySection{1,1,expanded}};auto a=solve_incoherent_optical_transport(650e-9,sections);auto b=normal_incidence_coherent_absorption(650e-9,1,1,expanded);
 TOXAL_REQUIRE_NEAR(r.left->log_transmittance,a.left.log_transmittance,1e-11);
 TOXAL_REQUIRE_NEAR(a.left.absorptance,b.total.left,1e-11);
 TOXAL_REQUIRE_NEAR(a.right.absorptance,b.total.right,1e-11);
}
