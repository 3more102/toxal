#include <toxal/linalg/passive_graph_harmonic_band.hpp>
#include <toxal/physics/anisotropic_laminate_static.hpp>
#include <toxal/fem/mesh_refinement_3d.hpp>
#include <cmath>
#include <vector>
#include <complex>
#include <iostream>
int main(){
 using namespace toxal::linalg;
 std::vector<double> c{1},s{2};std::vector<PassiveGraphLink> e;
 std::vector<std::complex<double>> f{{1,0}};
 auto r=enclose_graph_harmonic_band(c,s,e,f,0,1);
 if(r.status!=GraphHarmonicBandStatus::Certified && r.status!=GraphHarmonicBandStatus::WideCertified)return 1;
 using namespace toxal::physics;
 std::vector<StaticLaminatePhase> phases{{{2,2,2,0,0,0},1},{{6,6,6,0,0,0},1}};
 auto q=homogenize_anisotropic_static_laminate(phases,0,{1,0,0});
 if(std::abs(q.effective_tensor[0]-3)>1e-12||std::abs(q.effective_tensor[1]-4)>1e-12)return 2;
 auto marked=toxal::fem::mark_dorfler_elements_3d(std::vector<double>{1,std::ldexp(1.,-100)},1.);
 if(marked.size()!=2)return 3;
 std::cout<<"Installed G8 harmonic band, static laminate and exact Dörfler APIs executed\n";
}
